"""Resilient multi-mirror downloader with HTTP Range resume and optional aria2c."""

from __future__ import annotations

import os
import shutil
import subprocess
import time
from collections.abc import Callable
from pathlib import Path

import httpx

from turbosra.integrity import audit_fastq_quality, is_fastq_path, verify_checksum
from turbosra.models import (
    DatasetRecord,
    DownloadResult,
    MirrorURL,
    QualityVerdict,
    ResolvedFile,
)

USER_AGENT = "TurboSRA/2.0 (+https://github.com/hemant-goyal/TurboSRA)"
_RETRYABLE_STATUSES = {429, 500, 502, 503, 504}
_CHUNK_SIZE = 256 * 1024  # 256 KiB

ProgressCallback = Callable[[int, int | None], None]


def format_bytes(num_bytes: int | None) -> str:
    """Format byte count into human-readable units."""
    if num_bytes is None or num_bytes < 0:
        return "unknown"
    value = float(num_bytes)
    for unit in ("B", "KB", "MB", "GB", "TB"):
        if value < 1024.0 or unit == "TB":
            return f"{value:.1f} {unit}" if unit != "B" else f"{int(value)} B"
        value /= 1024.0
    return f"{value:.1f} TB"


def detect_tools() -> dict[str, str | None]:
    """Detect optional external acceleration/conversion binaries."""
    return {
        "aria2c": shutil.which("aria2c"),
        "fasterq-dump": shutil.which("fasterq-dump"),
        "srapath": shutil.which("srapath"),
        "pigz": shutil.which("pigz"),
        "gzip": shutil.which("gzip"),
        "ascp": shutil.which("ascp"),
    }


def _select_mirrors(
    resolved: ResolvedFile,
    strict_full: bool,
    preferred_mirror: str,
) -> list[MirrorURL]:
    """Order candidate mirrors and optionally exclude known .sralite URLs."""
    mirrors = list(resolved.mirrors)
    if strict_full:
        non_lite = [m for m in mirrors if not m.is_lite]
        if non_lite:
            mirrors = non_lite
        else:
            return []

    if preferred_mirror != "auto":
        pref = preferred_mirror.lower()
        matching = [m for m in mirrors if pref in m.mirror.lower()]
        others = [m for m in mirrors if pref not in m.mirror.lower()]
        mirrors = matching + others

    return mirrors


def _download_with_httpx(
    url: str,
    dest: Path,
    client: httpx.Client,
    max_retries: int = 3,
    on_progress: ProgressCallback | None = None,
) -> int:
    """Stream a URL to ``dest`` using a ``.part`` file with HTTP Range resume."""
    part_path = dest.with_name(f"{dest.name}.part")
    dest.parent.mkdir(parents=True, exist_ok=True)

    for attempt in range(max_retries + 1):
        existing_size = part_path.stat().st_size if part_path.exists() else 0
        headers = {"User-Agent": USER_AGENT}
        if existing_size > 0:
            headers["Range"] = f"bytes={existing_size}-"

        try:
            with client.stream(
                "GET",
                url,
                headers=headers,
                follow_redirects=True,
            ) as response:
                if response.status_code == 416:
                    # Requested range not satisfiable -> assume file is already complete
                    part_path.replace(dest)
                    return dest.stat().st_size

                if response.status_code in _RETRYABLE_STATUSES:
                    if attempt < max_retries:
                        retry_after = response.headers.get("Retry-After")
                        delay = (
                            float(retry_after)
                            if retry_after and retry_after.isdigit()
                            else min(2**attempt, 16)
                        )
                        time.sleep(delay)
                        continue
                    response.raise_for_status()

                response.raise_for_status()

                mode = "ab" if (existing_size > 0 and response.status_code == 206) else "wb"
                downloaded = existing_size if mode == "ab" else 0
                total_header = response.headers.get("Content-Length")
                total_bytes: int | None = None
                if total_header and total_header.isdigit():
                    total_bytes = downloaded + int(total_header)

                with part_path.open(mode) as fh:
                    for chunk in response.iter_bytes(chunk_size=_CHUNK_SIZE):
                        if not chunk:
                            continue
                        fh.write(chunk)
                        downloaded += len(chunk)
                        if on_progress is not None:
                            on_progress(downloaded, total_bytes)

            part_path.replace(dest)
            return dest.stat().st_size

        except (httpx.TransportError, httpx.TimeoutException):
            if attempt >= max_retries:
                raise
            time.sleep(min(2**attempt, 16))

    raise RuntimeError(f"Exhausted retries downloading {url}")


def _download_with_aria2c(
    url: str,
    dest: Path,
    connections: int = 8,
) -> int:
    """Download using aria2c with polite connection caps and resume enabled."""
    dest.parent.mkdir(parents=True, exist_ok=True)
    safe_conn = max(1, min(connections, 16))
    cmd = [
        "aria2c",
        "--continue=true",
        "--auto-file-renaming=false",
        "--allow-overwrite=true",
        f"--max-connection-per-server={safe_conn}",
        f"--split={safe_conn}",
        "--min-split-size=1M",
        "--retry-wait=2",
        "--max-tries=5",
        "--summary-interval=0",
        "--console-log-level=warn",
        "-d",
        str(dest.parent),
        "-o",
        dest.name,
        url,
    ]
    proc = subprocess.run(cmd, check=False)
    if proc.returncode != 0:
        raise RuntimeError(f"aria2c exited with status {proc.returncode} for {url}")
    if not dest.is_file():
        raise RuntimeError(f"aria2c reported success but output missing: {dest}")
    return dest.stat().st_size


def _convert_sra_to_fastq(
    sra_path: Path,
    out_dir: Path,
    threads: int,
    tmp_dir: Path | None,
    compress: bool,
    keep_sra: bool,
) -> list[Path]:
    """Convert a downloaded ``.sra`` file to FASTQ(.gz) safely.

    Checks exit status and output presence *before* removing the source `.sra`
    and avoids ``pigz`` thread oversubscription.
    """
    fasterq = shutil.which("fasterq-dump")
    if not fasterq:
        raise RuntimeError(
            "fasterq-dump not found on PATH. Install sra-tools or pass --format fastq."
        )

    accession = sra_path.stem
    cmd = [
        fasterq,
        str(sra_path),
        "-O",
        str(out_dir),
        "--split-files",
        "--threads",
        str(max(1, threads)),
    ]
    if tmp_dir is not None:
        tmp_dir.mkdir(parents=True, exist_ok=True)
        cmd.extend(["--temp", str(tmp_dir)])

    proc = subprocess.run(cmd, check=False)
    if proc.returncode != 0:
        raise RuntimeError(
            f"fasterq-dump failed (exit {proc.returncode}); keeping {sra_path}"
        )

    produced = sorted(out_dir.glob(f"{accession}*.fastq"))
    if not produced:
        raise RuntimeError(
            f"fasterq-dump produced no FASTQ files for {accession}; keeping {sra_path}"
        )

    final_files: list[Path] = []
    if compress:
        pigz = shutil.which("pigz")
        for fq in produced:
            # Run sequentially with full thread budget to avoid N^2 oversubscription
            if pigz:
                comp_cmd = [pigz, "-f", "-p", str(max(1, threads)), str(fq)]
            else:
                comp_cmd = ["gzip", "-f", str(fq)]
            cproc = subprocess.run(comp_cmd, check=False)
            if cproc.returncode != 0:
                raise RuntimeError(f"Compression failed for {fq}; keeping {sra_path}")
            final_files.append(fq.with_name(f"{fq.name}.gz"))
    else:
        final_files = produced

    if not keep_sra and sra_path.exists():
        sra_path.unlink()

    return final_files


def fetch_file(
    record: DatasetRecord,
    resolved: ResolvedFile,
    out_dir: Path,
    *,
    client: httpx.Client | None = None,
    strict_full: bool = True,
    preferred_mirror: str = "auto",
    engine: str = "auto",
    aria2_connections: int = 8,
    skip_md5: bool = False,
    skip_audit: bool = False,
    audit_reads: int = 1000,
    convert_sra: bool = True,
    keep_sra: bool = False,
    threads: int | None = None,
    tmp_dir: Path | None = None,
    on_progress: ProgressCallback | None = None,
) -> list[DownloadResult]:
    """Download, verify checksum, optionally convert, and audit one resolved file."""
    dest = out_dir / resolved.filename
    out_dir.mkdir(parents=True, exist_ok=True)
    num_threads = threads or os.cpu_count() or 4

    # 1. Skip cleanly if already present and verified
    if dest.is_file() and dest.stat().st_size > 0:
        checksum_ok: bool | None = None
        actual_csum: str | None = None
        if resolved.checksum and not skip_md5:
            checksum_ok, actual_csum = verify_checksum(
                dest, resolved.checksum, algorithm=resolved.checksum_type
            )
        if checksum_ok is not False:
            audit_res = (
                audit_fastq_quality(dest, sample_reads=audit_reads)
                if (not skip_audit and is_fastq_path(dest))
                else None
            )
            return [
                DownloadResult(
                    accession=record.accession,
                    database=record.database,
                    filename=dest.name,
                    local_path=str(dest),
                    mirror_used="local-cache",
                    size_bytes=dest.stat().st_size,
                    skipped=True,
                    ok=True,
                    checksum_verified=checksum_ok,
                    checksum_expected=resolved.checksum,
                    checksum_actual=actual_csum,
                    audit=audit_res,
                    read_mate=resolved.read_mate,
                    study_accession=record.study_accession,
                    sample_accession=record.sample_accession,
                    library_layout=record.library_layout,
                )
            ]

    mirrors = _select_mirrors(resolved, strict_full=strict_full, preferred_mirror=preferred_mirror)
    if not mirrors:
        return [
            DownloadResult(
                accession=record.accession,
                database=record.database,
                filename=resolved.filename,
                local_path=None,
                ok=False,
                error=(
                    "No full-quality mirror available under --strict-full "
                    "(pass --lite to allow .sralite files)."
                ),
                read_mate=resolved.read_mate,
                study_accession=record.study_accession,
                sample_accession=record.sample_accession,
                library_layout=record.library_layout,
            )
        ]

    use_aria2 = engine == "aria2c" or (engine == "auto" and shutil.which("aria2c") is not None)
    # Use httpx for small metadata/structure files or when a mock client is injected
    if client is not None and engine == "auto":
        use_aria2 = False

    owns_client = client is None
    http_client = client or httpx.Client(
        timeout=httpx.Timeout(connect=20.0, read=60.0, write=30.0, pool=20.0),
        headers={"User-Agent": USER_AGENT},
    )

    last_error: str | None = None
    try:
        for mirror in mirrors:
            started = time.perf_counter()
            try:
                if use_aria2 and mirror.url.startswith(("http://", "https://", "ftp://")):
                    size = _download_with_aria2c(
                        mirror.url, dest, connections=aria2_connections
                    )
                else:
                    size = _download_with_httpx(
                        mirror.url,
                        dest,
                        http_client,
                        on_progress=on_progress,
                    )
                elapsed = time.perf_counter() - started

                # 2. Checksum verification
                checksum_ok = None
                actual_csum = None
                if resolved.checksum and not skip_md5:
                    checksum_ok, actual_csum = verify_checksum(
                        dest, resolved.checksum, algorithm=resolved.checksum_type
                    )
                    if not checksum_ok:
                        last_error = (
                            f"{resolved.checksum_type.upper()} mismatch on {mirror.mirror}: "
                            f"expected {resolved.checksum}, got {actual_csum}"
                        )
                        dest.unlink(missing_ok=True)
                        continue

                # 3. Optional .sra -> .fastq.gz conversion
                if convert_sra and resolved.file_format in {"sra", "sralite"}:
                    converted = _convert_sra_to_fastq(
                        dest,
                        out_dir,
                        threads=num_threads,
                        tmp_dir=tmp_dir,
                        compress=True,
                        keep_sra=keep_sra,
                    )
                    results: list[DownloadResult] = []
                    for idx, fq_path in enumerate(converted, start=1):
                        audit_res = (
                            audit_fastq_quality(fq_path, sample_reads=audit_reads)
                            if (not skip_audit and is_fastq_path(fq_path))
                            else None
                        )
                        mate = idx if len(converted) == 2 else None
                        results.append(
                            DownloadResult(
                                accession=record.accession,
                                database=record.database,
                                filename=fq_path.name,
                                local_path=str(fq_path),
                                mirror_used=mirror.mirror,
                                url_used=mirror.url,
                                size_bytes=fq_path.stat().st_size,
                                elapsed_seconds=elapsed,
                                ok=True,
                                checksum_verified=checksum_ok,
                                checksum_expected=resolved.checksum,
                                checksum_actual=actual_csum,
                                audit=audit_res,
                                read_mate=mate,
                                study_accession=record.study_accession,
                                sample_accession=record.sample_accession,
                                library_layout=record.library_layout,
                            )
                        )
                    return results

                # 4. Phred quality audit for FASTQ files
                audit_res = (
                    audit_fastq_quality(dest, sample_reads=audit_reads)
                    if (not skip_audit and is_fastq_path(dest))
                    else None
                )
                if (
                    strict_full
                    and audit_res is not None
                    and audit_res.verdict == QualityVerdict.SRA_LITE
                    and mirror != mirrors[-1]
                ):
                    last_error = (
                        f"Mirror {mirror.mirror} served simplified SRA Lite scores; "
                        "trying next mirror."
                    )
                    dest.unlink(missing_ok=True)
                    continue

                return [
                    DownloadResult(
                        accession=record.accession,
                        database=record.database,
                        filename=dest.name,
                        local_path=str(dest),
                        mirror_used=mirror.mirror,
                        url_used=mirror.url,
                        size_bytes=size,
                        elapsed_seconds=elapsed,
                        ok=True,
                        checksum_verified=checksum_ok,
                        checksum_expected=resolved.checksum,
                        checksum_actual=actual_csum,
                        audit=audit_res,
                        read_mate=resolved.read_mate,
                        study_accession=record.study_accession,
                        sample_accession=record.sample_accession,
                        library_layout=record.library_layout,
                    )
                ]
            except Exception as exc:  # noqa: BLE001
                last_error = f"{mirror.mirror}: {exc}"
                continue

        return [
            DownloadResult(
                accession=record.accession,
                database=record.database,
                filename=resolved.filename,
                local_path=None,
                ok=False,
                error=last_error or "All mirrors failed.",
                read_mate=resolved.read_mate,
                study_accession=record.study_accession,
                sample_accession=record.sample_accession,
                library_layout=record.library_layout,
            )
        ]
    finally:
        if owns_client:
            http_client.close()
