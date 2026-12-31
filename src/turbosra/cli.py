"""TurboSRA v2.0 command-line interface."""

from __future__ import annotations

import json
import shlex
import sys
from concurrent.futures import ThreadPoolExecutor, as_completed
from pathlib import Path

import httpx
import typer
from rich.console import Console
from rich.table import Table

from turbosra import __version__
from turbosra.downloader import USER_AGENT, detect_tools, fetch_file, format_bytes
from turbosra.identifier import expand_targets
from turbosra.integrity import audit_fastq_quality
from turbosra.manifest import (
    write_citation_txt,
    write_manifest_json,
    write_nfcore_samplesheet,
)
from turbosra.models import DatasetRecord, DownloadResult, QualityVerdict, RunManifest
from turbosra.providers import PROVIDERS, resolve_target
from turbosra.providers.ena import search_ena

app = typer.Typer(
    name="turbosra",
    help=(
        "Fast, integrity-verified CLI to resolve, audit, and download data from "
        "SRA, ENA, GEO, NCBI Datasets, UniProt, PDB, AlphaFold, PRIDE, and Zenodo."
    ),
    no_args_is_help=True,
    add_completion=False,
)

console = Console()
err_console = Console(stderr=True)


def _version_callback(value: bool) -> None:
    if value:
        console.print(f"turbosra {__version__}")
        raise typer.Exit()


@app.callback()
def main(
    version: bool = typer.Option(
        False,
        "--version",
        "-V",
        callback=_version_callback,
        is_eager=True,
        help="Show TurboSRA version and exit.",
    ),
) -> None:
    """TurboSRA v2.0: Universal verified science-database downloader."""


def _make_client(timeout: float = 30.0) -> httpx.Client:
    return httpx.Client(
        timeout=httpx.Timeout(connect=15.0, read=timeout, write=30.0, pool=15.0),
        headers={"User-Agent": USER_AGENT},
    )


def _resolve_all(
    targets: list[str],
    *,
    preferred_format: str,
    strict_full: bool,
    mirror: str,
    client: httpx.Client,
) -> tuple[list[DatasetRecord], list[tuple[str, str]]]:
    expanded = expand_targets(targets)
    records: list[DatasetRecord] = []
    errors: list[tuple[str, str]] = []
    seen_keys: set[tuple[str, str]] = set()

    for target in expanded:
        try:
            found = resolve_target(
                target,
                client,
                preferred_format=preferred_format,
                strict_full=strict_full,
                mirror=mirror,
            )
            if not found:
                errors.append((target, "No downloadable files found."))
                continue
            for rec in found:
                key = (rec.database, rec.accession)
                if key not in seen_keys:
                    records.append(rec)
                    seen_keys.add(key)
        except Exception as exc:  # noqa: BLE001
            errors.append((target, str(exc)))

    return records, errors


def _render_records_table(records: list[DatasetRecord]) -> None:
    table = Table(title="Resolved Datasets", show_lines=False)
    table.add_column("Database", style="cyan", no_wrap=True)
    table.add_column("Accession", style="bold", no_wrap=True)
    table.add_column("Files", justify="right", no_wrap=True)
    table.add_column("Size", justify="right", no_wrap=True)
    table.add_column("Layout / Format", no_wrap=True)
    table.add_column("Mirror", style="green", overflow="fold")
    table.add_column("Checksum", justify="center", no_wrap=True)

    total_bytes = 0
    total_files = 0
    for rec in records:
        rec_bytes = rec.total_bytes
        total_bytes += rec_bytes
        total_files += len(rec.files)
        mirrors = sorted({m.mirror for f in rec.files for m in f.mirrors})
        has_md5 = "yes" if any(f.checksum for f in rec.files) else "-"
        fmts = sorted({f.file_format for f in rec.files})
        layout = f"{rec.library_layout} / " if rec.library_layout else ""
        table.add_row(
            rec.database,
            rec.accession,
            str(len(rec.files)),
            format_bytes(rec_bytes) if rec_bytes > 0 else "unknown",
            f"{layout}{','.join(fmts)}",
            ",".join(mirrors),
            has_md5,
        )

    console.print(table)
    total_label = format_bytes(total_bytes) if total_bytes else "unknown"
    console.print(
        f"[bold]{len(records)}[/bold] record(s), "
        f"[bold]{total_files}[/bold] file(s), "
        f"estimated total size: [bold]{total_label}[/bold]."
    )


def _render_results_table(results: list[DownloadResult]) -> None:
    table = Table(title="Download & Integrity Summary", show_lines=False)
    table.add_column("Accession", style="bold", no_wrap=True)
    table.add_column("File", overflow="fold")
    table.add_column("Mirror", style="cyan", no_wrap=True)
    table.add_column("Size", justify="right", no_wrap=True)
    table.add_column("Speed", justify="right", no_wrap=True)
    table.add_column("Checksum", justify="center", no_wrap=True)
    table.add_column("Phred Audit", justify="center", no_wrap=True)
    table.add_column("Status", justify="center", no_wrap=True)

    for res in results:
        if res.checksum_verified is True:
            csum = "[green]OK[/green]"
        elif res.checksum_verified is False:
            csum = "[red]FAIL[/red]"
        else:
            csum = "[dim]-[/dim]"

        if res.audit is None:
            audit_str = "[dim]-[/dim]"
        elif res.audit.verdict == QualityVerdict.FULL:
            audit_str = f"[green]FULL[/green] ({res.audit.unique_qscores}Q)"
        elif res.audit.verdict == QualityVerdict.SRA_LITE:
            audit_str = "[red]SRA-LITE[/red]"
        elif res.audit.verdict == QualityVerdict.BINNED:
            audit_str = f"[yellow]BINNED[/yellow] ({res.audit.unique_qscores}Q)"
        else:
            audit_str = f"[dim]{res.audit.verdict.value}[/dim]"

        if res.ok:
            status = "[cyan]CACHED[/cyan]" if res.skipped else "[green]DONE[/green]"
        else:
            status = "[red]FAILED[/red]"

        speed = (
            f"{res.throughput_mb_s:.1f} MB/s"
            if (res.ok and not res.skipped and res.throughput_mb_s > 0)
            else "-"
        )
        table.add_row(
            res.accession,
            res.filename,
            res.mirror_used or "-",
            format_bytes(res.size_bytes) if res.size_bytes else "-",
            speed,
            csum,
            audit_str,
            status,
        )

    console.print(table)


@app.command()
def resolve(
    targets: list[str] = typer.Argument(
        ..., help="Accessions, DOIs, or path(s) to accession list files."
    ),
    fmt: str = typer.Option(
        "auto", "--format", "-f", help="Preferred format for read archives: auto, fastq, sra."
    ),
    mirror: str = typer.Option(
        "auto", "--mirror", "-m", help="Preferred provider/mirror: auto, ena, ncbi."
    ),
    lite: bool = typer.Option(
        False, "--lite", help="Allow simplified .sralite files when resolving."
    ),
    json_out: bool = typer.Option(
        False, "--json", help="Emit machine-readable JSON (great for scripts & AI agents)."
    ),
) -> None:
    """Resolve scientific identifiers to URLs, checksums, and sizes without downloading."""
    with _make_client() as client:
        records, errors = _resolve_all(
            targets,
            preferred_format=fmt,
            strict_full=not lite,
            mirror=mirror,
            client=client,
        )

    if json_out:
        payload = {
            "records": [r.to_dict() for r in records],
            "errors": [{"target": t, "error": e} for t, e in errors],
            "total_bytes": sum(r.total_bytes for r in records),
        }
        typer.echo(json.dumps(payload, indent=2))
    else:
        if records:
            _render_records_table(records)
        for target, msg in errors:
            err_console.print(f"[red][ERROR][/red] {target}: {msg}")

    if not records and errors:
        raise typer.Exit(code=1)


@app.command()
def fetch(
    targets: list[str] = typer.Argument(
        ..., help="Accessions (SRR/ERR/PRJNA/GSE/GCF/PXD/UniProt/PDB/Zenodo) or list files."
    ),
    out_dir: Path = typer.Option(
        Path("."), "--out", "-o", help="Destination directory for downloaded files."
    ),
    fmt: str = typer.Option(
        "auto", "--format", "-f", help="Preferred read format: auto (FASTQ-first), fastq, sra."
    ),
    mirror: str = typer.Option(
        "auto", "--mirror", "-m", help="Preferred mirror: auto, ena, ncbi."
    ),
    engine: str = typer.Option(
        "auto", "--engine", help="Download engine: auto, httpx, aria2c."
    ),
    concurrency: int = typer.Option(
        2, "--concurrency", "-j", min=1, max=8, help="Concurrent file downloads."
    ),
    connections: int = typer.Option(
        8, "--connections", min=1, max=16, help="Max aria2c connections per file."
    ),
    threads: int | None = typer.Option(
        None, "--threads", "-t", help="CPU threads for fasterq-dump / pigz."
    ),
    tmp_dir: Path | None = typer.Option(
        None, "--tmp-dir", help="Scratch directory for fasterq-dump temporary files."
    ),
    lite: bool = typer.Option(
        False,
        "--lite",
        help="Allow NCBI .sralite files (warning: simplified Q=30/Q=3 quality scores).",
    ),
    keep_sra: bool = typer.Option(
        False, "--keep-sra", "-k", help="Keep intermediate .sra files after conversion."
    ),
    no_convert: bool = typer.Option(
        False, "--no-convert", help="Do not convert .sra files to FASTQ."
    ),
    skip_md5: bool = typer.Option(
        False, "--skip-md5", help="Skip checksum verification."
    ),
    skip_audit: bool = typer.Option(
        False, "--skip-audit", help="Skip Phred quality-score audit on FASTQ files."
    ),
    audit_reads: int = typer.Option(
        1000, "--audit-reads", min=10, help="Number of reads sampled for Phred audit."
    ),
    dry_run: bool = typer.Option(
        False, "--dry-run", help="Show what would be downloaded without transferring bytes."
    ),
    max_gb: float | None = typer.Option(
        None, "--max-gb", help="Abort before downloading if total estimated size exceeds limit."
    ),
    samplesheet: bool = typer.Option(
        True,
        "--samplesheet/--no-samplesheet",
        help="Write nf-core-compatible samplesheet.csv for FASTQ outputs.",
    ),
    manifest_flag: bool = typer.Option(
        True,
        "--manifest/--no-manifest",
        help="Write manifest.json and CITATION.txt provenance files.",
    ),
    json_out: bool = typer.Option(
        False, "--json", help="Emit JSON manifest summary to stdout."
    ),
) -> None:
    """Resolve, download, verify checksums, and audit Phred scores in one command."""
    strict_full = not lite
    with _make_client() as client:
        records, errors = _resolve_all(
            targets,
            preferred_format=fmt,
            strict_full=strict_full,
            mirror=mirror,
            client=client,
        )

    if not json_out:
        for target, msg in errors:
            err_console.print(f"[red][ERROR][/red] {target}: {msg}")

    if not records:
        if json_out:
            typer.echo(
                json.dumps(
                    {
                        "records": [],
                        "downloads": [],
                        "errors": [{"target": t, "error": e} for t, e in errors],
                    },
                    indent=2,
                )
            )
        raise typer.Exit(code=1)

    total_bytes = sum(r.total_bytes for r in records)
    if max_gb is not None and total_bytes > max_gb * (1024**3):
        err_console.print(
            f"[red][ABORT][/red] Estimated size ({format_bytes(total_bytes)}) "
            f"exceeds --max-gb {max_gb}."
        )
        raise typer.Exit(code=2)

    if dry_run:
        if json_out:
            typer.echo(
                json.dumps(
                    {
                        "dry_run": True,
                        "total_bytes": total_bytes,
                        "records": [r.to_dict() for r in records],
                        "errors": [{"target": t, "error": e} for t, e in errors],
                    },
                    indent=2,
                )
            )
        else:
            _render_records_table(records)
            console.print("[yellow]Dry run complete — no files downloaded.[/yellow]")
        return

    out_dir.mkdir(parents=True, exist_ok=True)
    tasks = [(rec, rfile) for rec in records for rfile in rec.files]
    downloads: list[DownloadResult] = []

    if not json_out:
        console.print(
            f"[blue][INFO][/blue] Fetching [bold]{len(tasks)}[/bold] file(s) "
            f"from [bold]{len(records)}[/bold] record(s) into [bold]{out_dir}[/bold] "
            f"(strict-full={'on' if strict_full else 'off'})..."
        )

    def _run_one(rec: DatasetRecord, rfile) -> list[DownloadResult]:
        return fetch_file(
            rec,
            rfile,
            out_dir,
            strict_full=strict_full,
            preferred_mirror=mirror,
            engine=engine,
            aria2_connections=connections,
            skip_md5=skip_md5,
            skip_audit=skip_audit,
            audit_reads=audit_reads,
            convert_sra=not no_convert,
            keep_sra=keep_sra,
            threads=threads,
            tmp_dir=tmp_dir,
        )

    with ThreadPoolExecutor(max_workers=concurrency) as pool:
        futures = [pool.submit(_run_one, rec, rfile) for rec, rfile in tasks]
        for fut in as_completed(futures):
            downloads.extend(fut.result())

    downloads.sort(key=lambda d: (d.accession, d.filename))

    run_manifest = RunManifest(
        version=__version__,
        command=shlex.join(sys.argv),
        strict_full=strict_full,
        records=records,
        downloads=downloads,
    )

    if manifest_flag:
        write_manifest_json(run_manifest, out_dir / "manifest.json")
        write_citation_txt(run_manifest, out_dir / "CITATION.txt")
    if samplesheet:
        sheet = write_nfcore_samplesheet(downloads, out_dir / "samplesheet.csv")
    else:
        sheet = None

    lite_warnings = [
        d for d in downloads if d.audit and d.audit.verdict == QualityVerdict.SRA_LITE
    ]
    failures = [d for d in downloads if not d.ok]

    if json_out:
        typer.echo(json.dumps(run_manifest.to_dict(), indent=2))
    else:
        _render_results_table(downloads)
        if lite_warnings:
            err_console.print(
                f"[yellow][WARN][/yellow] {len(lite_warnings)} file(s) contain simplified "
                "SRA Lite quality scores (flat Q=30/Q=3). Avoid using these for "
                "base-quality-sensitive variant calling without checking alternative mirrors."
            )
        if failures:
            for fail in failures:
                err_console.print(
                    f"[red][ERROR][/red] {fail.accession}/{fail.filename}: {fail.error}"
                )
        if sheet:
            console.print(f"[green][OK][/green] Wrote nf-core samplesheet: {sheet}")
        if manifest_flag:
            console.print(
                f"[green][OK][/green] Wrote provenance manifest: {out_dir / 'manifest.json'}"
            )

    if failures:
        raise typer.Exit(code=1)


@app.command()
def audit(
    files: list[Path] = typer.Argument(..., help="Local .fastq or .fastq.gz files to audit."),
    sample_reads: int = typer.Option(
        1000, "--sample-reads", "-n", min=10, help="Reads to sample per file."
    ),
    phred_offset: int = typer.Option(
        33, "--phred-offset", help="ASCII quality offset (33 for Sanger/Illumina 1.8+)."
    ),
    json_out: bool = typer.Option(False, "--json", help="Emit JSON output."),
    fail_on_lite: bool = typer.Option(
        False, "--fail-on-lite", help="Exit non-zero if any file is SRA_LITE."
    ),
) -> None:
    """Audit FASTQ(.gz) files to detect simplified SRA Lite quality scores."""
    results = [
        audit_fastq_quality(p, sample_reads=sample_reads, phred_offset=phred_offset)
        for p in files
    ]

    if json_out:
        typer.echo(json.dumps([r.to_dict() for r in results], indent=2))
    else:
        table = Table(title="Phred Quality-Score Audit")
        table.add_column("File", style="bold", overflow="fold")
        table.add_column("Verdict", justify="center", no_wrap=True)
        table.add_column("Reads", justify="right", no_wrap=True)
        table.add_column("Unique Q", justify="right", no_wrap=True)
        table.add_column("Range", justify="center", no_wrap=True)
        table.add_column("Mean Q", justify="right", no_wrap=True)
        table.add_column("Flat Q30/Q3", justify="right", no_wrap=True)

        for r in results:
            color = {
                QualityVerdict.FULL: "green",
                QualityVerdict.SRA_LITE: "red",
                QualityVerdict.BINNED: "yellow",
            }.get(r.verdict, "dim")
            q_range = f"{r.min_q}-{r.max_q}" if r.min_q is not None else "-"
            mean_str = f"{r.mean_q:.1f}" if r.mean_q is not None else "-"
            table.add_row(
                r.path,
                f"[{color}]{r.verdict.value}[/{color}]",
                str(r.reads_sampled),
                str(r.unique_qscores),
                q_range,
                mean_str,
                f"{r.flat_q30_or_q3_fraction:.0%}",
            )
        console.print(table)

    if fail_on_lite and any(r.verdict == QualityVerdict.SRA_LITE for r in results):
        raise typer.Exit(code=2)


@app.command()
def search(
    query: str = typer.Argument(..., help="Search keyword (organism, study title, topic)."),
    limit: int = typer.Option(10, "--limit", "-n", min=1, max=100, help="Max results."),
    json_out: bool = typer.Option(False, "--json", help="Emit JSON output."),
) -> None:
    """Search ENA/SRA for sequencing datasets matching a keyword."""
    with _make_client() as client:
        hits = search_ena(query, client, limit=limit)

    if json_out:
        typer.echo(json.dumps(hits, indent=2))
        return

    if not hits:
        console.print(f"[yellow]No ENA datasets found for '{query}'.[/yellow]")
        return

    table = Table(title=f"ENA Search Results: {query}")
    table.add_column("Run", style="bold cyan")
    table.add_column("Study")
    table.add_column("Organism")
    table.add_column("Platform")
    table.add_column("Layout")
    table.add_column("Title", max_width=45)

    for row in hits:
        table.add_row(
            row.get("run_accession", ""),
            row.get("study_accession", ""),
            row.get("scientific_name", ""),
            row.get("instrument_platform", ""),
            row.get("library_layout", ""),
            (row.get("experiment_title") or "")[:45],
        )
    console.print(table)


@app.command()
def databases() -> None:
    """List all supported science database provider plugins and example IDs."""
    table = Table(title="Supported Science Databases")
    table.add_column("Provider", style="bold cyan")
    table.add_column("Description")
    table.add_column("Examples", style="green")

    for provider in PROVIDERS:
        table.add_row(
            provider.name,
            provider.description,
            ", ".join(provider.example_ids),
        )
    console.print(table)


@app.command()
def doctor() -> None:
    """Check runtime environment and optional acceleration/conversion tools."""
    tools = detect_tools()
    table = Table(title="TurboSRA Environment Check")
    table.add_column("Component", style="bold")
    table.add_column("Status", justify="center")
    table.add_column("Path / Note")

    table.add_row("Python", "[green]OK[/green]", sys.version.split()[0])
    table.add_row("httpx (built-in engine)", "[green]OK[/green]", "Resume + retry ready")

    hints = {
        "aria2c": "Optional — parallel HTTP downloads (brew/apt/mamba install aria2)",
        "fasterq-dump": (
            "Optional — needed only for .sra conversion "
            "(mamba install -c bioconda sra-tools)"
        ),
        "srapath": "Optional — NCBI mirror fallback (bundled with sra-tools)",
        "pigz": "Optional — multi-threaded gzip for .sra conversion",
        "gzip": "Standard gzip fallback",
        "ascp": "Optional — Aspera high-speed transfer",
    }
    for name, path in tools.items():
        if path:
            table.add_row(name, "[green]FOUND[/green]", path)
        else:
            table.add_row(name, "[yellow]MISSING[/yellow]", hints.get(name, ""))
    console.print(table)


if __name__ == "__main__":
    app()
