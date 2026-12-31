"""Provenance manifest, nf-core samplesheet, and methods-section export."""

from __future__ import annotations

import csv
import json
from collections import defaultdict
from pathlib import Path

from turbosra.models import DownloadResult, QualityVerdict, RunManifest


def write_manifest_json(manifest: RunManifest, path: Path) -> Path:
    """Write a complete JSON provenance manifest for reproducibility and tooling."""
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(manifest.to_dict(), indent=2) + "\n", encoding="utf-8")
    return path


def write_nfcore_samplesheet(downloads: list[DownloadResult], path: Path) -> Path | None:
    """Generate an nf-core-compatible ``samplesheet.csv`` for FASTQ downloads.

    Columns: ``sample,fastq_1,fastq_2,strandedness,study,mirror,md5_ok,phred_verdict``.
    Returns ``None`` if no successful FASTQ downloads are present.
    """
    grouped: dict[str, list[DownloadResult]] = defaultdict(list)
    for dl in downloads:
        if not dl.ok or not dl.local_path:
            continue
        if not dl.filename.lower().endswith((".fastq", ".fq", ".fastq.gz", ".fq.gz")):
            continue
        grouped[dl.accession].append(dl)

    if not grouped:
        return None

    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="", encoding="utf-8") as fh:
        writer = csv.writer(fh, lineterminator="\n")
        writer.writerow(
            [
                "sample",
                "fastq_1",
                "fastq_2",
                "strandedness",
                "study",
                "mirror",
                "md5_verified",
                "phred_verdict",
            ]
        )
        for sample in sorted(grouped):
            items = sorted(grouped[sample], key=lambda d: (d.read_mate or 0, d.filename))
            fq1 = ""
            fq2 = ""
            for item in items:
                if item.read_mate == 2:
                    fq2 = item.local_path or ""
                elif not fq1:
                    fq1 = item.local_path or ""
                elif not fq2:
                    fq2 = item.local_path or ""

            first = items[0]
            md5_flag = (
                "true"
                if all(i.checksum_verified is True for i in items)
                else (
                    "false"
                    if any(i.checksum_verified is False for i in items)
                    else "unchecked"
                )
            )
            verdicts = {i.audit.verdict.value for i in items if i.audit is not None}
            verdict_str = (
                QualityVerdict.SRA_LITE.value
                if QualityVerdict.SRA_LITE.value in verdicts
                else (next(iter(verdicts)) if verdicts else "UNCHECKED")
            )
            writer.writerow(
                [
                    sample,
                    fq1,
                    fq2,
                    "auto",
                    first.study_accession or "",
                    first.mirror_used or "",
                    md5_flag,
                    verdict_str,
                ]
            )

    return path


def write_citation_txt(manifest: RunManifest, path: Path) -> Path:
    """Write a short Methods/provenance snippet summarizing retrieved datasets."""
    dbs = sorted({r.database for r in manifest.records})
    accs = sorted({r.accession for r in manifest.records})
    lite_count = sum(
        1
        for d in manifest.downloads
        if d.audit and d.audit.verdict == QualityVerdict.SRA_LITE
    )
    ok_count = sum(1 for d in manifest.downloads if d.ok)

    text = (
        f"Datasets ({len(accs)} records from {', '.join(dbs) or 'public archives'}; "
        f"{ok_count} files retrieved) were downloaded and verified using "
        f"TurboSRA v{manifest.version} on {manifest.created_at[:10]}.\n"
        f"Records: {', '.join(accs[:50])}"
        + (f" (+{len(accs) - 50} more)" if len(accs) > 50 else "")
        + "\n"
        f"Strict full-Phred mode: {manifest.strict_full}. "
        f"SRA Lite quality alerts: {lite_count}.\n"
    )
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(text, encoding="utf-8")
    return path
