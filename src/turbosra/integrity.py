"""File checksum verification and FASTQ Phred quality-score auditing."""

from __future__ import annotations

import gzip
import hashlib
from pathlib import Path
from typing import BinaryIO

from turbosra.models import AuditResult, QualityVerdict

_HASH_CHUNK_SIZE = 1024 * 1024  # 1 MiB


def compute_checksum(path: str | Path, algorithm: str = "md5") -> str:
    """Compute a streaming hex digest (md5 or sha256) for a local file."""
    algo = algorithm.lower()
    if algo not in {"md5", "sha256", "sha1"}:
        raise ValueError(f"Unsupported checksum algorithm: {algorithm}")

    hasher = hashlib.new(algo)
    with Path(path).open("rb") as fh:
        while chunk := fh.read(_HASH_CHUNK_SIZE):
            hasher.update(chunk)
    return hasher.hexdigest()


def verify_checksum(
    path: str | Path, expected: str, algorithm: str = "md5"
) -> tuple[bool, str]:
    """Verify a file matches an expected digest. Returns ``(is_valid, actual)``."""
    actual = compute_checksum(path, algorithm=algorithm)
    return actual.lower() == expected.strip().lower(), actual


def _open_fastq(path: Path) -> BinaryIO:
    """Open plain or gzipped FASTQ transparently."""
    with path.open("rb") as probe:
        magic = probe.read(2)
    if magic == b"\x1f\x8b":
        return gzip.open(path, "rb")  # type: ignore[return-value]
    return path.open("rb")


def is_fastq_path(path: str | Path) -> bool:
    """Return True if a filename looks like a FASTQ file."""
    name = Path(path).name.lower()
    return name.endswith((".fastq", ".fq", ".fastq.gz", ".fq.gz"))


def audit_fastq_quality(
    path: str | Path,
    sample_reads: int = 1000,
    phred_offset: int = 33,
) -> AuditResult:
    """Sample a FASTQ(.gz) file and detect SRA Lite / simplified quality scores.

    NCBI's SRA Lite format replaces per-base Phred scores with a constant value
    per read: Q=30 (ASCII ``?``) for ``Read_Filter=pass`` and Q=3 (ASCII ``$``)
    for ``Read_Filter=reject``. This auditor inspects the first ``sample_reads``
    records to classify quality fidelity empirically instead of trusting mirror
    names alone.
    """
    fpath = Path(path)
    if not fpath.is_file():
        return AuditResult(
            path=str(fpath),
            verdict=QualityVerdict.UNKNOWN,
            note="File not found.",
        )

    q_counts: dict[int, int] = {}
    reads_sampled = 0
    bases_sampled = 0
    q_sum = 0
    flat_lite_reads = 0

    try:
        with _open_fastq(fpath) as fh:
            while reads_sampled < sample_reads:
                header = fh.readline()
                if not header:
                    break
                seq = fh.readline()
                plus = fh.readline()
                qual = fh.readline()
                if not (seq and plus and qual):
                    break

                qbytes = qual.rstrip(b"\r\n")
                if not qbytes:
                    continue

                reads_sampled += 1
                read_len = len(qbytes)
                bases_sampled += read_len

                first_byte = qbytes[0]
                is_flat = True
                for b in qbytes:
                    if b != first_byte:
                        is_flat = False
                    q = b - phred_offset
                    q_counts[q] = q_counts.get(q, 0) + 1
                    q_sum += q

                if is_flat and (first_byte - phred_offset) in {3, 30}:
                    flat_lite_reads += 1
    except (OSError, EOFError, ValueError) as exc:
        return AuditResult(
            path=str(fpath),
            verdict=QualityVerdict.UNKNOWN,
            reads_sampled=reads_sampled,
            bases_sampled=bases_sampled,
            note=f"Could not read FASTQ stream: {exc}",
        )

    if reads_sampled == 0 or bases_sampled == 0:
        return AuditResult(
            path=str(fpath),
            verdict=QualityVerdict.EMPTY,
            note="No complete FASTQ records found.",
        )

    unique_q = len(q_counts)
    min_q = min(q_counts)
    max_q = max(q_counts)
    mean_q = round(q_sum / bases_sampled, 2)
    flat_frac = round(flat_lite_reads / reads_sampled, 4)

    # Heuristic grounded in NCBI SRA Lite spec (flat Q=30 pass / Q=3 reject)
    only_lite_scores = set(q_counts).issubset({3, 30})
    if only_lite_scores or flat_frac >= 0.95:
        verdict = QualityVerdict.SRA_LITE
        note = (
            "Simplified SRA Lite quality scores detected "
            f"({flat_frac:.0%} flat Q=30/Q=3 reads)."
        )
    elif unique_q <= 4:
        verdict = QualityVerdict.BINNED
        note = f"Low quality-score entropy ({unique_q} distinct Q values; possibly binned)."
    else:
        verdict = QualityVerdict.FULL
        note = f"Full per-base Phred distribution ({unique_q} distinct Q values)."

    return AuditResult(
        path=str(fpath),
        verdict=verdict,
        reads_sampled=reads_sampled,
        bases_sampled=bases_sampled,
        unique_qscores=unique_q,
        min_q=min_q,
        max_q=max_q,
        mean_q=mean_q,
        flat_q30_or_q3_fraction=flat_frac,
        note=note,
    )
