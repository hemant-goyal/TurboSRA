"""Tests for checksum verification and Phred SRA Lite quality auditing."""

import gzip
import hashlib
from pathlib import Path

from turbosra.integrity import audit_fastq_quality, compute_checksum, verify_checksum
from turbosra.models import QualityVerdict


def _make_fastq_bytes(qualities: list[str]) -> bytes:
    lines: list[str] = []
    for idx, q in enumerate(qualities, start=1):
        seq = "A" * len(q)
        lines.append(f"@READ.{idx} length={len(q)}\n{seq}\n+\n{q}\n")
    return "".join(lines).encode("ascii")


def test_checksum_helpers(tmp_path: Path) -> None:
    target = tmp_path / "sample.bin"
    payload = b"turbo-sra-integrity-check"
    target.write_bytes(payload)

    expected_md5 = hashlib.md5(payload).hexdigest()
    expected_sha256 = hashlib.sha256(payload).hexdigest()

    assert compute_checksum(target, "md5") == expected_md5
    assert compute_checksum(target, "sha256") == expected_sha256

    ok, actual = verify_checksum(target, expected_md5.upper(), "md5")
    assert ok is True
    assert actual == expected_md5

    bad, _ = verify_checksum(target, "0" * 32, "md5")
    assert bad is False


def test_audit_detects_full_phred_scores_gzipped(tmp_path: Path) -> None:
    fq = tmp_path / "full.fastq.gz"
    quals = ["AAA?ABBBDEEDDDDEGGGFGGIIH"] * 20
    with gzip.open(fq, "wb") as fh:
        fh.write(_make_fastq_bytes(quals))

    res = audit_fastq_quality(fq, sample_reads=100)
    assert res.verdict == QualityVerdict.FULL
    assert res.reads_sampled == 20
    assert res.unique_qscores >= 6
    assert res.flat_q30_or_q3_fraction == 0.0


def test_audit_detects_sra_lite_flat_q30_and_q3(tmp_path: Path) -> None:
    fq = tmp_path / "lite.fastq"
    # ASCII '?' = 63 = Q30 (pass); ASCII '$' = 36 = Q3 (reject)
    quals = ["?" * 25] * 18 + ["$" * 25] * 2
    fq.write_bytes(_make_fastq_bytes(quals))

    res = audit_fastq_quality(fq, sample_reads=100)
    assert res.verdict == QualityVerdict.SRA_LITE
    assert res.reads_sampled == 20
    assert res.unique_qscores == 2
    assert res.flat_q30_or_q3_fraction == 1.0


def test_audit_detects_binned_scores(tmp_path: Path) -> None:
    fq = tmp_path / "binned.fastq"
    quals = ["27;?27;?27;?27;?27;?"] * 10
    fq.write_bytes(_make_fastq_bytes(quals))

    res = audit_fastq_quality(fq, sample_reads=100)
    assert res.verdict == QualityVerdict.BINNED
    assert res.unique_qscores == 4


def test_audit_empty_file(tmp_path: Path) -> None:
    fq = tmp_path / "empty.fastq"
    fq.write_bytes(b"")
    res = audit_fastq_quality(fq)
    assert res.verdict == QualityVerdict.EMPTY
