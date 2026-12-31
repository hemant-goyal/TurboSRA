"""Tests for downloader resume/retry/failover and manifest/samplesheet exports."""

import csv
import gzip
import hashlib
import json
from pathlib import Path

import httpx

from turbosra.downloader import fetch_file
from turbosra.manifest import (
    write_citation_txt,
    write_manifest_json,
    write_nfcore_samplesheet,
)
from turbosra.models import (
    DatasetRecord,
    IdentifierKind,
    MirrorURL,
    QualityVerdict,
    ResolvedFile,
    RunManifest,
)


def _gzip_fastq(quals: list[str]) -> bytes:
    text = "".join(f"@R{i}\n{'A'*len(q)}\n+\n{q}\n" for i, q in enumerate(quals, 1))
    return gzip.compress(text.encode("ascii"))


def test_fetch_file_fails_over_on_sra_lite_and_verifies_md5(tmp_path: Path) -> None:
    lite_payload = _gzip_fastq(["?" * 20] * 12)
    full_payload = _gzip_fastq(["AAABBBDDDEEFFFGGGHHH"] * 12)
    full_md5 = hashlib.md5(full_payload).hexdigest()

    def handler(request: httpx.Request) -> httpx.Response:
        if "mirror-bad" in str(request.url):
            return httpx.Response(200, content=lite_payload)
        return httpx.Response(200, content=full_payload)

    record = DatasetRecord(
        accession="SRR100",
        database="ena",
        kind=IdentifierKind.READ_RUN,
        study_accession="SRP100",
        library_layout="PAIRED",
    )
    # Without checksum, failover must be triggered purely by the Phred SRA Lite audit
    rfile = ResolvedFile(
        filename="SRR100_1.fastq.gz",
        mirrors=[
            MirrorURL(url="https://mirror-bad.example/SRR100_1.fastq.gz", mirror="bad"),
            MirrorURL(url="https://mirror-good.example/SRR100_1.fastq.gz", mirror="good"),
        ],
        file_format="fastq.gz",
        read_mate=1,
    )

    with httpx.Client(transport=httpx.MockTransport(handler)) as client:
        results = fetch_file(record, rfile, tmp_path, client=client, strict_full=True)

    assert len(results) == 1
    res = results[0]
    assert res.ok is True
    assert res.mirror_used == "good"
    assert res.audit is not None
    assert res.audit.verdict == QualityVerdict.FULL

    # Now verify checksum + local verified cache hit
    rfile.checksum = full_md5
    rfile.checksum_type = "md5"
    with httpx.Client(transport=httpx.MockTransport(handler)) as client:
        cached = fetch_file(record, rfile, tmp_path, client=client, strict_full=True)
    assert cached[0].skipped is True
    assert cached[0].checksum_verified is True
    assert cached[0].mirror_used == "local-cache"


def test_fetch_file_rejects_sralite_mirror_under_strict_full(tmp_path: Path) -> None:
    record = DatasetRecord(
        accession="SRR200",
        database="ncbi",
        kind=IdentifierKind.READ_RUN,
    )
    rfile = ResolvedFile(
        filename="SRR200.sralite",
        mirrors=[
            MirrorURL(
                url="https://ncbi.example/SRR200.sralite",
                mirror="ncbi-sra-lite",
                is_lite=True,
                file_format="sralite",
            )
        ],
        file_format="sralite",
    )
    results = fetch_file(record, rfile, tmp_path, strict_full=True)
    assert results[0].ok is False
    assert "strict-full" in (results[0].error or "")


def test_fetch_file_resumes_part_file_with_range_header(tmp_path: Path) -> None:
    full_data = b"0123456789ABCDEF" * 4
    part = tmp_path / "data.bin.part"
    part.write_bytes(full_data[:16])

    seen_ranges: list[str] = []

    def handler(request: httpx.Request) -> httpx.Response:
        rng = request.headers.get("Range", "")
        seen_ranges.append(rng)
        if rng == "bytes=16-":
            return httpx.Response(206, content=full_data[16:])
        return httpx.Response(200, content=full_data)

    record = DatasetRecord(accession="zenodo:1", database="zenodo", kind=IdentifierKind.ZENODO)
    rfile = ResolvedFile(
        filename="data.bin",
        mirrors=[MirrorURL(url="https://zenodo.example/data.bin", mirror="zenodo")],
        file_format="bin",
    )
    with httpx.Client(transport=httpx.MockTransport(handler)) as client:
        res = fetch_file(record, rfile, tmp_path, client=client, skip_audit=True)

    assert res[0].ok is True
    assert seen_ranges == ["bytes=16-"]
    assert (tmp_path / "data.bin").read_bytes() == full_data


def test_manifest_samplesheet_and_citation_exports(tmp_path: Path) -> None:
    fq1 = _gzip_fastq(["AAA?ABBBDEEDDDDEGGGFGGIIH"] * 10)
    fq2 = _gzip_fastq(["CCC?DEEEFFFFGGGGHHHIIIIJJ"] * 10)
    r1_url = "https://ena.example/SRR1_1.fastq.gz"
    r2_url = "https://ena.example/SRR1_2.fastq.gz"

    def handler(request: httpx.Request) -> httpx.Response:
        return httpx.Response(200, content=fq1 if "_1" in str(request.url) else fq2)

    rec = DatasetRecord(
        accession="SRR1",
        database="ena",
        kind=IdentifierKind.READ_RUN,
        study_accession="SRP1",
        library_layout="PAIRED",
    )
    files = [
        ResolvedFile(
            filename="SRR1_1.fastq.gz",
            mirrors=[MirrorURL(url=r1_url, mirror="ena-fastq-https")],
            checksum=hashlib.md5(fq1).hexdigest(),
            read_mate=1,
        ),
        ResolvedFile(
            filename="SRR1_2.fastq.gz",
            mirrors=[MirrorURL(url=r2_url, mirror="ena-fastq-https")],
            checksum=hashlib.md5(fq2).hexdigest(),
            read_mate=2,
        ),
    ]
    dls = []
    with httpx.Client(transport=httpx.MockTransport(handler)) as client:
        for f in files:
            dls.extend(fetch_file(rec, f, tmp_path, client=client))

    manifest = RunManifest(records=[rec], downloads=dls, strict_full=True)
    m_path = write_manifest_json(manifest, tmp_path / "manifest.json")
    s_path = write_nfcore_samplesheet(dls, tmp_path / "samplesheet.csv")
    c_path = write_citation_txt(manifest, tmp_path / "CITATION.txt")

    data = json.loads(m_path.read_text(encoding="utf-8"))
    assert data["summary"]["files_ok"] == 2
    assert data["summary"]["sra_lite_detected"] == 0

    assert s_path is not None
    assert b"\r\n" not in s_path.read_bytes()
    rows = list(csv.DictReader(s_path.open("r", encoding="utf-8")))
    assert len(rows) == 1
    assert rows[0]["sample"] == "SRR1"
    assert rows[0]["fastq_1"].endswith("SRR1_1.fastq.gz")
    assert rows[0]["fastq_2"].endswith("SRR1_2.fastq.gz")
    assert rows[0]["md5_verified"] == "true"
    assert rows[0]["phred_verdict"] == "FULL"

    assert "TurboSRA v2.0.0" in c_path.read_text(encoding="utf-8")
