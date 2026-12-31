"""CLI smoke tests using Typer's CliRunner."""

import json
from pathlib import Path
from unittest.mock import patch

from typer.testing import CliRunner

from turbosra.cli import app
from turbosra.models import DatasetRecord, IdentifierKind, MirrorURL, ResolvedFile

runner = CliRunner()


def test_cli_version_databases_and_doctor() -> None:
    res = runner.invoke(app, ["--version"])
    assert res.exit_code == 0
    assert "2.0.0" in res.stdout

    dbs = runner.invoke(app, ["databases"])
    assert dbs.exit_code == 0
    assert "ena" in dbs.stdout
    assert "uniprot" in dbs.stdout
    assert "zenodo" in dbs.stdout

    doc = runner.invoke(app, ["doctor"])
    assert doc.exit_code == 0
    assert "httpx" in doc.stdout


def test_cli_audit_fail_on_lite(tmp_path: Path) -> None:
    lite_fq = tmp_path / "lite.fastq"
    lite_fq.write_text("@r1\nACGT\n+\n????\n" * 10, encoding="utf-8")

    res = runner.invoke(app, ["audit", str(lite_fq), "--json", "--fail-on-lite"])
    assert res.exit_code == 2
    payload = json.loads(res.stdout)
    assert payload[0]["verdict"] == "SRA_LITE"


def test_cli_resolve_json_and_fetch_dry_run() -> None:
    fake_rec = DatasetRecord(
        accession="SRR1274307",
        database="ena",
        kind=IdentifierKind.READ_RUN,
        files=[
            ResolvedFile(
                filename="SRR1274307.fastq.gz",
                mirrors=[MirrorURL(url="https://ena.example/SRR1274307.fastq.gz", mirror="ena")],
                size_bytes=123456,
                checksum="abc123",
            )
        ],
    )
    with patch("turbosra.cli.resolve_target", return_value=[fake_rec]):
        res = runner.invoke(app, ["resolve", "SRR1274307", "--json"])
        assert res.exit_code == 0
        payload = json.loads(res.stdout)
        assert payload["total_bytes"] == 123456
        assert payload["records"][0]["accession"] == "SRR1274307"

        dry = runner.invoke(app, ["fetch", "SRR1274307", "--dry-run", "--json"])
        assert dry.exit_code == 0
        dry_payload = json.loads(dry.stdout)
        assert dry_payload["dry_run"] is True
