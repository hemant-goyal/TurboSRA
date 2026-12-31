"""Tests for universal scientific identifier classification and file expansion."""

from pathlib import Path

import pytest

from turbosra.identifier import expand_targets, normalize_identifier
from turbosra.models import IdentifierKind


@pytest.mark.parametrize(
    ("raw", "expected_acc", "expected_kind"),
    [
        ("SRR1274307", "SRR1274307", IdentifierKind.READ_RUN),
        ("err164407", "ERR164407", IdentifierKind.READ_RUN),
        ("DRR001970", "DRR001970", IdentifierKind.READ_RUN),
        ("SRX477044", "SRX477044", IdentifierKind.READ_EXPERIMENT),
        ("SRS1904245", "SRS1904245", IdentifierKind.READ_SAMPLE),
        ("SRP260223", "SRP260223", IdentifierKind.READ_STUDY),
        ("PRJNA257197", "PRJNA257197", IdentifierKind.BIOPROJECT),
        ("PRJEB12345", "PRJEB12345", IdentifierKind.BIOPROJECT),
        ("SAMN01234567", "SAMN01234567", IdentifierKind.BIOSAMPLE),
        ("GSE110004", "GSE110004", IdentifierKind.GEO),
        ("GSM2976081", "GSM2976081", IdentifierKind.GEO),
        ("GCF_000005845.2", "GCF_000005845.2", IdentifierKind.GENOME_ASSEMBLY),
        ("GCA_000001405.29", "GCA_000001405.29", IdentifierKind.GENOME_ASSEMBLY),
        ("PXD000561", "PXD000561", IdentifierKind.PRIDE),
        ("P04637", "P04637", IdentifierKind.UNIPROT),
        ("uniprot:q9y6k9", "Q9Y6K9", IdentifierKind.UNIPROT),
        ("pdb:1tup", "1TUP", IdentifierKind.PDB),
        ("4HHB", "4HHB", IdentifierKind.PDB),
        ("alphafold:P04637", "P04637", IdentifierKind.ALPHAFOLD),
        ("AF-P04637-F1", "P04637", IdentifierKind.ALPHAFOLD),
        ("zenodo:1234567", "1234567", IdentifierKind.ZENODO),
        ("10.5281/zenodo.1234567", "1234567", IdentifierKind.ZENODO),
        ("https://doi.org/10.5281/zenodo.98765", "98765", IdentifierKind.ZENODO),
        ("https://zenodo.org/records/55555", "55555", IdentifierKind.ZENODO),
        ("doi:10.1038/s41586-021-03819-2", "10.1038/s41586-021-03819-2", IdentifierKind.DOI),
        ("not-an-id", "not-an-id", IdentifierKind.UNKNOWN),
    ],
)
def test_normalize_identifier(
    raw: str, expected_acc: str, expected_kind: IdentifierKind
) -> None:
    acc, kind = normalize_identifier(raw)
    assert acc == expected_acc
    assert kind == expected_kind


def test_expand_targets_from_file_and_deduplication(tmp_path: Path) -> None:
    acc_file = tmp_path / "list.txt"
    acc_file.write_text(
        "# Comment line\n"
        "\n"
        "SRR1274307\n"
        "SRR1274308,extra_metadata_column\n"
        "SRR1274307\n"
        "ERR164407 some note\n",
        encoding="utf-8",
    )
    expanded = expand_targets([str(acc_file), "PRJNA257197", "ERR164407"])
    assert expanded == ["SRR1274307", "SRR1274308", "ERR164407", "PRJNA257197"]
