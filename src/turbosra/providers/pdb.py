"""RCSB PDB and AlphaFold DB 3D protein structure providers."""

from __future__ import annotations

import httpx

from turbosra.models import DatasetRecord, IdentifierKind, MirrorURL, ResolvedFile
from turbosra.providers.base import DatabaseProvider

RCSB_ENTRY_URL = "https://data.rcsb.org/rest/v1/core/entry/{pdb_id}"
RCSB_DOWNLOAD_CIF = "https://files.rcsb.org/download/{pdb_id}.cif.gz"
ALPHAFOLD_API = "https://alphafold.ebi.ac.uk/api/prediction/{uniprot_id}"


class PDBProvider(DatabaseProvider):
    """Fetches macromolecular 3D structures from RCSB PDB (mmCIF)."""

    name = "pdb"
    description = "RCSB Protein Data Bank 3D structures (mmCIF.gz)"
    supported_kinds = (IdentifierKind.PDB,)
    example_ids = ("pdb:1TUP", "4HHB")

    def resolve(
        self,
        accession: str,
        kind: IdentifierKind,
        client: httpx.Client,
        *,
        preferred_format: str = "auto",
        strict_full: bool = True,
    ) -> list[DatasetRecord]:
        pdb_id = accession.upper()
        resp = client.get(RCSB_ENTRY_URL.format(pdb_id=pdb_id), follow_redirects=True)
        if resp.status_code == 404:
            return []
        resp.raise_for_status()
        data = resp.json()

        title = data.get("struct", {}).get("title")
        methods = [m.get("method") for m in data.get("exptl", []) if m.get("method")]
        url = RCSB_DOWNLOAD_CIF.format(pdb_id=pdb_id)

        return [
            DatasetRecord(
                accession=pdb_id,
                database="pdb",
                kind=IdentifierKind.PDB,
                title=title,
                platform=", ".join(methods) if methods else None,
                files=[
                    ResolvedFile(
                        filename=f"{pdb_id}.cif.gz",
                        mirrors=[
                            MirrorURL(
                                url=url,
                                mirror="rcsb-pdb",
                                file_format="cif.gz",
                            )
                        ],
                        file_format="cif.gz",
                    )
                ],
            )
        ]


class AlphaFoldProvider(DatabaseProvider):
    """Fetches predicted 3D structures from EMBL-EBI AlphaFold DB."""

    name = "alphafold"
    description = "AlphaFold Protein Structure Database (predicted mmCIF/PAE)"
    supported_kinds = (IdentifierKind.ALPHAFOLD,)
    example_ids = ("alphafold:P04637", "AF-P04637-F1")

    def resolve(
        self,
        accession: str,
        kind: IdentifierKind,
        client: httpx.Client,
        *,
        preferred_format: str = "auto",
        strict_full: bool = True,
    ) -> list[DatasetRecord]:
        resp = client.get(ALPHAFOLD_API.format(uniprot_id=accession), follow_redirects=True)
        if resp.status_code == 404:
            return []
        resp.raise_for_status()
        entries = resp.json()
        if not entries:
            return []

        entry = entries[0]
        cif_url = entry.get("cifUrl")
        if not cif_url:
            return []

        filename = cif_url.rsplit("/", 1)[-1] or f"AF-{accession}.cif"
        return [
            DatasetRecord(
                accession=entry.get("entryId", f"AF-{accession}"),
                database="alphafold",
                kind=IdentifierKind.ALPHAFOLD,
                title=entry.get("gene") or entry.get("uniprotDescription"),
                organism=entry.get("organismScientificName"),
                files=[
                    ResolvedFile(
                        filename=filename,
                        mirrors=[
                            MirrorURL(
                                url=cif_url,
                                mirror="alphafold-ebi",
                                file_format="cif",
                            )
                        ],
                        file_format="cif",
                    )
                ],
                metadata={
                    "global_metric_value": entry.get("globalMetricValue"),
                    "model_version": entry.get("latestVersion"),
                },
            )
        ]
