"""UniProtKB protein sequence & metadata provider."""

from __future__ import annotations

import httpx

from turbosra.models import DatasetRecord, IdentifierKind, MirrorURL, ResolvedFile
from turbosra.providers.base import DatabaseProvider

UNIPROT_API = "https://rest.uniprot.org/uniprotkb/{accession}"


class UniProtProvider(DatabaseProvider):
    """Fetches reviewed/unreviewed UniProtKB protein sequences (FASTA + JSON)."""

    name = "uniprot"
    description = "UniProtKB protein sequences (FASTA) and functional metadata"
    supported_kinds = (IdentifierKind.UNIPROT,)
    example_ids = ("P04637", "uniprot:Q9Y6K9")

    def resolve(
        self,
        accession: str,
        kind: IdentifierKind,
        client: httpx.Client,
        *,
        preferred_format: str = "auto",
        strict_full: bool = True,
    ) -> list[DatasetRecord]:
        meta_url = f"{UNIPROT_API.format(accession=accession)}.json"
        resp = client.get(meta_url, follow_redirects=True)
        if resp.status_code == 404:
            return []
        resp.raise_for_status()
        data = resp.json()

        protein_name = (
            data.get("proteinDescription", {})
            .get("recommendedName", {})
            .get("fullName", {})
            .get("value")
        )
        organism = data.get("organism", {}).get("scientificName")
        fasta_url = f"{UNIPROT_API.format(accession=accession)}.fasta"

        return [
            DatasetRecord(
                accession=accession,
                database="uniprot",
                kind=IdentifierKind.UNIPROT,
                title=protein_name,
                organism=organism,
                files=[
                    ResolvedFile(
                        filename=f"{accession}.fasta",
                        mirrors=[
                            MirrorURL(
                                url=fasta_url,
                                mirror="uniprot-rest",
                                file_format="fasta",
                            )
                        ],
                        file_format="fasta",
                    )
                ],
                metadata={
                    "entry_type": data.get("entryType"),
                    "sequence_length": data.get("sequence", {}).get("length"),
                },
            )
        ]
