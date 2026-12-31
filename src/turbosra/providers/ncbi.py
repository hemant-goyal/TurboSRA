"""NCBI provider: GEO expansion, srapath fallback, and NCBI Datasets v2 genomes."""

from __future__ import annotations

import re
import shutil
import subprocess

import httpx

from turbosra.models import DatasetRecord, IdentifierKind, MirrorURL, ResolvedFile
from turbosra.providers.base import DatabaseProvider
from turbosra.providers.ena import ENAProvider

EUTILS_ESEARCH = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi"
EUTILS_ESUMMARY = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esummary.fcgi"
NCBI_DATASETS_GENOME_URL = (
    "https://api.ncbi.nlm.nih.gov/datasets/v2/genome/accession/{accession}/download"
)

_PRJNA_RE = re.compile(r"\b(PRJ[NED][A-Z]\d+)\b", re.I)
_SRX_RE = re.compile(r"\b([SED]R[XPS]\d+)\b", re.I)


def resolve_srapath_url(accession: str) -> MirrorURL | None:
    """Resolve an SRA run URL via local ``srapath`` if installed.

    Explicitly tags ``.sralite`` URLs so ``--strict-full`` never silently
    accepts simplified quality scores.
    """
    srapath = shutil.which("srapath")
    if not srapath:
        return None
    proc = subprocess.run(
        [srapath, accession],
        capture_output=True,
        text=True,
        check=False,
    )
    if proc.returncode != 0:
        return None
    for line in proc.stdout.splitlines():
        url = line.strip()
        if not url.startswith(("https://", "http://")):
            continue
        if "sra-download-internal" in url:
            continue
        is_lite = ".sralite" in url.lower()
        return MirrorURL(
            url=url,
            mirror="ncbi-sra-lite" if is_lite else "ncbi-sra",
            is_lite=is_lite,
            file_format="sralite" if is_lite else "sra",
        )
    return None


def _resolve_geo_to_insdc(accession: str, client: httpx.Client) -> list[str]:
    """Expand a GEO Series/Sample (GSE/GSM) into BioProject or SRA accessions."""
    search_resp = client.get(
        EUTILS_ESEARCH,
        params={"db": "gds", "term": f"{accession}[ACCN]", "retmode": "json"},
        follow_redirects=True,
    )
    search_resp.raise_for_status()
    ids = search_resp.json().get("esearchresult", {}).get("idlist", [])
    if not ids:
        return []

    sum_resp = client.get(
        EUTILS_ESUMMARY,
        params={"db": "gds", "id": ",".join(ids[:20]), "retmode": "json"},
        follow_redirects=True,
    )
    sum_resp.raise_for_status()
    result = sum_resp.json().get("result", {})

    linked: list[str] = []
    seen: set[str] = set()
    for uid in ids[:20]:
        entry = result.get(uid, {})
        bioproject = str(entry.get("bioproject") or "").strip()
        if bioproject and bioproject not in seen:
            linked.append(bioproject)
            seen.add(bioproject)
        for ext in entry.get("extrelations", []) or []:
            target = str(ext.get("targetobject") or "").strip()
            if (_PRJNA_RE.match(target) or _SRX_RE.match(target)) and target not in seen:
                linked.append(target)
                seen.add(target)

    return linked


class NCBIProvider(DatabaseProvider):
    """Handles GEO series/samples, NCBI Datasets genomes, and srapath SRA fallback."""

    name = "ncbi"
    description = "NCBI GEO expansion, Datasets v2 genomes (GCF/GCA), and srapath fallback"
    supported_kinds = (
        IdentifierKind.GEO,
        IdentifierKind.GENOME_ASSEMBLY,
        IdentifierKind.READ_RUN,
    )
    example_ids = ("GSE110004", "GCF_000005845.2", "SRR1274307")

    def resolve(
        self,
        accession: str,
        kind: IdentifierKind,
        client: httpx.Client,
        *,
        preferred_format: str = "auto",
        strict_full: bool = True,
    ) -> list[DatasetRecord]:
        if kind == IdentifierKind.GENOME_ASSEMBLY:
            url = NCBI_DATASETS_GENOME_URL.format(accession=accession)
            # Include genome FASTA, GFF3 annotation, and JSONL report in one zip
            full_url = f"{url}?include_annotation_type=GENOME_FASTA,GENOME_GFF,SEQUENCE_REPORT"
            filename = f"{accession}_ncbi_dataset.zip"
            return [
                DatasetRecord(
                    accession=accession,
                    database="ncbi-datasets",
                    kind=IdentifierKind.GENOME_ASSEMBLY,
                    title=f"NCBI Datasets genome package for {accession}",
                    files=[
                        ResolvedFile(
                            filename=filename,
                            mirrors=[
                                MirrorURL(
                                    url=full_url,
                                    mirror="ncbi-datasets-v2",
                                    is_lite=False,
                                    file_format="zip",
                                )
                            ],
                            file_format="zip",
                        )
                    ],
                )
            ]

        if kind == IdentifierKind.GEO:
            linked_ids = _resolve_geo_to_insdc(accession, client)
            ena = ENAProvider()
            records: list[DatasetRecord] = []
            for lid in linked_ids:
                lid_kind = (
                    IdentifierKind.BIOPROJECT
                    if lid.upper().startswith("PRJ")
                    else IdentifierKind.READ_STUDY
                )
                found = ena.resolve(
                    lid,
                    lid_kind,
                    client,
                    preferred_format=preferred_format,
                    strict_full=strict_full,
                )
                for rec in found:
                    rec.metadata["geo_accession"] = accession
                records.extend(found)
            return records

        if kind == IdentifierKind.READ_RUN:
            mirror = resolve_srapath_url(accession)
            if mirror is None:
                return []
            ext = ".sralite" if mirror.is_lite else ".sra"
            return [
                DatasetRecord(
                    accession=accession,
                    database="ncbi",
                    kind=IdentifierKind.READ_RUN,
                    files=[
                        ResolvedFile(
                            filename=f"{accession}{ext}",
                            mirrors=[mirror],
                            file_format=mirror.file_format,
                        )
                    ],
                    metadata={"source": "srapath"},
                )
            ]

        return []
