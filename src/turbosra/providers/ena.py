"""ENA (European Nucleotide Archive) provider for SRA/ENA/DDBJ sequencing reads."""

from __future__ import annotations

import csv
import io
import re

import httpx

from turbosra.models import DatasetRecord, IdentifierKind, MirrorURL, ResolvedFile
from turbosra.providers.base import DatabaseProvider

ENA_FILEREPORT_URL = "https://www.ebi.ac.uk/ena/portal/api/filereport"
ENA_SEARCH_URL = "https://www.ebi.ac.uk/ena/portal/api/search"

ENA_FIELDS = ",".join(
    [
        "run_accession",
        "study_accession",
        "sample_accession",
        "experiment_accession",
        "scientific_name",
        "instrument_platform",
        "library_layout",
        "experiment_title",
        "fastq_ftp",
        "fastq_md5",
        "fastq_bytes",
        "sra_ftp",
        "sra_md5",
        "sra_bytes",
    ]
)

_MATE_RE = re.compile(r"_([12])\.(?:fastq|fq)(?:\.gz)?$", re.I)


def _to_https(raw_url: str) -> str:
    url = raw_url.strip()
    if not url:
        return ""
    if url.startswith("https://"):
        return url
    if url.startswith("http://"):
        return "https://" + url[len("http://") :]
    if url.startswith("ftp://"):
        return "https://" + url[len("ftp://") :]
    return f"https://{url}"


def _split_list(value: str | None) -> list[str]:
    if not value:
        return []
    return [item.strip() for item in value.split(";") if item.strip()]


def _parse_int(value: str | None) -> int | None:
    if not value:
        return None
    try:
        return int(value.strip())
    except ValueError:
        return None


def _detect_mate(filename: str) -> int | None:
    match = _MATE_RE.search(filename)
    if match:
        return int(match.group(1))
    return None


def parse_ena_tsv(tsv_text: str, preferred_format: str = "auto") -> list[DatasetRecord]:
    """Parse ENA Portal API TSV filereport output into ``DatasetRecord`` objects."""
    if not tsv_text.strip():
        return []

    reader = csv.DictReader(io.StringIO(tsv_text), delimiter="\t")
    records: list[DatasetRecord] = []

    for row in reader:
        run_acc = (row.get("run_accession") or "").strip()
        if not run_acc:
            continue

        fastq_urls = [_to_https(u) for u in _split_list(row.get("fastq_ftp"))]
        fastq_md5s = _split_list(row.get("fastq_md5"))
        fastq_sizes = [_parse_int(s) for s in _split_list(row.get("fastq_bytes"))]

        sra_urls = [_to_https(u) for u in _split_list(row.get("sra_ftp"))]
        sra_md5s = _split_list(row.get("sra_md5"))
        sra_sizes = [_parse_int(s) for s in _split_list(row.get("sra_bytes"))]

        files: list[ResolvedFile] = []

        if preferred_format == "sra":
            for idx, url in enumerate(sra_urls):
                fname = url.rsplit("/", 1)[-1] or f"{run_acc}.sra"
                is_lite = fname.lower().endswith(".sralite")
                files.append(
                    ResolvedFile(
                        filename=fname,
                        mirrors=[
                            MirrorURL(
                                url=url,
                                mirror="ena-sra-https",
                                is_lite=is_lite,
                                file_format="sralite" if is_lite else "sra",
                            )
                        ],
                        size_bytes=sra_sizes[idx] if idx < len(sra_sizes) else None,
                        checksum=sra_md5s[idx] if idx < len(sra_md5s) else None,
                        checksum_type="md5",
                        file_format="sralite" if is_lite else "sra",
                    )
                )
        elif fastq_urls:
            # Fast path: ENA serves pre-extracted .fastq.gz directly (no fasterq-dump needed)
            for idx, url in enumerate(fastq_urls):
                fname = url.rsplit("/", 1)[-1] or f"{run_acc}.fastq.gz"
                mirrors = [
                    MirrorURL(
                        url=url,
                        mirror="ena-fastq-https",
                        is_lite=False,
                        file_format="fastq.gz",
                    )
                ]
                files.append(
                    ResolvedFile(
                        filename=fname,
                        mirrors=mirrors,
                        size_bytes=fastq_sizes[idx] if idx < len(fastq_sizes) else None,
                        checksum=fastq_md5s[idx] if idx < len(fastq_md5s) else None,
                        checksum_type="md5",
                        file_format="fastq.gz",
                        read_mate=_detect_mate(fname),
                    )
                )
        elif sra_urls:
            for idx, url in enumerate(sra_urls):
                fname = url.rsplit("/", 1)[-1] or f"{run_acc}.sra"
                is_lite = fname.lower().endswith(".sralite")
                files.append(
                    ResolvedFile(
                        filename=fname,
                        mirrors=[
                            MirrorURL(
                                url=url,
                                mirror="ena-sra-https",
                                is_lite=is_lite,
                                file_format="sralite" if is_lite else "sra",
                            )
                        ],
                        size_bytes=sra_sizes[idx] if idx < len(sra_sizes) else None,
                        checksum=sra_md5s[idx] if idx < len(sra_md5s) else None,
                        checksum_type="md5",
                        file_format="sralite" if is_lite else "sra",
                    )
                )

        if not files:
            continue

        records.append(
            DatasetRecord(
                accession=run_acc,
                database="ena",
                kind=IdentifierKind.READ_RUN,
                files=files,
                title=(row.get("experiment_title") or "").strip() or None,
                organism=(row.get("scientific_name") or "").strip() or None,
                platform=(row.get("instrument_platform") or "").strip() or None,
                library_layout=(row.get("library_layout") or "").strip() or None,
                study_accession=(row.get("study_accession") or "").strip() or None,
                sample_accession=(row.get("sample_accession") or "").strip() or None,
                experiment_accession=(row.get("experiment_accession") or "").strip() or None,
                metadata={
                    "has_direct_fastq": bool(fastq_urls),
                    "has_sra_archive": bool(sra_urls),
                },
            )
        )

    return records


def search_ena(query: str, client: httpx.Client, limit: int = 10) -> list[dict[str, str]]:
    """Search ENA read runs using a free-text/organism query string."""
    safe_query = query.replace('"', "").strip()
    params = {
        "result": "read_run",
        "query": (
            f'description="{safe_query}" OR study_title="{safe_query}" '
            f'OR scientific_name="{safe_query}"'
        ),
        "fields": (
            "run_accession,study_accession,scientific_name,"
            "instrument_platform,library_layout,fastq_bytes,experiment_title"
        ),
        "format": "tsv",
        "limit": str(max(1, min(limit, 100))),
    }
    resp = client.get(ENA_SEARCH_URL, params=params, follow_redirects=True)
    resp.raise_for_status()
    reader = csv.DictReader(io.StringIO(resp.text), delimiter="\t")
    return [dict(row) for row in reader if row.get("run_accession")]


class ENAProvider(DatabaseProvider):
    """Resolves INSDC sequencing accessions via the ENA Portal API over HTTPS."""

    name = "ena"
    description = "European Nucleotide Archive (direct HTTPS FASTQ.gz + SRA + MD5)"
    supported_kinds = (
        IdentifierKind.READ_RUN,
        IdentifierKind.READ_EXPERIMENT,
        IdentifierKind.READ_SAMPLE,
        IdentifierKind.READ_STUDY,
        IdentifierKind.BIOPROJECT,
        IdentifierKind.BIOSAMPLE,
    )
    example_ids = ("SRR1274307", "ERR164407", "PRJNA257197", "SRP260223")

    def resolve(
        self,
        accession: str,
        kind: IdentifierKind,
        client: httpx.Client,
        *,
        preferred_format: str = "auto",
        strict_full: bool = True,
    ) -> list[DatasetRecord]:
        params = {
            "accession": accession,
            "result": "read_run",
            "fields": ENA_FIELDS,
            "format": "tsv",
        }
        resp = client.get(ENA_FILEREPORT_URL, params=params, follow_redirects=True)
        if resp.status_code == 400:
            detail = resp.text.strip()
            if "Invalid fieldName" in detail:
                raise RuntimeError(f"ENA Portal API rejected requested fields: {detail}")
            return []
        resp.raise_for_status()
        return parse_ena_tsv(resp.text, preferred_format=preferred_format)
