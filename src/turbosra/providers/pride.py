"""PRIDE Archive (proteomics) provider via EMBL-EBI PRIDE v2 REST API."""

from __future__ import annotations

import httpx

from turbosra.models import DatasetRecord, IdentifierKind, MirrorURL, ResolvedFile
from turbosra.providers.base import DatabaseProvider

PRIDE_PROJECT_URL = "https://www.ebi.ac.uk/pride/ws/archive/v2/projects/{accession}"
PRIDE_FILES_URL = "https://www.ebi.ac.uk/pride/ws/archive/v2/projects/{accession}/files"


def _ftp_to_https(url: str) -> str:
    cleaned = url.strip()
    if cleaned.startswith("ftp://ftp.pride.ebi.ac.uk/"):
        return "https://ftp.pride.ebi.ac.uk/" + cleaned[len("ftp://ftp.pride.ebi.ac.uk/") :]
    return cleaned


class PRIDEProvider(DatabaseProvider):
    """Fetches mass-spectrometry proteomics files and checksums from PRIDE."""

    name = "pride"
    description = "EMBL-EBI PRIDE Archive proteomics datasets (PXD accessions)"
    supported_kinds = (IdentifierKind.PRIDE,)
    example_ids = ("PXD000561",)

    def resolve(
        self,
        accession: str,
        kind: IdentifierKind,
        client: httpx.Client,
        *,
        preferred_format: str = "auto",
        strict_full: bool = True,
    ) -> list[DatasetRecord]:
        proj_resp = client.get(
            PRIDE_PROJECT_URL.format(accession=accession), follow_redirects=True
        )
        if proj_resp.status_code == 404:
            return []
        proj_resp.raise_for_status()
        project = proj_resp.json()

        files_resp = client.get(
            PRIDE_FILES_URL.format(accession=accession),
            params={"pageSize": 100, "page": 0},
            follow_redirects=True,
        )
        files_resp.raise_for_status()
        raw_files = files_resp.json()
        if isinstance(raw_files, dict):
            raw_files = raw_files.get("_embedded", {}).get("files", [])

        resolved_files: list[ResolvedFile] = []
        for entry in raw_files:
            filename = entry.get("fileName")
            if not filename:
                continue
            mirrors: list[MirrorURL] = []
            for loc in entry.get("publicFileLocations", []) or []:
                val = str(loc.get("value") or "").strip()
                if not val:
                    continue
                if val.startswith(("http://", "https://", "ftp://")):
                    url = _ftp_to_https(val)
                    mirrors.append(
                        MirrorURL(
                            url=url,
                            mirror="pride-https",
                            file_format=filename.rsplit(".", 1)[-1].lower(),
                        )
                    )
            if not mirrors:
                continue
            checksum = entry.get("checksum")
            size_bytes = entry.get("fileSizeBytes")
            resolved_files.append(
                ResolvedFile(
                    filename=filename,
                    mirrors=mirrors,
                    size_bytes=int(size_bytes) if isinstance(size_bytes, int) else None,
                    checksum=checksum if checksum else None,
                    checksum_type="sha1" if checksum and len(checksum) == 40 else "md5",
                    file_format=filename.rsplit(".", 1)[-1].lower(),
                )
            )

        if not resolved_files:
            return []

        return [
            DatasetRecord(
                accession=accession,
                database="pride",
                kind=IdentifierKind.PRIDE,
                title=project.get("title"),
                files=resolved_files,
                metadata={
                    "submission_date": project.get("submissionDate"),
                    "total_files": len(resolved_files),
                },
            )
        ]
