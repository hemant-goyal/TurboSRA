"""Zenodo research dataset provider with native MD5 checksum verification."""

from __future__ import annotations

import httpx

from turbosra.models import DatasetRecord, IdentifierKind, MirrorURL, ResolvedFile
from turbosra.providers.base import DatabaseProvider

ZENODO_API_URL = "https://zenodo.org/api/records/{record_id}"


class ZenodoProvider(DatabaseProvider):
    """Fetches files and MD5 checksums from Zenodo records and DOIs."""

    name = "zenodo"
    description = "Zenodo scientific datasets, code archives, and paper supplements"
    supported_kinds = (IdentifierKind.ZENODO,)
    example_ids = ("zenodo:1234567", "10.5281/zenodo.1234567")

    def resolve(
        self,
        accession: str,
        kind: IdentifierKind,
        client: httpx.Client,
        *,
        preferred_format: str = "auto",
        strict_full: bool = True,
    ) -> list[DatasetRecord]:
        resp = client.get(ZENODO_API_URL.format(record_id=accession), follow_redirects=True)
        if resp.status_code == 404:
            return []
        resp.raise_for_status()
        data = resp.json()

        metadata = data.get("metadata", {})
        resolved_files: list[ResolvedFile] = []
        for entry in data.get("files", []) or []:
            filename = entry.get("key")
            dl_url = entry.get("links", {}).get("self")
            if not (filename and dl_url):
                continue

            raw_checksum = str(entry.get("checksum") or "")
            checksum_type = "md5"
            checksum: str | None = None
            if ":" in raw_checksum:
                checksum_type, checksum = raw_checksum.split(":", 1)
            elif raw_checksum:
                checksum = raw_checksum

            size_val = entry.get("size")
            resolved_files.append(
                ResolvedFile(
                    filename=filename,
                    mirrors=[
                        MirrorURL(
                            url=dl_url,
                            mirror="zenodo-https",
                            file_format=filename.rsplit(".", 1)[-1].lower(),
                        )
                    ],
                    size_bytes=int(size_val) if isinstance(size_val, int) else None,
                    checksum=checksum,
                    checksum_type=checksum_type.lower(),
                    file_format=filename.rsplit(".", 1)[-1].lower(),
                )
            )

        if not resolved_files:
            return []

        return [
            DatasetRecord(
                accession=f"zenodo:{accession}",
                database="zenodo",
                kind=IdentifierKind.ZENODO,
                title=metadata.get("title"),
                files=resolved_files,
                metadata={"doi": data.get("doi"), "license": metadata.get("license")},
            )
        ]
