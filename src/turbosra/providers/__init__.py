"""Provider registry and unified multi-database resolution dispatcher."""

from __future__ import annotations

import httpx

from turbosra.identifier import normalize_identifier
from turbosra.models import DatasetRecord, IdentifierKind
from turbosra.providers.base import DatabaseProvider
from turbosra.providers.ena import ENAProvider
from turbosra.providers.ncbi import NCBIProvider
from turbosra.providers.pdb import AlphaFoldProvider, PDBProvider
from turbosra.providers.pride import PRIDEProvider
from turbosra.providers.uniprot import UniProtProvider
from turbosra.providers.zenodo import ZenodoProvider

PROVIDERS: tuple[DatabaseProvider, ...] = (
    ENAProvider(),
    NCBIProvider(),
    UniProtProvider(),
    PDBProvider(),
    AlphaFoldProvider(),
    PRIDEProvider(),
    ZenodoProvider(),
)


def _providers_for_kind(kind: IdentifierKind, mirror: str = "auto") -> list[DatabaseProvider]:
    """Return ordered provider chain for a given identifier kind."""
    matched = [p for p in PROVIDERS if kind in p.supported_kinds]
    if mirror != "auto":
        pref = mirror.lower()
        matching = [p for p in matched if pref in p.name.lower()]
        others = [p for p in matched if pref not in p.name.lower()]
        return matching + others
    return matched


def resolve_target(
    raw_target: str,
    client: httpx.Client,
    *,
    preferred_format: str = "auto",
    strict_full: bool = True,
    mirror: str = "auto",
) -> list[DatasetRecord]:
    """Classify any supported scientific identifier and resolve its files."""
    accession, kind = normalize_identifier(raw_target)
    if kind == IdentifierKind.UNKNOWN:
        raise ValueError(
            f"Unrecognized identifier: '{raw_target}'. "
            "Try SRR/ERR/DRR, PRJNA/SRP, GSE, GCF_/GCA_, PXD, "
            "uniprot:P04637, pdb:1TUP, alphafold:P04637, or zenodo:<id>."
        )
    if kind == IdentifierKind.DOI:
        raise ValueError(
            f"Generic DOI resolution is not yet supported for '{raw_target}'. "
            "Zenodo DOIs (10.5281/zenodo.<id>) are supported directly."
        )

    providers = _providers_for_kind(kind, mirror=mirror)
    for provider in providers:
        records = provider.resolve(
            accession,
            kind,
            client,
            preferred_format=preferred_format,
            strict_full=strict_full,
        )
        if records:
            return records

    return []


__all__ = [
    "PROVIDERS",
    "DatabaseProvider",
    "ENAProvider",
    "NCBIProvider",
    "UniProtProvider",
    "PDBProvider",
    "AlphaFoldProvider",
    "PRIDEProvider",
    "ZenodoProvider",
    "resolve_target",
]
