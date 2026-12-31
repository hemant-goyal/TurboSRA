"""Universal scientific identifier parsing and input expansion."""

from __future__ import annotations

import re
from pathlib import Path

from turbosra.models import IdentifierKind

_PATTERNS: list[tuple[re.Pattern[str], IdentifierKind]] = [
    (re.compile(r"^[SED]RR\d+$", re.I), IdentifierKind.READ_RUN),
    (re.compile(r"^[SED]RX\d+$", re.I), IdentifierKind.READ_EXPERIMENT),
    (re.compile(r"^[SED]RS\d+$", re.I), IdentifierKind.READ_SAMPLE),
    (re.compile(r"^[SED]RP\d+$", re.I), IdentifierKind.READ_STUDY),
    (re.compile(r"^PRJ[NED][A-Z]\d+$", re.I), IdentifierKind.BIOPROJECT),
    (re.compile(r"^SAM[NED][A-Z]?\d+$", re.I), IdentifierKind.BIOSAMPLE),
    (re.compile(r"^GS[EM]\d+$", re.I), IdentifierKind.GEO),
    (re.compile(r"^GC[FA]_\d+\.\d+$", re.I), IdentifierKind.GENOME_ASSEMBLY),
    (re.compile(r"^PXD\d{6,}$", re.I), IdentifierKind.PRIDE),
    (re.compile(r"^AF-[A-Z0-9]{6,10}(?:-F\d+)?$", re.I), IdentifierKind.ALPHAFOLD),
    (re.compile(r"^10\.5281/zenodo\.\d+$", re.I), IdentifierKind.ZENODO),
    (re.compile(r"^10\.\d{4,9}/\S+$", re.I), IdentifierKind.DOI),
    # Canonical UniProtKB accession (e.g. P04637, Q9Y6K9, A0A024RBG1)
    (
        re.compile(
            r"^(?:[OPQ][0-9][A-Z0-9]{3}[0-9]|[A-NR-Z][0-9](?:[A-Z][A-Z0-9]{2}[0-9]){1,2})(?:-\d+)?$",
            re.I,
        ),
        IdentifierKind.UNIPROT,
    ),
]

_ZENODO_URL_RE = re.compile(r"zenodo\.org/(?:records|record)/(\d+)", re.I)
_PDB_EXPLICIT_RE = re.compile(r"^(?:pdb:)?([1-9][A-Za-z0-9]{3})$")


def normalize_identifier(raw: str) -> tuple[str, IdentifierKind]:
    """Normalize a raw scientific identifier and classify its database kind.

    Explicit prefixes are supported for ambiguous short IDs:
    - ``uniprot:P04637``
    - ``pdb:1TUP``
    - ``alphafold:P04637``
    - ``zenodo:123456``
    - ``doi:10.5281/zenodo.123456``
    """
    value = raw.strip()
    if not value:
        return "", IdentifierKind.UNKNOWN

    # Handle Zenodo URLs directly
    zenodo_match = _ZENODO_URL_RE.search(value)
    if zenodo_match:
        return zenodo_match.group(1), IdentifierKind.ZENODO

    lower = value.lower()
    if lower.startswith("uniprot:"):
        acc = value.split(":", 1)[1].strip().upper()
        return acc, IdentifierKind.UNIPROT
    if lower.startswith("pdb:"):
        acc = value.split(":", 1)[1].strip().upper()
        return acc, IdentifierKind.PDB
    if lower.startswith(("alphafold:", "af:")):
        acc = value.split(":", 1)[1].strip().upper()
        if acc.startswith("AF-"):
            acc = acc.split("-")[1]
        return acc, IdentifierKind.ALPHAFOLD
    if lower.startswith("zenodo:"):
        acc = value.split(":", 1)[1].strip()
        return acc, IdentifierKind.ZENODO
    if lower.startswith("https://doi.org/") or lower.startswith("http://doi.org/"):
        doi = value.split("doi.org/", 1)[1].strip()
        return normalize_identifier(doi)
    if lower.startswith("doi:"):
        doi = value.split(":", 1)[1].strip()
        return normalize_identifier(doi)

    for pattern, kind in _PATTERNS:
        if pattern.match(value):
            if kind == IdentifierKind.ZENODO:
                return value.rsplit(".", 1)[-1], IdentifierKind.ZENODO
            if kind == IdentifierKind.ALPHAFOLD:
                # Strip AF- prefix and optional -F1 fragment suffix to get UniProt ID
                parts = value.upper().split("-")
                return parts[1], IdentifierKind.ALPHAFOLD
            if kind == IdentifierKind.DOI:
                return value, IdentifierKind.DOI
            return value.upper(), kind

    # Bare 4-char PDB IDs (e.g., 1TUP, 4HHB) — only when strictly matching PDB pattern
    if _PDB_EXPLICIT_RE.match(value) and not value.isalpha():
        return value.upper(), IdentifierKind.PDB

    return value, IdentifierKind.UNKNOWN


def expand_targets(targets: list[str]) -> list[str]:
    """Expand CLI targets, reading accession lists from files when a path exists.

    Lines starting with ``#`` and blank lines are ignored. Inline comma- or
    whitespace-separated tokens in files use the first column (convenient for
    TSV/CSV accession exports from SRA Run Selector).
    """
    expanded: list[str] = []
    seen: set[str] = set()

    for target in targets:
        candidate = target.strip()
        if not candidate:
            continue
        path = Path(candidate)
        if path.is_file():
            with path.open("r", encoding="utf-8") as fh:
                for raw_line in fh:
                    line = raw_line.strip()
                    if not line or line.startswith("#"):
                        continue
                    token = re.split(r"[\s,]+", line, maxsplit=1)[0].strip()
                    if token and token not in seen:
                        expanded.append(token)
                        seen.add(token)
        else:
            if candidate not in seen:
                expanded.append(candidate)
                seen.add(candidate)

    return expanded
