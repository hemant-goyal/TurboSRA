"""Provider plugin interface for TurboSRA."""

from __future__ import annotations

from abc import ABC, abstractmethod

import httpx

from turbosra.models import DatasetRecord, IdentifierKind


class DatabaseProvider(ABC):
    """Base interface implemented by each science database plugin.

    To add a new database, subclass ``DatabaseProvider`` in
    ``src/turbosra/providers/<name>.py`` and register it in
    ``src/turbosra/providers/__init__.py``.
    """

    name: str
    description: str
    supported_kinds: tuple[IdentifierKind, ...]
    example_ids: tuple[str, ...]

    @abstractmethod
    def resolve(
        self,
        accession: str,
        kind: IdentifierKind,
        client: httpx.Client,
        *,
        preferred_format: str = "auto",
        strict_full: bool = True,
    ) -> list[DatasetRecord]:
        """Resolve an identifier into downloadable ``DatasetRecord`` entries."""
