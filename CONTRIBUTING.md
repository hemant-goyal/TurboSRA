# Contributing to TurboSRA

Thanks for helping make public science data fast, reliable, and verifiable!

## Development Setup

```bash
git clone https://github.com/hemant-goyal/TurboSRA.git
cd TurboSRA
python3 -m pip install -e ".[dev]"
pytest
ruff check src tests
```

## Adding a New Science Database Provider

TurboSRA's provider system is intentionally small — most databases take ~60 lines:

1. Add a new `IdentifierKind` member in `src/turbosra/models.py` (if needed).
2. Add recognition rules in `src/turbosra/identifier.py`.
3. Create `src/turbosra/providers/<database>.py` subclassing `DatabaseProvider`:

   ```python
   from turbosra.models import DatasetRecord, IdentifierKind, MirrorURL, ResolvedFile
   from turbosra.providers.base import DatabaseProvider

   class MyDBProvider(DatabaseProvider):
       name = "mydb"
       description = "My scientific database"
       supported_kinds = (IdentifierKind.UNKNOWN,)  # replace with your kind
       example_ids = ("MYDB0001",)

       def resolve(self, accession, kind, client, *, preferred_format="auto", strict_full=True):
           # Query REST API, return list[DatasetRecord] with HTTPS URLs and checksums
           ...
   ```

4. Register `MyDBProvider()` in `PROVIDERS` inside `src/turbosra/providers/__init__.py`.
5. Add mocked unit tests in `tests/test_providers.py` (no live network required in CI).

## Pull Request Checklist

- All tests pass (`pytest`)
- Linting passes (`ruff check src tests`)
- Provider tests use `httpx.MockTransport` (deterministic offline tests)
- New flags or providers are documented in `README.md`
