# TurboSRA (v2.0)

**Fast, integrity-verified CLI to resolve, audit, and download data from SRA, ENA, GEO, NCBI Datasets, UniProt, PDB, AlphaFold, PRIDE, and Zenodo.**

[![CI](https://github.com/hemant-goyal/TurboSRA/actions/workflows/ci.yml/badge.svg)](https://github.com/hemant-goyal/TurboSRA/actions/workflows/ci.yml)
[![License: MIT](https://img.shields.io/badge/License-MIT-blue.svg)](LICENSE)
[![Python 3.10+](https://img.shields.io/badge/python-3.10%2B-blue.svg)](pyproject.toml)

---

## Why TurboSRA v2.0?

Downloading public scientific data shouldn't require juggling five incompatible tools, praying checksums match, or discovering halfway through variant calling that your FASTQ quality scores were flattened.

TurboSRA v2.0 fixes the workflow end to end:

- **Direct HTTPS FASTQ-first routing** — pulls pre-extracted `.fastq.gz` directly from ENA over HTTPS (skipping `fasterq-dump` and re-compression when available), with optional `aria2c` acceleration and NCBI `srapath` fallback.
- **Empirical Phred Quality-Score Audit** — instead of blindly trusting any mirror, TurboSRA samples downloaded reads to detect NCBI **SRA Lite** flattening (constant `Q=30` pass / `Q=3` reject scores).
- **Automatic MD5 / SHA1 verification & HTTP Range resume** — skips verified cached files, resumes interrupted `.part` transfers, retries with exponential backoff on HTTP 429/5xx, and fails over to the next mirror on checksum mismatch.
- **One CLI across science databases** — resolves `SRR`/`ERR`/`DRR`, `PRJNA`/`SRP`, `GSE`/`GSM`, `GCF_`/`GCA_`, `PXD`, UniProt, RCSB PDB, AlphaFold DB, and Zenodo DOIs.
- **Pipeline & AI-agent ready** — exports `nf-core`-compatible `samplesheet.csv`, `manifest.json`, `CITATION.txt`, and structured `--json` output for every command.
- **Zero mandatory C binaries** — pure Python streaming works out of the box; `aria2c`, `fasterq-dump`, `srapath`, and `pigz` are detected and used automatically if installed.

```mermaid
flowchart LR
    A["Identifier / File / DOI"] --> B["Classifier"]
    B --> C["Provider Plugin (ENA / NCBI / UniProt / PDB / AlphaFold / PRIDE / Zenodo)"]
    C --> D["Downloader (HTTPS Range Resume or aria2c)"]
    D --> E["MD5 / SHA1 Verification"]
    E --> F["Phred Quality-Score Audit (FULL vs SRA-LITE)"]
    F --> G["Files + samplesheet.csv + manifest.json + CITATION.txt"]
```

---

## Quickstart

### Install

```bash
# From source (editable)
git clone https://github.com/hemant-goyal/TurboSRA.git
cd TurboSRA
python3 -m pip install -e .

# Optional high-speed extras
mamba install -c conda-forge -c bioconda sra-tools aria2 pigz   # Linux / macOS
# or: brew install aria2 pigz                                   # macOS
```

Verify your environment:

```bash
turbosra doctor
```

### Usage Examples

```bash
# 1. Inspect size, mirrors, and checksums before downloading (dry run)
turbosra fetch PRJNA257197 --dry-run

# 2. Download an entire BioProject or GEO series with MD5 + Phred audit + nf-core samplesheet
turbosra fetch GSE110004 -o data/ --concurrency 4

# 3. Mix multiple science databases in a single command
turbosra fetch SRR1274307 GCF_000005845.2 uniprot:P04637 pdb:1TUP alphafold:P04637 10.5281/zenodo.1234567 -o bundle/

# 4. Audit any existing local FASTQ files for SRA Lite degradation
turbosra audit reads/*.fastq.gz --fail-on-lite

# 5. Search ENA right from your terminal
turbosra search "SARS-CoV-2" --limit 10

# 6. Machine-readable output for scripts & AI research agents
turbosra resolve SRR1274307 --json
```

---

## Supported Science Databases

| Provider | Identifier examples | Data retrieved | Checksums |
| :--- | :--- | :--- | :---: |
| **ENA** | `SRR1274307`, `ERR164407`, `PRJNA257197`, `SRP260223` | Direct HTTPS `.fastq.gz` (or `.sra`) | MD5 |
| **NCBI** | `GSE110004`, `GCF_000005845.2`, `SRR...` fallback | GEO → BioProject expansion, Datasets v2 genome zips, `srapath` fallback | Provider / audit |
| **UniProt** | `P04637`, `uniprot:Q9Y6K9` | Protein FASTA + metadata | — |
| **RCSB PDB** | `pdb:1TUP`, `4HHB` | Macromolecular 3D structure (`.cif.gz`) | — |
| **AlphaFold DB** | `alphafold:P04637`, `AF-P04637-F1` | Predicted 3D structure (`.cif`) | — |
| **PRIDE** | `PXD000561` | Proteomics raw/processed files | SHA1 / MD5 |
| **Zenodo** | `zenodo:1234567`, `10.5281/zenodo.1234567` | Research datasets & supplements | MD5 |

Run `turbosra databases` at any time to list registered providers.

---

## Understanding SRA Lite & Phred Quality Integrity

NCBI's `sra-tools` (≥ 2.11.2) **defaults to SRA Normalized (`.sra`)** with full per-base quality scores unless SRA Lite is enabled in `vdb-config` or no Normalized file exists. When **SRA Lite (`.sralite`)** is used, every base in a read receives a constant quality score: **Q=30** (ASCII `?`) for `Read_Filter=pass` or **Q=3** (ASCII `$`) for `Read_Filter=reject`.

```text
@SRR1274307.1 1 length=25
ATGGCTCACTGCAGCCTTGACTTTC
+
?????????????????????????  <-- Flat Q=30 (SRA Lite simplified score)

@SRR1274307.1 1 length=25
ATGGCTCACTGCAGCCTTGACTTTC
+
AAA?ABBBDEEDDDDEGGGFGGIIH  <-- Full per-base Phred distribution
```

Because some NCBI-originated runs mirrored to ENA have also been observed with simplified quality scores, **TurboSRA v2.0 does not rely on mirror name alone** — it inspects the downloaded FASTQ quality distribution directly and flags `FULL`, `BINNED`, or `SRA_LITE` in both the terminal table and `manifest.json`.

---

## Key Commands & Flags

| Command | Purpose |
| :--- | :--- |
| `turbosra fetch <targets...>` | Resolve, download, verify checksums, audit Phred scores, and write manifests |
| `turbosra resolve <targets...>` | Inspect metadata, mirrors, sizes, and checksums without downloading |
| `turbosra audit <files...>` | Standalone SRA Lite / Phred quality-score auditor for local FASTQ(.gz) |
| `turbosra search <query>` | Search ENA/SRA runs by keyword |
| `turbosra databases` | List registered database plugins and example IDs |
| `turbosra doctor` | Check Python runtime and optional external tools |

Notable `fetch` flags: `-o/--out`, `--dry-run`, `--max-gb`, `--format auto|fastq|sra`, `--mirror auto|ena|ncbi`, `--engine auto|httpx|aria2c`, `-j/--concurrency`, `--tmp-dir`, `--lite` (allow `.sralite`), `-k/--keep-sra`, `--skip-md5`, `--skip-audit`, `--samplesheet/--no-samplesheet`, `--manifest/--no-manifest`, `--json`.

---

## Docker

```bash
docker build -t turbosra:2.0 .
docker run --rm -v "$PWD/data:/data" turbosra:2.0 fetch SRR1274307 -o /data
```

## Benchmarks

Run a reproducible local comparison against installed peers (`sra-tools`, `fastq-dl`, `kingfisher`):

```bash
python benchmarks/benchmark.py SRR1274307 --out benchmarks/results.json
```

> **Legacy v1.5 benchmark (single small accession, `SRR1274307`, 10-core Apple Silicon, 1 Gbps):** `prefetch` took 9.88s vs legacy `turbo_srav1.5.sh` at 4.63s. Use `benchmarks/benchmark.py` for multi-GB RNA-seq/WGS comparisons on your own network.

---

## Legacy Bash Script

The original [turbo_srav1.5.sh](turbo_srav1.5.sh) script is preserved and patched for safety (strict exit-code checks before deleting `.sra`, HTTPS ENA routing, `.sralite` refusal in `FULL` mode, missing `-i` validation, and fixed `pigz` threading).

## Contributing & Roadmap

See [CONTRIBUTING.md](CONTRIBUTING.md) to add a new science database provider in ~60 lines. Planned next steps:
- Bioconda recipe & PyPI release automation
- AWS Open Data S3 mirror discovery for full SRA Normalized archives
- Generic DOI resolution (Figshare, bioRxiv/medRxiv, Europe PMC supplements)
- Optional MCP server mode for AI research agents

## License

[MIT](LICENSE)
