"""Core data models for TurboSRA."""

from __future__ import annotations

from dataclasses import asdict, dataclass, field
from datetime import datetime, timezone
from enum import Enum
from typing import Any


class IdentifierKind(str, Enum):
    """Supported scientific database identifier categories."""

    READ_RUN = "read_run"  # SRR, ERR, DRR
    READ_EXPERIMENT = "read_experiment"  # SRX, ERX, DRX
    READ_SAMPLE = "read_sample"  # SRS, ERS, DRS
    READ_STUDY = "read_study"  # SRP, ERP, DRP
    BIOPROJECT = "bioproject"  # PRJNA, PRJEB, PRJDB
    BIOSAMPLE = "biosample"  # SAMN, SAME, SAMD
    GEO = "geo"  # GSE, GSM
    GENOME_ASSEMBLY = "genome_assembly"  # GCF_, GCA_
    PRIDE = "pride"  # PXD
    UNIPROT = "uniprot"  # uniprot:<acc> or canonical UniProt accession
    PDB = "pdb"  # pdb:1TUP or 4-char PDB ID with explicit prefix
    ALPHAFOLD = "alphafold"  # alphafold:<uniprot> or AF-<uniprot>
    ZENODO = "zenodo"  # zenodo:<id> or zenodo DOI/URL
    DOI = "doi"  # doi:10.xxxx/...
    UNKNOWN = "unknown"


class QualityVerdict(str, Enum):
    """Result of inspecting FASTQ base quality score distributions."""

    FULL = "FULL"
    SRA_LITE = "SRA_LITE"
    BINNED = "BINNED"
    EMPTY = "EMPTY"
    UNKNOWN = "UNKNOWN"


@dataclass(slots=True)
class MirrorURL:
    """A concrete mirror URL for a file."""

    url: str
    mirror: str  # e.g., "ena-https", "ncbi-sra", "aws-open-data", "zenodo"
    is_lite: bool = False
    file_format: str = "fastq.gz"  # fastq.gz, sra, sralite, fasta, cif, zip, etc.


@dataclass(slots=True)
class ResolvedFile:
    """A downloadable file with expected metadata and mirror options."""

    filename: str
    mirrors: list[MirrorURL]
    size_bytes: int | None = None
    checksum: str | None = None
    checksum_type: str = "md5"  # md5 or sha256
    file_format: str = "fastq.gz"
    read_mate: int | None = None  # 1, 2, or None (single/unpaired/non-FASTQ)


@dataclass(slots=True)
class DatasetRecord:
    """Normalized metadata for a single scientific record/run."""

    accession: str
    database: str  # ena, ncbi, geo, uniprot, pdb, alphafold, pride, zenodo
    kind: IdentifierKind
    files: list[ResolvedFile] = field(default_factory=list)
    title: str | None = None
    organism: str | None = None
    platform: str | None = None
    library_layout: str | None = None  # SINGLE, PAIRED
    study_accession: str | None = None
    sample_accession: str | None = None
    experiment_accession: str | None = None
    metadata: dict[str, Any] = field(default_factory=dict)

    @property
    def total_bytes(self) -> int:
        return sum(f.size_bytes or 0 for f in self.files)

    def to_dict(self) -> dict[str, Any]:
        data = asdict(self)
        data["kind"] = self.kind.value
        data["total_bytes"] = self.total_bytes
        return data


@dataclass(slots=True)
class AuditResult:
    """Quality-score audit summary for a FASTQ file."""

    path: str
    verdict: QualityVerdict
    reads_sampled: int = 0
    bases_sampled: int = 0
    unique_qscores: int = 0
    min_q: int | None = None
    max_q: int | None = None
    mean_q: float | None = None
    flat_q30_or_q3_fraction: float = 0.0
    note: str = ""

    def to_dict(self) -> dict[str, Any]:
        data = asdict(self)
        data["verdict"] = self.verdict.value
        return data


@dataclass(slots=True)
class DownloadResult:
    """Outcome of downloading and verifying a single file."""

    accession: str
    database: str
    filename: str
    local_path: str | None
    mirror_used: str | None = None
    url_used: str | None = None
    size_bytes: int = 0
    elapsed_seconds: float = 0.0
    skipped: bool = False
    ok: bool = False
    checksum_verified: bool | None = None
    checksum_expected: str | None = None
    checksum_actual: str | None = None
    audit: AuditResult | None = None
    error: str | None = None
    read_mate: int | None = None
    study_accession: str | None = None
    sample_accession: str | None = None
    library_layout: str | None = None

    @property
    def throughput_mb_s(self) -> float:
        if self.elapsed_seconds <= 0 or self.size_bytes <= 0:
            return 0.0
        return (self.size_bytes / (1024 * 1024)) / self.elapsed_seconds

    def to_dict(self) -> dict[str, Any]:
        data = asdict(self)
        data["throughput_mb_s"] = round(self.throughput_mb_s, 2)
        if self.audit is not None:
            data["audit"] = self.audit.to_dict()
        return data


@dataclass(slots=True)
class RunManifest:
    """Full provenance manifest written for reproducible workflows."""

    tool: str = "turbosra"
    version: str = "2.0.0"
    created_at: str = field(
        default_factory=lambda: datetime.now(timezone.utc).isoformat()
    )
    command: str = ""
    strict_full: bool = True
    records: list[DatasetRecord] = field(default_factory=list)
    downloads: list[DownloadResult] = field(default_factory=list)

    def to_dict(self) -> dict[str, Any]:
        return {
            "tool": self.tool,
            "version": self.version,
            "created_at": self.created_at,
            "command": self.command,
            "strict_full": self.strict_full,
            "summary": {
                "records_resolved": len(self.records),
                "files_total": len(self.downloads),
                "files_ok": sum(1 for d in self.downloads if d.ok),
                "files_failed": sum(1 for d in self.downloads if not d.ok),
                "sra_lite_detected": sum(
                    1
                    for d in self.downloads
                    if d.audit and d.audit.verdict == QualityVerdict.SRA_LITE
                ),
                "bytes_downloaded": sum(
                    d.size_bytes for d in self.downloads if d.ok and not d.skipped
                ),
            },
            "records": [r.to_dict() for r in self.records],
            "downloads": [d.to_dict() for d in self.downloads],
        }
