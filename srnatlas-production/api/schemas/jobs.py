"""
Pydantic schemas for API requests and responses.
"""

from datetime import datetime
from typing import Any, Dict, List, Optional
from uuid import UUID

from pydantic import BaseModel, Field


# ── Job Schemas ────────────────────────────────────────────────────


class JobCreate(BaseModel):
    """Request schema for creating a new job."""
    name: str = Field(..., min_length=1, max_length=255, description="Job name")
    pipeline_config: Dict[str, Any] = Field(..., description="Pipeline configuration")
    sample_ids: List[UUID] = Field(default_factory=list, description="Sample IDs to include")


class JobResponse(BaseModel):
    """Response schema for job details."""
    id: UUID
    name: str
    status: str
    pipeline_config: Dict[str, Any]
    created_at: datetime
    started_at: Optional[datetime] = None
    completed_at: Optional[datetime] = None
    error_message: Optional[str] = None
    progress: Dict[str, Any] = Field(default_factory=dict, description="Job progress metrics")

    class Config:
        from_attributes = True


class JobListResponse(BaseModel):
    """Response schema for listing jobs."""
    jobs: List[JobResponse]
    total: int = Field(..., description="Total number of jobs")


# ── Sample Schemas ─────────────────────────────────────────────────


class SampleCreate(BaseModel):
    """Request schema for creating a new sample."""
    name: str = Field(..., min_length=1, max_length=255, description="Sample name")
    fastq_path: str = Field(..., description="Path to FASTQ file")
    metadata: Optional[Dict[str, Any]] = Field(default=None, description="Sample metadata")


class SampleResponse(BaseModel):
    """Response schema for sample details."""
    id: UUID
    name: str
    fastq_path: str
    metadata: Optional[Dict[str, Any]] = None
    created_at: datetime

    class Config:
        from_attributes = True


# ── Result Schemas ─────────────────────────────────────────────────


class ResultResponse(BaseModel):
    """Response schema for result details."""
    id: UUID
    result_type: str
    file_path: str
    summary: Optional[Dict[str, Any]] = None
    created_at: datetime

    class Config:
        from_attributes = True


# ── Reference Schemas ──────────────────────────────────────────────


class ReferenceCreate(BaseModel):
    """Request schema for creating a new reference."""
    name: str = Field(..., min_length=1, max_length=255, description="Reference name")
    organism: str = Field(..., min_length=1, max_length=255, description="Organism name")
    fasta_path: str = Field(..., description="Path to reference FASTA file")
    annotation_path: Optional[str] = Field(None, description="Path to annotation file (GFF3/GTF)")

    # ── Type and classification ──
    reference_type: str = Field(
        default="custom",
        description="Reference type: contaminant, mirna_mature, mirna_hairpin, ncrna, genome, repeat, custom",
    )
    counting_strategy: str = Field(
        default="per_entry",
        description="Counting strategy: per_entry, coordinate, cluster, none",
    )

    # ── Provenance ──
    source_database: str = Field(
        default="manual",
        description="Source database name (e.g. miRBase, MirGeneDB, PmiREN, Rfam, etc.)",
    )
    source_version: Optional[str] = Field(None, description="Database version (e.g. 22.1, 3.0)")
    source_url: Optional[str] = Field(None, description="Exact download URL")
    species_filter: Optional[str] = Field(None, description="Species code used for filtering (e.g. hsa, mtr)")
    entry_count: Optional[int] = Field(None, ge=0, description="Number of sequences in FASTA")
    file_checksum: Optional[str] = Field(None, description="SHA-256 hex digest of the FASTA file")

    # ── Backward compatibility: accept genome_path as alias ──
    genome_path: Optional[str] = Field(None, description="Deprecated alias for fasta_path", exclude=True)

    def model_post_init(self, __context):
        """Allow genome_path as a fallback for fasta_path."""
        if not self.fasta_path and self.genome_path:
            self.fasta_path = self.genome_path


class ReferenceResponse(BaseModel):
    """Response schema for reference details."""
    id: UUID
    name: str
    organism: str
    fasta_path: str
    annotation_path: Optional[str] = None
    index_prefix: Optional[str] = None

    # ── Type and classification ──
    reference_type: str = "custom"
    counting_strategy: str = "per_entry"

    # ── Provenance ──
    source_database: str = "manual"
    source_version: Optional[str] = None
    source_url: Optional[str] = None
    download_date: Optional[datetime] = None
    file_checksum: Optional[str] = None
    species_filter: Optional[str] = None
    entry_count: Optional[int] = None

    created_at: datetime

    # Backward compat alias
    @property
    def genome_path(self) -> str:
        return self.fasta_path

    class Config:
        from_attributes = True


# ── Organism Reference Profile Schemas ─────────────────────────────


class AlignmentStepCreate(BaseModel):
    """Request schema for a single alignment step in a profile."""
    step_id: str = Field(..., min_length=1, max_length=64, description="Step identifier (e.g. mirna_strict)")
    reference_id: UUID = Field(..., description="Reference to align against")
    priority: int = Field(..., ge=0, description="Execution order (lower = earlier)")
    mode: str = Field(
        default="subtract_and_count",
        description="Step mode: subtract, count_only, subtract_and_count",
    )
    mismatches: int = Field(default=0, ge=0, le=3, description="Allowed mismatches")
    max_alignments: int = Field(default=10, ge=1, description="Max alignments per read")
    best_mode: bool = Field(default=True, description="Use --best flag")
    strata: bool = Field(default=True, description="Use --strata flag")
    pass_label: Optional[str] = Field(None, description="Two-pass label: strict, loose, or None")
    require_strict_hit: bool = Field(default=False, description="Only count if strict pass had a hit")


class AlignmentStepResponse(BaseModel):
    """Response schema for a single alignment step."""
    id: UUID
    step_id: str
    reference_id: UUID
    priority: int
    mode: str
    mismatches: int
    max_alignments: int
    best_mode: bool
    strata: bool
    pass_label: Optional[str] = None
    require_strict_hit: bool = False

    class Config:
        from_attributes = True


class ProfileCreate(BaseModel):
    """Request schema for creating an organism reference profile."""
    name: str = Field(..., min_length=1, max_length=255, description="Profile name")
    organism: str = Field(..., min_length=1, max_length=255, description="Organism name")
    description: Optional[str] = Field(None, description="Profile description")
    steps: List[AlignmentStepCreate] = Field(
        default_factory=list,
        description="Ordered alignment steps",
    )


class ProfileResponse(BaseModel):
    """Response schema for organism reference profile."""
    id: UUID
    name: str
    organism: str
    description: Optional[str] = None
    is_builtin: bool = False
    steps: List[AlignmentStepResponse] = Field(default_factory=list)
    created_at: datetime

    class Config:
        from_attributes = True


# ── Checkpoint Schemas ─────────────────────────────────────────────


class CheckpointResponse(BaseModel):
    """Response schema for execution checkpoint."""
    id: UUID
    rule_name: str
    status: str
    started_at: Optional[datetime] = None
    completed_at: Optional[datetime] = None
    log_text: Optional[str] = None

    class Config:
        from_attributes = True


# ── Log Schemas ────────────────────────────────────────────────────


class JobLogResponse(BaseModel):
    """Response schema for job log entry."""
    id: UUID
    level: str
    message: str
    timestamp: datetime

    class Config:
        from_attributes = True
