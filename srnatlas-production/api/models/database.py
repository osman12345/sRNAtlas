"""
SQLAlchemy database models for sRNAtlas pipeline.
"""

from datetime import datetime
from enum import Enum as PyEnum
from typing import Optional
from uuid import uuid4

from sqlalchemy import (
    JSON,
    Boolean,
    Column,
    DateTime,
    Enum,
    Float,
    ForeignKey,
    Integer,
    String,
    Text,
    UniqueConstraint,
    create_engine,
    event,
)
from sqlalchemy.dialects.postgresql import UUID
from sqlalchemy.orm import declarative_base, relationship, sessionmaker

# Create base class for declarative models
Base = declarative_base()


# ── Enums ──────────────────────────────────────────────────────────


class JobStatus(str, PyEnum):
    """Job status enumeration."""
    QUEUED = "queued"
    RUNNING = "running"
    COMPLETED = "completed"
    FAILED = "failed"
    CANCELLED = "cancelled"


class CheckpointStatus(str, PyEnum):
    """Execution checkpoint status enumeration."""
    PENDING = "pending"
    RUNNING = "running"
    COMPLETED = "completed"
    FAILED = "failed"
    SKIPPED = "skipped"


class ReferenceType(str, PyEnum):
    """
    Classification of reference sequence databases.

    Determines how a reference is used in the sequential alignment pipeline:
    contaminant references are aligned first and subtracted, followed by
    annotation references (miRNA, ncRNA), and optionally the genome.
    """
    CONTAMINANT = "contaminant"        # rRNA, tRNA, adapter dimers, PhiX, E. coli
    MIRNA_MATURE = "mirna_mature"      # miRBase/MirGeneDB/PmiREN mature sequences
    MIRNA_HAIRPIN = "mirna_hairpin"    # miRBase/MirGeneDB/PmiREN hairpin precursors
    NCRNA = "ncrna"                    # Other ncRNAs: snoRNA, snRNA, piRNA, lncRNA
    GENOME = "genome"                  # Full genome for QC / novel discovery
    REPEAT = "repeat"                  # RepeatMasker/Dfam TE library
    CUSTOM = "custom"                  # User-defined custom reference


class ReferenceSource(str, PyEnum):
    """
    Source database for reference sequences.

    Tracks provenance for reproducibility.
    """
    MIRBASE = "miRBase"
    MIRGENEDB = "MirGeneDB"
    PMIREN = "PmiREN"
    SRNAANNO = "sRNAanno"
    RFAM = "Rfam"
    RNACENTRAL = "RNAcentral"
    GTRNDB = "GtRNAdb"
    PIRBASE = "piRBase"
    SILVA = "SILVA"
    ENSEMBL = "Ensembl"
    ENSEMBL_PLANTS = "Ensembl_Plants"
    PHYTOZOME = "Phytozome"
    REPEATMASKER = "RepeatMasker"
    NCBI = "NCBI"
    MANUAL = "manual"                  # User-uploaded without known source


class CountingStrategy(str, PyEnum):
    """
    How reads aligned to this reference should be quantified.

    PER_ENTRY: Each FASTA entry is a feature (e.g. miRBase mature — each
               sequence name IS the miRNA ID).
    COORDINATE_BASED: Requires GFF3/GTF annotation with genomic coordinates
                      (e.g. genome-level counting with featureCounts/htseq-count).
    CLUSTER_BASED: Group reads into de-novo clusters, then annotate
                   (e.g. ShortStack-style locus discovery).
    NONE: No counting for this step (contaminant filtering only).
    """
    PER_ENTRY = "per_entry"
    COORDINATE_BASED = "coordinate"
    CLUSTER_BASED = "cluster"
    NONE = "none"


class AlignmentStepMode(str, PyEnum):
    """
    How an alignment step processes reads in the sequential pipeline.

    SUBTRACT: Align and remove mapped reads from the pool (contaminant filter).
    COUNT_ONLY: Align and record hits, but pass ALL reads forward (QC mapping).
    SUBTRACT_AND_COUNT: Align, record hits, and remove mapped reads (the default
                        for annotation references like miRNA/ncRNA).
    """
    SUBTRACT = "subtract"
    COUNT_ONLY = "count_only"
    SUBTRACT_AND_COUNT = "subtract_and_count"


# ── Models ─────────────────────────────────────────────────────────


class Job(Base):
    """Pipeline job model."""
    __tablename__ = "jobs"

    id = Column(UUID(as_uuid=True), primary_key=True, default=uuid4)
    name = Column(String(255), nullable=False)
    status = Column(
        Enum(JobStatus, native_enum=False),
        nullable=False,
        default=JobStatus.QUEUED
    )
    pipeline_config = Column(JSON, nullable=False)
    created_at = Column(DateTime(timezone=True), nullable=False, default=datetime.utcnow)
    started_at = Column(DateTime(timezone=True), nullable=True)
    completed_at = Column(DateTime(timezone=True), nullable=True)
    error_message = Column(Text, nullable=True)
    output_dir = Column(String(512), nullable=True)

    # Relationships
    samples = relationship("Sample", back_populates="job", cascade="all, delete-orphan")
    results = relationship("Result", back_populates="job", cascade="all, delete-orphan")
    checkpoints = relationship(
        "ExecutionCheckpoint",
        back_populates="job",
        cascade="all, delete-orphan"
    )
    logs = relationship("JobLog", back_populates="job", cascade="all, delete-orphan")

    def __repr__(self):
        return f"<Job(id={self.id}, name={self.name}, status={self.status})>"


class Sample(Base):
    """Sample model for job input."""
    __tablename__ = "samples"

    id = Column(UUID(as_uuid=True), primary_key=True, default=uuid4)
    job_id = Column(UUID(as_uuid=True), ForeignKey("jobs.id"), nullable=False)
    name = Column(String(255), nullable=False)
    fastq_path = Column(String(512), nullable=False)
    metadata_ = Column(JSON, nullable=True)
    created_at = Column(DateTime(timezone=True), nullable=False, default=datetime.utcnow)

    # Relationships
    job = relationship("Job", back_populates="samples")

    def __repr__(self):
        return f"<Sample(id={self.id}, name={self.name})>"


class Result(Base):
    """Result model for job outputs."""
    __tablename__ = "results"

    id = Column(UUID(as_uuid=True), primary_key=True, default=uuid4)
    job_id = Column(UUID(as_uuid=True), ForeignKey("jobs.id"), nullable=False)
    result_type = Column(String(64), nullable=False)  # qc, alignment, counting, etc.
    file_path = Column(String(512), nullable=False)
    summary = Column(JSON, nullable=True)
    created_at = Column(DateTime(timezone=True), nullable=False, default=datetime.utcnow)

    # Relationships
    job = relationship("Job", back_populates="results")

    def __repr__(self):
        return f"<Result(id={self.id}, type={self.result_type})>"


class Reference(Base):
    """
    Reference sequence database record.

    Represents a single indexed reference (e.g. miRBase mature hsa, Rfam rRNA,
    or a full genome). Each reference tracks its provenance (source database,
    version, checksum) for publication-grade reproducibility.

    References are reusable across OrganismReferenceProfiles — the same Rfam
    rRNA index can be shared between human and mouse profiles.
    """
    __tablename__ = "references"

    id = Column(UUID(as_uuid=True), primary_key=True, default=uuid4)
    name = Column(String(255), nullable=False, unique=True)
    organism = Column(String(255), nullable=False)

    # ── Type and classification ──
    reference_type = Column(
        Enum(ReferenceType, native_enum=False),
        nullable=False,
        default=ReferenceType.CUSTOM,
    )
    counting_strategy = Column(
        Enum(CountingStrategy, native_enum=False),
        nullable=False,
        default=CountingStrategy.PER_ENTRY,
    )

    # ── File paths ──
    fasta_path = Column(String(512), nullable=False)           # Was genome_path
    annotation_path = Column(String(512), nullable=True)       # GFF3/GTF for coordinate counting
    index_prefix = Column(String(512), nullable=True)          # Bowtie index prefix

    # ── Provenance / version tracking ──
    source_database = Column(
        Enum(ReferenceSource, native_enum=False),
        nullable=False,
        default=ReferenceSource.MANUAL,
    )
    source_version = Column(String(64), nullable=True)         # e.g. "22.1", "3.0", "14.10"
    source_url = Column(String(1024), nullable=True)           # Exact download URL
    download_date = Column(DateTime(timezone=True), nullable=True)
    file_checksum = Column(String(64), nullable=True)          # SHA-256 hex digest
    species_filter = Column(String(64), nullable=True)         # e.g. "hsa", "mtr", "ath"
    entry_count = Column(Integer, nullable=True)               # Number of sequences after filtering

    # ── Timestamps ──
    created_at = Column(DateTime(timezone=True), nullable=False, default=datetime.utcnow)
    updated_at = Column(
        DateTime(timezone=True),
        nullable=False,
        default=datetime.utcnow,
        onupdate=datetime.utcnow
    )

    # ── Relationships ──
    alignment_steps = relationship(
        "AlignmentStep",
        back_populates="reference",
        cascade="all, delete-orphan",
    )

    # ── Backward compatibility ──
    @property
    def genome_path(self) -> str:
        """Backward-compatible alias for fasta_path."""
        return self.fasta_path

    @genome_path.setter
    def genome_path(self, value: str):
        self.fasta_path = value

    def __repr__(self):
        return (
            f"<Reference(id={self.id}, name={self.name}, "
            f"type={self.reference_type}, organism={self.organism})>"
        )


class OrganismReferenceProfile(Base):
    """
    Named collection of alignment steps for an organism.

    A profile defines the ordered sequence of alignment references and their
    modes for a specific organism. For example, a "Human miRNA profiling"
    profile would include: contaminant filter → mature miRNA (strict) →
    mature miRNA (loose) → hairpin → ncRNA → genome (QC).

    Profiles are reusable across jobs and can be shared as YAML/JSON manifests.
    The same individual Reference records can appear in multiple profiles.
    """
    __tablename__ = "organism_reference_profiles"

    id = Column(UUID(as_uuid=True), primary_key=True, default=uuid4)
    name = Column(String(255), nullable=False, unique=True)
    organism = Column(String(255), nullable=False)
    description = Column(Text, nullable=True)

    # Whether this is a built-in template or user-created
    is_builtin = Column(Boolean, nullable=False, default=False)

    # ── Timestamps ──
    created_at = Column(DateTime(timezone=True), nullable=False, default=datetime.utcnow)
    updated_at = Column(
        DateTime(timezone=True),
        nullable=False,
        default=datetime.utcnow,
        onupdate=datetime.utcnow,
    )

    # ── Relationships ──
    alignment_steps = relationship(
        "AlignmentStep",
        back_populates="profile",
        cascade="all, delete-orphan",
        order_by="AlignmentStep.priority",
    )

    def __repr__(self):
        return (
            f"<OrganismReferenceProfile(id={self.id}, name={self.name}, "
            f"organism={self.organism}, steps={len(self.alignment_steps)})>"
        )


class AlignmentStep(Base):
    """
    Single step in a sequential multi-reference alignment pipeline.

    Each step maps to one reference and defines how reads flow through
    the alignment DAG: whether to subtract aligned reads, count them,
    or both. Steps within a profile are ordered by `priority`.

    The two-pass miRNA strategy (miRge-style) is modeled as two separate
    steps pointing to the same reference: a strict pass (mismatches=0,
    mode=subtract_and_count) followed by a loose pass (mismatches=1,
    mode=count_only, require_strict_hit=True).
    """
    __tablename__ = "alignment_steps"

    id = Column(UUID(as_uuid=True), primary_key=True, default=uuid4)
    profile_id = Column(
        UUID(as_uuid=True),
        ForeignKey("organism_reference_profiles.id"),
        nullable=False,
    )
    reference_id = Column(
        UUID(as_uuid=True),
        ForeignKey("references.id"),
        nullable=False,
    )

    # ── Step identity ──
    step_id = Column(String(64), nullable=False)               # e.g. "contaminant_filter", "mirna_strict"
    priority = Column(Integer, nullable=False)                  # Execution order (lower = earlier)

    # ── Alignment parameters ──
    mode = Column(
        Enum(AlignmentStepMode, native_enum=False),
        nullable=False,
        default=AlignmentStepMode.SUBTRACT_AND_COUNT,
    )
    mismatches = Column(Integer, nullable=False, default=0)
    max_alignments = Column(Integer, nullable=False, default=10)
    best_mode = Column(Boolean, nullable=False, default=True)
    strata = Column(Boolean, nullable=False, default=True)

    # ── Two-pass strategy ──
    pass_label = Column(String(32), nullable=True)             # "strict", "loose", or None
    require_strict_hit = Column(Boolean, nullable=False, default=False)

    # ── Uniqueness: one step_id per profile ──
    __table_args__ = (
        UniqueConstraint("profile_id", "step_id", name="uq_profile_step_id"),
    )

    # ── Relationships ──
    profile = relationship("OrganismReferenceProfile", back_populates="alignment_steps")
    reference = relationship("Reference", back_populates="alignment_steps")

    def __repr__(self):
        return (
            f"<AlignmentStep(step_id={self.step_id}, priority={self.priority}, "
            f"mode={self.mode}, mismatches={self.mismatches})>"
        )


class ExecutionCheckpoint(Base):
    """Execution checkpoint tracking model."""
    __tablename__ = "execution_checkpoints"

    id = Column(UUID(as_uuid=True), primary_key=True, default=uuid4)
    job_id = Column(UUID(as_uuid=True), ForeignKey("jobs.id"), nullable=False)
    rule_name = Column(String(255), nullable=False)
    status = Column(
        Enum(CheckpointStatus, native_enum=False),
        nullable=False,
        default=CheckpointStatus.PENDING
    )
    started_at = Column(DateTime(timezone=True), nullable=True)
    completed_at = Column(DateTime(timezone=True), nullable=True)
    log_text = Column(Text, nullable=True)

    # Relationships
    job = relationship("Job", back_populates="checkpoints")

    def __repr__(self):
        return f"<ExecutionCheckpoint(id={self.id}, rule={self.rule_name}, status={self.status})>"


class JobLog(Base):
    """Job execution log model."""
    __tablename__ = "job_logs"

    id = Column(UUID(as_uuid=True), primary_key=True, default=uuid4)
    job_id = Column(UUID(as_uuid=True), ForeignKey("jobs.id"), nullable=False)
    level = Column(String(32), nullable=False)  # DEBUG, INFO, WARNING, ERROR, CRITICAL
    message = Column(Text, nullable=False)
    timestamp = Column(DateTime(timezone=True), nullable=False, default=datetime.utcnow)

    # Relationships
    job = relationship("Job", back_populates="logs")

    def __repr__(self):
        return f"<JobLog(id={self.id}, level={self.level}, timestamp={self.timestamp})>"


# ── Database connection functions ──────────────────────────────────


def get_engine(database_url: str):
    """
    Create and return SQLAlchemy engine.

    Args:
        database_url: Database connection URL (e.g., postgresql://user:pass@host/dbname)

    Returns:
        SQLAlchemy Engine instance
    """
    engine = create_engine(
        database_url,
        echo=False,
        pool_pre_ping=True,
        pool_size=10,
        max_overflow=20,
    )
    return engine


def get_session_factory(engine):
    """
    Create and return SQLAlchemy session factory.

    Args:
        engine: SQLAlchemy Engine instance

    Returns:
        sessionmaker factory
    """
    return sessionmaker(bind=engine, expire_on_commit=False)


def init_db(database_url: str):
    """
    Initialize database tables.

    Args:
        database_url: Database connection URL
    """
    engine = get_engine(database_url)

    # Create all tables
    Base.metadata.create_all(engine)

    return engine
