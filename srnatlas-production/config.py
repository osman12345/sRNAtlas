"""
Production configuration system for sRNAtlas.

Uses Pydantic v2 BaseSettings to load configuration from environment variables
with SRNATLAS_ prefix. All settings are validated and type-safe.
"""

from functools import lru_cache
from typing import Optional, Dict, List

from pydantic import Field, ConfigDict
from pydantic_settings import BaseSettings


class DatabaseSettings(BaseSettings):
    """Database configuration."""

    postgres_url: str = Field(
        default="postgresql://user:password@localhost:5432/srnatlas",
        description="PostgreSQL connection URL",
        alias="SRNATLAS_DATABASE_URL",
    )
    echo: bool = Field(
        default=False,
        description="Enable SQLAlchemy echo for SQL logging",
        alias="SRNATLAS_DATABASE_ECHO",
    )

    model_config = ConfigDict(env_prefix="SRNATLAS_DATABASE_")


class RedisSettings(BaseSettings):
    """Redis cache configuration."""

    url: str = Field(
        default="redis://localhost:6379",
        description="Redis connection URL",
        alias="SRNATLAS_REDIS_URL",
    )

    model_config = ConfigDict(env_prefix="SRNATLAS_REDIS_")


class MinIOSettings(BaseSettings):
    """MinIO object storage configuration."""

    endpoint: str = Field(
        default="localhost:9000",
        description="MinIO endpoint URL",
        alias="SRNATLAS_MINIO_ENDPOINT",
    )
    access_key: str = Field(
        default="minioadmin",
        description="MinIO access key",
        alias="SRNATLAS_MINIO_ACCESS_KEY",
    )
    secret_key: str = Field(
        default="minioadmin",
        description="MinIO secret key",
        alias="SRNATLAS_MINIO_SECRET_KEY",
    )
    bucket_name: str = Field(
        default="srnatlas",
        description="MinIO bucket name for storing data",
        alias="SRNATLAS_MINIO_BUCKET_NAME",
    )

    model_config = ConfigDict(env_prefix="SRNATLAS_MINIO_")


class AlignmentSettings(BaseSettings):
    """Read alignment pipeline configuration."""

    threads: int = Field(
        default=8,
        description="Number of threads for alignment",
        alias="SRNATLAS_ALIGNMENT_THREADS",
    )
    mismatches: int = Field(
        default=1,
        description="Maximum number of mismatches allowed",
        alias="SRNATLAS_ALIGNMENT_MISMATCHES",
    )
    max_alignments: int = Field(
        default=10,
        description="Maximum number of alignments to report per read",
        alias="SRNATLAS_ALIGNMENT_MAX_ALIGNMENTS",
    )
    suppress_multi: int = Field(
        default=0,
        description="Suppress alignments with >N mismatches (0=off)",
        alias="SRNATLAS_ALIGNMENT_SUPPRESS_MULTI",
    )
    report_all: bool = Field(
        default=False,
        description="Report all alignments instead of best only",
        alias="SRNATLAS_ALIGNMENT_REPORT_ALL",
    )
    best_mode: bool = Field(
        default=True,
        description="Use best mode alignment",
        alias="SRNATLAS_ALIGNMENT_BEST_MODE",
    )
    strata: bool = Field(
        default=True,
        description="Use strata mode (report alignments within best)",
        alias="SRNATLAS_ALIGNMENT_STRATA",
    )
    min_length: int = Field(
        default=18,
        description="Minimum read length to align",
        alias="SRNATLAS_ALIGNMENT_MIN_LENGTH",
    )
    max_length: int = Field(
        default=35,
        description="Maximum read length to align",
        alias="SRNATLAS_ALIGNMENT_MAX_LENGTH",
    )
    seed_length: int = Field(
        default=18,
        description="Seed length for alignment",
        alias="SRNATLAS_ALIGNMENT_SEED_LENGTH",
    )

    model_config = ConfigDict(env_prefix="SRNATLAS_ALIGNMENT_")


class QCSettings(BaseSettings):
    """Quality control configuration."""

    min_quality: int = Field(
        default=20,
        description="Minimum base quality score",
        alias="SRNATLAS_QC_MIN_QUALITY",
    )
    min_length: int = Field(
        default=18,
        description="Minimum read length after QC",
        alias="SRNATLAS_QC_MIN_LENGTH",
    )
    max_length: int = Field(
        default=200,
        description="Maximum read length after QC",
        alias="SRNATLAS_QC_MAX_LENGTH",
    )
    adapter_sequence: str = Field(
        default="AGATCGGAAGAGCACACGTCT",
        description="Adapter sequence to remove",
        alias="SRNATLAS_QC_ADAPTER_SEQUENCE",
    )
    size_ranges: Dict[str, tuple] = Field(
        default={
            "microRNA": (18, 25),
            "siRNA": (20, 25),
            "piRNA": (26, 32),
            "other": (18, 35),
        },
        description="Size ranges for different small RNA classes",
        alias="SRNATLAS_QC_SIZE_RANGES",
    )
    rna_types: Dict[str, str] = Field(
        default={
            "miRNA": "miRNA",
            "siRNA": "siRNA",
            "piRNA": "piRNA",
            "snoRNA": "snoRNA",
            "tRNA": "tRNA",
            "rRNA": "rRNA",
        },
        description="RNA types and their abbreviations",
        alias="SRNATLAS_QC_RNA_TYPES",
    )
    plant_rna_types: Dict[str, str] = Field(
        default={
            "miRNA": "miRNA",
            "siRNA": "siRNA",
            "nsiRNA": "nsiRNA",
            "snoRNA": "snoRNA",
            "tRNA": "tRNA",
            "rRNA": "rRNA",
        },
        description="RNA types for plants",
        alias="SRNATLAS_QC_PLANT_RNA_TYPES",
    )

    model_config = ConfigDict(env_prefix="SRNATLAS_QC_")


class CountingSettings(BaseSettings):
    """Read counting configuration."""

    min_mapq: int = Field(
        default=0,
        description="Minimum mapping quality score",
        alias="SRNATLAS_COUNTING_MIN_MAPQ",
    )
    count_mode: str = Field(
        default="union",
        description="Counting mode: 'union', 'intersection-strict', or 'intersection-nonempty'",
        alias="SRNATLAS_COUNTING_MODE",
    )
    strand_specific: bool = Field(
        default=False,
        description="Count reads in strand-specific manner",
        alias="SRNATLAS_COUNTING_STRAND_SPECIFIC",
    )
    min_counts_per_sample: int = Field(
        default=1,
        description="Minimum counts per sample to keep feature",
        alias="SRNATLAS_COUNTING_MIN_COUNTS_PER_SAMPLE",
    )
    min_samples_detected: int = Field(
        default=2,
        description="Minimum number of samples with detectable counts",
        alias="SRNATLAS_COUNTING_MIN_SAMPLES_DETECTED",
    )
    min_cpm: float = Field(
        default=0.5,
        description="Minimum CPM (counts per million) threshold",
        alias="SRNATLAS_COUNTING_MIN_CPM",
    )

    model_config = ConfigDict(env_prefix="SRNATLAS_COUNTING_")


class DESeqSettings(BaseSettings):
    """Differential expression analysis configuration."""

    min_cpm: float = Field(
        default=0.5,
        description="Minimum CPM for filtering lowly expressed genes",
        alias="SRNATLAS_DESEQ_MIN_CPM",
    )
    min_samples: int = Field(
        default=2,
        description="Minimum samples with detectable expression",
        alias="SRNATLAS_DESEQ_MIN_SAMPLES",
    )
    padj_threshold: float = Field(
        default=0.05,
        description="Adjusted p-value threshold for significance",
        alias="SRNATLAS_DESEQ_PADJ_THRESHOLD",
    )
    lfc_threshold: float = Field(
        default=0.585,
        description="Log2 fold-change threshold (0.585 = 1.5 fold)",
        alias="SRNATLAS_DESEQ_LFC_THRESHOLD",
    )
    use_sva: bool = Field(
        default=True,
        description="Use Surrogate Variable Analysis for batch correction",
        alias="SRNATLAS_DESEQ_USE_SVA",
    )
    max_surrogate_variables: int = Field(
        default=5,
        description="Maximum number of surrogate variables",
        alias="SRNATLAS_DESEQ_MAX_SURROGATE_VARIABLES",
    )

    model_config = ConfigDict(env_prefix="SRNATLAS_DESEQ_")


class EnrichmentSettings(BaseSettings):
    """Functional enrichment analysis configuration."""

    go_ontologies: List[str] = Field(
        default=["BP", "MF", "CC"],
        description="Gene Ontology aspects: BP (biological process), MF (molecular function), CC (cellular component)",
        alias="SRNATLAS_ENRICHMENT_GO_ONTOLOGIES",
    )
    min_gene_set_size: int = Field(
        default=10,
        description="Minimum gene set size",
        alias="SRNATLAS_ENRICHMENT_MIN_GENE_SET_SIZE",
    )
    max_gene_set_size: int = Field(
        default=500,
        description="Maximum gene set size",
        alias="SRNATLAS_ENRICHMENT_MAX_GENE_SET_SIZE",
    )
    enrichment_padj: float = Field(
        default=0.05,
        description="Adjusted p-value threshold for enrichment",
        alias="SRNATLAS_ENRICHMENT_PADJ",
    )
    use_kegg: bool = Field(
        default=True,
        description="Include KEGG pathway enrichment",
        alias="SRNATLAS_ENRICHMENT_USE_KEGG",
    )

    model_config = ConfigDict(env_prefix="SRNATLAS_ENRICHMENT_")


class RNACentralSettings(BaseSettings):
    """RNAcentral database integration configuration."""

    base_url: str = Field(
        default="https://rnacentral.org",
        description="RNAcentral base URL",
        alias="SRNATLAS_RNACENTRAL_BASE_URL",
    )
    api_url: str = Field(
        default="https://rnacentral.org/api/v1",
        description="RNAcentral API URL",
        alias="SRNATLAS_RNACENTRAL_API_URL",
    )
    organisms: Dict[str, str] = Field(
        default={
            "Homo sapiens": "9606",
            "Mus musculus": "10090",
            "Arabidopsis thaliana": "3702",
            "Caenorhabditis elegans": "6239",
            "Drosophila melanogaster": "7227",
        },
        description="Mapping of organism names to NCBI taxonomy IDs",
        alias="SRNATLAS_RNACENTRAL_ORGANISMS",
    )
    rna_categories: Dict[str, str] = Field(
        default={
            "miRNA": "miRNA",
            "piRNA": "piRNA",
            "snoRNA": "snoRNA",
            "tRNA": "tRNA",
            "rRNA": "rRNA",
            "lncRNA": "lncRNA",
        },
        description="RNA category mappings",
        alias="SRNATLAS_RNACENTRAL_RNA_CATEGORIES",
    )

    model_config = ConfigDict(env_prefix="SRNATLAS_RNACENTRAL_")


class PipelineSettings(BaseSettings):
    """Pipeline execution configuration."""

    max_concurrent_jobs: int = Field(
        default=3,
        description="Maximum number of concurrent pipeline jobs",
        alias="SRNATLAS_PIPELINE_MAX_CONCURRENT_JOBS",
    )
    job_timeout_hours: int = Field(
        default=24,
        description="Timeout for pipeline jobs in hours",
        alias="SRNATLAS_PIPELINE_JOB_TIMEOUT_HOURS",
    )
    max_upload_size_mb: int = Field(
        default=5000,
        description="Maximum file upload size in MB",
        alias="SRNATLAS_PIPELINE_MAX_UPLOAD_SIZE_MB",
    )

    model_config = ConfigDict(env_prefix="SRNATLAS_PIPELINE_")


class Settings(BaseSettings):
    """Main settings class aggregating all configuration sections."""

    # Environment
    environment: str = Field(
        default="production",
        description="Environment name (development, staging, production)",
        alias="SRNATLAS_ENVIRONMENT",
    )
    debug: bool = Field(
        default=False,
        description="Enable debug mode",
        alias="SRNATLAS_DEBUG",
    )

    # Application
    app_name: str = Field(
        default="sRNAtlas",
        description="Application name",
        alias="SRNATLAS_APP_NAME",
    )
    app_version: str = Field(
        default="2.0.0",
        description="Application version",
        alias="SRNATLAS_APP_VERSION",
    )

    # Service configurations
    database: DatabaseSettings = Field(default_factory=DatabaseSettings)
    redis: RedisSettings = Field(default_factory=RedisSettings)
    minio: MinIOSettings = Field(default_factory=MinIOSettings)
    alignment: AlignmentSettings = Field(default_factory=AlignmentSettings)
    qc: QCSettings = Field(default_factory=QCSettings)
    counting: CountingSettings = Field(default_factory=CountingSettings)
    deseq: DESeqSettings = Field(default_factory=DESeqSettings)
    enrichment: EnrichmentSettings = Field(default_factory=EnrichmentSettings)
    rnacentral: RNACentralSettings = Field(default_factory=RNACentralSettings)
    pipeline: PipelineSettings = Field(default_factory=PipelineSettings)

    model_config = ConfigDict(
        env_prefix="SRNATLAS_",
        case_sensitive=True,
        env_file=".env",
        env_file_encoding="utf-8",
        extra="ignore",
    )


@lru_cache(maxsize=1)
def get_settings() -> Settings:
    """
    Get cached settings instance.

    Returns:
        Settings: Singleton settings instance with lru_cache.
    """
    return Settings()
