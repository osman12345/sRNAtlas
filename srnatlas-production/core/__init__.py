"""Core business logic layer for sRNAtlas.

This module contains pure business logic for sRNAtlas data processing, analysis,
and reporting. It is independent of API frameworks and database layers, making it
reusable across different interfaces (REST API, CLI, web UI, etc.).

The core layer includes:
- QC (quality control) analysis and filtering
- Alignment with bowtie2 and samtools
- Adapter trimming with cutadapt
- Read counting from BAM files
- Differential expression analysis with pyDESeq2
- Enrichment analysis with g:Profiler
- IsomiR (miRNA variant) detection and analysis
- Novel miRNA discovery
- miRNA target prediction
- Post-alignment QC metrics
- Reference sequence management
- Report generation

All functions in this module should be independent of HTTP requests, database
sessions, and framework-specific concerns. They accept standard Python types
and file paths as input and return standard Python types.
"""

__version__ = "2.0.0-alpha"

# Import QC functions
try:
    from .qc import (
        analyze_fastq_basic,
        run_fastqc,
        analyze_size_distribution,
        check_rrna_contamination,
        detect_qc_outliers,
    )
except ImportError as e:
    __import__('warnings').warn(f"Could not import qc module: {e}")
    analyze_fastq_basic = None
    run_fastqc = None
    analyze_size_distribution = None
    check_rrna_contamination = None
    detect_qc_outliers = None

# Import alignment functions
try:
    from .alignment import (
        check_bowtie_installed,
        check_samtools_installed,
        run_alignment,
        run_batch_alignment,
        build_bowtie_index,
        parse_bowtie_log,
    )
except ImportError as e:
    __import__('warnings').warn(f"Could not import alignment module: {e}")
    check_bowtie_installed = None
    check_samtools_installed = None
    run_alignment = None
    run_batch_alignment = None
    build_bowtie_index = None
    parse_bowtie_log = None

# Import trimming functions
try:
    from .trimming import (
        check_cutadapt_installed,
        run_cutadapt,
        batch_trim_files,
    )
except ImportError as e:
    __import__('warnings').warn(f"Could not import trimming module: {e}")
    check_cutadapt_installed = None
    run_cutadapt = None
    batch_trim_files = None

# Import counting functions
try:
    from .counting import (
        count_reads_from_bam,
        process_bam_files,
        annotate_count_matrix,
        filter_low_counts,
        normalize_counts,
    )
except ImportError as e:
    __import__('warnings').warn(f"Could not import counting module: {e}")
    count_reads_from_bam = None
    process_bam_files = None
    annotate_count_matrix = None
    filter_low_counts = None
    normalize_counts = None

# Import differential expression functions
try:
    from .differential import (
        run_pydeseq2_analysis,
        apply_global_fdr,
        extract_significant_genes,
    )
except ImportError as e:
    __import__('warnings').warn(f"Could not import differential module: {e}")
    run_pydeseq2_analysis = None
    apply_global_fdr = None
    extract_significant_genes = None

# Import enrichment functions
try:
    from .enrichment import (
        run_gprofiler_enrichment,
        extract_target_genes,
        summarize_enrichment,
    )
except ImportError as e:
    __import__('warnings').warn(f"Could not import enrichment module: {e}")
    run_gprofiler_enrichment = None
    extract_target_genes = None
    summarize_enrichment = None

# Import isomiR functions
try:
    from .isomirs import (
        detect_isomirs,
        classify_variant,
        analyze_differential_isomirs,
        detect_arm_pairs,
        calculate_arm_ratios,
        analyze_arm_switching,
    )
except ImportError as e:
    __import__('warnings').warn(f"Could not import isomirs module: {e}")
    detect_isomirs = None
    classify_variant = None
    analyze_differential_isomirs = None
    detect_arm_pairs = None
    calculate_arm_ratios = None
    analyze_arm_switching = None

# Import novel miRNA discovery functions
try:
    from .novel_mirna import (
        run_novel_discovery,
        cluster_sequences,
        filter_novel_candidates,
    )
except ImportError as e:
    __import__('warnings').warn(f"Could not import novel_mirna module: {e}")
    run_novel_discovery = None
    cluster_sequences = None
    filter_novel_candidates = None

# Import target prediction functions
try:
    from .targets import (
        submit_psrnatarget_job,
        predict_targets_local,
        run_miranda,
        load_mirna_from_de_results,
    )
except ImportError as e:
    __import__('warnings').warn(f"Could not import targets module: {e}")
    submit_psrnatarget_job = None
    predict_targets_local = None
    run_miranda = None
    load_mirna_from_de_results = None

# Import post-alignment QC functions
try:
    from .post_align_qc import (
        analyze_bam_basic,
        get_flagstat,
        analyze_rna_type_distribution,
    )
except ImportError as e:
    __import__('warnings').warn(f"Could not import post_align_qc module: {e}")
    analyze_bam_basic = None
    get_flagstat = None
    analyze_rna_type_distribution = None

# Import reference functions
try:
    from .references import (
        fetch_mirbase_sequences,
        fetch_rnacentral_sequences,
        fetch_rfam_sequences,
        save_sequences_to_fasta,
        build_reference_index,
    )
except ImportError as e:
    __import__('warnings').warn(f"Could not import references module: {e}")
    fetch_mirbase_sequences = None
    fetch_rnacentral_sequences = None
    fetch_rfam_sequences = None
    save_sequences_to_fasta = None
    build_reference_index = None

# Import report generation functions
try:
    from .reports import (
        generate_html_report,
        generate_summary_stats,
        export_results_table,
    )
except ImportError as e:
    __import__('warnings').warn(f"Could not import reports module: {e}")
    generate_html_report = None
    generate_summary_stats = None
    export_results_table = None


__all__ = [
    # QC functions
    "analyze_fastq_basic",
    "run_fastqc",
    "analyze_size_distribution",
    "check_rrna_contamination",
    "detect_qc_outliers",
    # Alignment functions
    "check_bowtie_installed",
    "check_samtools_installed",
    "run_alignment",
    "run_batch_alignment",
    "build_bowtie_index",
    "parse_bowtie_log",
    # Trimming functions
    "check_cutadapt_installed",
    "run_cutadapt",
    "batch_trim_files",
    # Counting functions
    "count_reads_from_bam",
    "process_bam_files",
    "annotate_count_matrix",
    "filter_low_counts",
    "normalize_counts",
    # Differential expression functions
    "run_pydeseq2_analysis",
    "apply_global_fdr",
    "extract_significant_genes",
    # Enrichment functions
    "run_gprofiler_enrichment",
    "extract_target_genes",
    "summarize_enrichment",
    # IsomiR functions
    "detect_isomirs",
    "classify_variant",
    "analyze_differential_isomirs",
    "detect_arm_pairs",
    "calculate_arm_ratios",
    "analyze_arm_switching",
    # Novel miRNA discovery functions
    "run_novel_discovery",
    "cluster_sequences",
    "filter_novel_candidates",
    # Target prediction functions
    "submit_psrnatarget_job",
    "predict_targets_local",
    "run_miranda",
    "load_mirna_from_de_results",
    # Post-alignment QC functions
    "analyze_bam_basic",
    "get_flagstat",
    "analyze_rna_type_distribution",
    # Reference functions
    "fetch_mirbase_sequences",
    "fetch_rnacentral_sequences",
    "fetch_rfam_sequences",
    "save_sequences_to_fasta",
    "build_reference_index",
    # Report generation functions
    "generate_html_report",
    "generate_summary_stats",
    "export_results_table",
]
