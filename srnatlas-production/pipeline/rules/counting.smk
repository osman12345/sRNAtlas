"""
Feature Counting Rule

Aggregates alignments to generate count matrices for miRNA and other small RNA
features. Supports two modes:

1. Sequential multi-reference (new): Uses per-step BAM files from the alignment
   rule's step_summary.json. Each step that produced counts (mode = count_only
   or subtract_and_count) contributes its BAM independently.

2. Legacy single-reference: Uses the merged sorted BAM file from alignment.

Counting strategies are determined per alignment step:
  - per_entry: Each FASTA reference entry = one feature (small RNA databases)
  - coordinate: GFF3/GTF coordinate-based counting (genomic features)
  - cluster: ShortStack-style cluster counting (de novo loci)
  - none: Skip counting for this step
"""


rule counting:
    """
    Count alignments to small RNA features from all samples.
    Generates raw count matrix, normalized counts, and filtered counts.
    Applies CPM-based filtering and sample detection thresholds.
    """
    input:
        bam_files=expand(OUTPUT_DIR + "/alignment/{sample}_sorted.bam", sample=SAMPLE_NAMES),
        bai_files=expand(OUTPUT_DIR + "/alignment/{sample}_sorted.bam.bai", sample=SAMPLE_NAMES)
    output:
        count_matrix=OUTPUT_DIR + "/counting/count_matrix.csv",
        normalized=OUTPUT_DIR + "/counting/normalized_counts.csv",
        filtered=OUTPUT_DIR + "/counting/filtered_counts.csv"
    params:
        alignment_steps=ALIGNMENT_STEPS,
        annotation_file=REFERENCE.get("annotation_path", "") if REFERENCE else "",
        min_cpm=SETTINGS.get("counting", {}).get("min_cpm", 0.5),
        min_samples=SETTINGS.get("counting", {}).get("min_samples_detected", 2),
        job_id=JOB_ID,
        sample_names=",".join(SAMPLE_NAMES)
    log:
        OUTPUT_DIR + "/logs/counting/counting.log"
    threads: 1
    script:
        "../scripts/run_counting.py"
