"""
isomiR Analysis Rule
Analyzes miRNA variants (isomiRs) and their expression patterns
"""


rule isomirs:
    """
    Detect and analyze miRNA variants (isomiRs) from alignments
    Classifies isomiRs by type (5', 3', mismatch variants)
    Generates isoform-level expression profiles
    """
    input:
        bam_files=expand(OUTPUT_DIR + "/alignment/{sample}_sorted.bam", sample=SAMPLE_NAMES),
        reference=REFERENCE.get("genome_path", "")
    output:
        isomirs=OUTPUT_DIR + "/isomirs/isomir_results.json"
    params:
        metadata_file=METADATA_FILE,
        annotation_file=REFERENCE.get("annotation_path", ""),
        job_id=JOB_ID,
        sample_names=",".join(SAMPLE_NAMES)
    log:
        OUTPUT_DIR + "/logs/isomirs/isomirs.log"
    threads: 2
    script:
        "../scripts/run_isomirs.py"
