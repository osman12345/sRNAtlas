"""
Post-Alignment Quality Control Rule
Assesses alignment quality and coverage metrics
"""


rule post_align_qc:
    """
    Generate QC metrics from aligned BAM files
    Includes coverage statistics, alignment rates, and quality scores
    """
    input:
        bam=OUTPUT_DIR + "/alignment/{sample}_sorted.bam",
        bai=OUTPUT_DIR + "/alignment/{sample}_sorted.bam.bai"
    output:
        qc_json=OUTPUT_DIR + "/post_align_qc/{sample}_post_qc.json"
    params:
        annotation_file=REFERENCE.get("annotation_path", ""),
        job_id=JOB_ID,
        sample_name="{sample}"
    log:
        OUTPUT_DIR + "/logs/post_align_qc/{sample}.log"
    threads: 1
    script:
        "../scripts/run_post_align_qc.py"
