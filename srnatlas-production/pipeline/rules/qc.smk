"""
Quality Control (QC) Rule
Performs initial quality assessment on raw FASTQ files
"""


rule qc:
    """
    Run quality control analysis on raw FASTQ files
    Generates QC metrics and statistics
    """
    input:
        fastq=lambda wildcards: SAMPLES[wildcards.sample]
    output:
        qc_json=OUTPUT_DIR + "/qc/{sample}_qc.json"
    params:
        max_reads=SETTINGS.get("qc", {}).get("max_reads", 100000),
        job_id=JOB_ID,
        sample_name="{sample}"
    log:
        OUTPUT_DIR + "/logs/qc/{sample}.log"
    threads: 1
    script:
        "../scripts/run_qc.py"
