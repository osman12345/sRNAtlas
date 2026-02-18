"""
Adapter Trimming Rule
Removes sequencing adapters and filters by length and quality
"""


rule trimming:
    """
    Trim 3' adapters and apply quality/length filters
    Uses cutadapt for adapter removal and trimming
    """
    input:
        fastq=lambda wildcards: SAMPLES[wildcards.sample]
    output:
        trimmed=OUTPUT_DIR + "/trimmed/{sample}_trimmed.fastq"
    params:
        adapter_3=SETTINGS.get("trimming", {}).get("adapter_3", "TGGAATTCTCGGGTGCCAAGG"),
        min_length=SETTINGS.get("trimming", {}).get("min_length", 18),
        max_length=SETTINGS.get("trimming", {}).get("max_length", 35),
        quality_cutoff=SETTINGS.get("trimming", {}).get("quality_cutoff", 20),
        error_rate=SETTINGS.get("trimming", {}).get("error_rate", 0.1),
        job_id=JOB_ID,
        sample_name="{sample}"
    log:
        OUTPUT_DIR + "/logs/trimming/{sample}.log"
    threads: 4
    script:
        "../scripts/run_trimming.py"
