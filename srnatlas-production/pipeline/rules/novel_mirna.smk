"""
Novel miRNA Discovery Rule
Identifies putative novel miRNAs from unaligned reads
"""


rule novel_mirna:
    """
    Discover putative novel miRNAs from unmapped reads
    Performs secondary structure prediction and conservation analysis
    Applies machine learning filters for miRNA-like characteristics
    """
    input:
        unaligned=expand(OUTPUT_DIR + "/alignment/{sample}_unaligned.fq", sample=SAMPLE_NAMES)
    output:
        novel=OUTPUT_DIR + "/novel_mirna/novel_mirna_results.json"
    params:
        min_length=SETTINGS.get("novel_mirna", {}).get("min_length", 18),
        max_length=SETTINGS.get("novel_mirna", {}).get("max_length", 25),
        job_id=JOB_ID,
        sample_names=",".join(SAMPLE_NAMES)
    log:
        OUTPUT_DIR + "/logs/novel_mirna/novel_mirna.log"
    threads: 2
    script:
        "../scripts/run_novel_mirna.py"
