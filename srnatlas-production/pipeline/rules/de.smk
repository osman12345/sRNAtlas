"""
Differential Expression Analysis Rule
Performs statistical testing for condition-specific miRNA expression changes
"""


rule de:
    """
    Perform differential expression analysis using DESeq2
    Compares conditions/groups defined in metadata file
    Generates results with p-values, fold changes, and effect sizes
    """
    input:
        count_matrix=OUTPUT_DIR + "/counting/filtered_counts.csv"
    output:
        de_results=OUTPUT_DIR + "/de/de_results.json"
    params:
        metadata_file=METADATA_FILE,
        design_formula=SETTINGS.get("deseq", {}).get("design_formula", "~condition"),
        padj_threshold=SETTINGS.get("deseq", {}).get("padj_threshold", 0.05),
        lfc_threshold=SETTINGS.get("deseq", {}).get("lfc_threshold", 0.585),
        job_id=JOB_ID
    log:
        OUTPUT_DIR + "/logs/de/de.log"
    threads: 4
    script:
        "../scripts/run_de.py"
