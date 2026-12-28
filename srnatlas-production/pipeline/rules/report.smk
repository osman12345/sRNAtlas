"""
Report Generation Rule
Aggregates all pipeline results into comprehensive HTML report
"""


def get_report_inputs():
    """Conditionally include report inputs based on enabled steps"""
    inputs = {}

    if "qc" in STEPS:
        inputs["qc"] = expand(OUTPUT_DIR + "/qc/{sample}_qc.json", sample=SAMPLE_NAMES)
    else:
        inputs["qc"] = []

    if "counting" in STEPS:
        inputs["counts"] = OUTPUT_DIR + "/counting/count_matrix.csv"
    else:
        inputs["counts"] = []

    if "post_align_qc" in STEPS:
        inputs["post_qc"] = expand(OUTPUT_DIR + "/post_align_qc/{sample}_post_qc.json", sample=SAMPLE_NAMES)
    else:
        inputs["post_qc"] = []

    if "de" in STEPS:
        inputs["de"] = OUTPUT_DIR + "/de/de_results.json"
    else:
        inputs["de"] = []

    if "enrichment" in STEPS:
        inputs["enrichment"] = OUTPUT_DIR + "/enrichment/enrichment_results.json"
    else:
        inputs["enrichment"] = []

    if "targets" in STEPS:
        inputs["targets"] = OUTPUT_DIR + "/targets/target_predictions.json"
    else:
        inputs["targets"] = []

    if "isomirs" in STEPS:
        inputs["isomirs"] = OUTPUT_DIR + "/isomirs/isomir_results.json"
    else:
        inputs["isomirs"] = []

    if "novel_mirna" in STEPS:
        inputs["novel"] = OUTPUT_DIR + "/novel_mirna/novel_mirna_results.json"
    else:
        inputs["novel"] = []

    return inputs


rule report:
    """
    Generate comprehensive HTML report of pipeline results
    Aggregates QC metrics, counts, DE results, enrichment, and predictions
    Creates interactive visualizations and summary statistics
    """
    input:
        unpack(get_report_inputs())
    output:
        report_html=OUTPUT_DIR + "/report/pipeline_report.html",
        summary_json=OUTPUT_DIR + "/report/summary.json"
    params:
        job_id=JOB_ID,
        steps=",".join(STEPS),
        output_dir=OUTPUT_DIR,
        sample_names=",".join(SAMPLE_NAMES)
    log:
        OUTPUT_DIR + "/logs/report/report.log"
    threads: 1
    script:
        "../scripts/run_report.py"
