"""
miRNA Target Prediction Rule
Predicts mRNA targets for differentially expressed miRNAs
"""


rule targets:
    """
    Predict mRNA targets for differentially expressed miRNAs
    Uses multiple target prediction algorithms (psRNATarget, etc.)
    Integrates predictions and calculates target binding scores
    """
    input:
        de_results=OUTPUT_DIR + "/de/de_results.json"
    output:
        targets=OUTPUT_DIR + "/targets/target_predictions.json"
    params:
        organism=config.get("organism", "hsapiens"),
        methods=SETTINGS.get("targets", {}).get("methods", ["psrnatarget"]),
        job_id=JOB_ID
    log:
        OUTPUT_DIR + "/logs/targets/targets.log"
    threads: 1
    script:
        "../scripts/run_targets.py"
