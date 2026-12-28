"""
Functional Enrichment Analysis Rule
Analyzes biological pathways and Gene Ontology terms enriched in DE results
"""


rule enrichment:
    """
    Perform functional enrichment analysis on differentially expressed miRNAs
    Tests enrichment of GO terms and KEGG pathways
    Returns multiple test correction and effect sizes
    """
    input:
        de_results=OUTPUT_DIR + "/de/de_results.json"
    output:
        enrichment=OUTPUT_DIR + "/enrichment/enrichment_results.json"
    params:
        organism=config.get("organism", "hsapiens"),
        padj_threshold=SETTINGS.get("enrichment", {}).get("enrichment_padj", 0.05),
        sources=SETTINGS.get("enrichment", {}).get("go_ontologies", ["GO:BP", "GO:MF", "GO:CC", "KEGG"]),
        job_id=JOB_ID
    log:
        OUTPUT_DIR + "/logs/enrichment/enrichment.log"
    threads: 1
    script:
        "../scripts/run_enrichment.py"
