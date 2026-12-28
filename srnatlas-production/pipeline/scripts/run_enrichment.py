"""
Snakemake wrapper script for functional enrichment analysis.

Performs pathway and biological process enrichment analysis on significant genes
using g:Profiler.
"""

import sys
import json
import logging
from pathlib import Path

# Set up logging to the Snakemake log file
logging.basicConfig(
    filename=str(snakemake.log[0]),
    level=logging.INFO,
    format='%(asctime)s %(levelname)s %(message)s'
)
logger = logging.getLogger(__name__)

# Add parent directory to path to import core modules
sys.path.insert(0, str(Path(__file__).resolve().parents[2]))

from core.enrichment import run_gprofiler_enrichment, extract_target_genes

try:
    # Get inputs and parameters
    de_results_path = Path(snakemake.input.de_results)
    output_json = Path(snakemake.output.enrichment_results)

    # Get enrichment parameters
    organism = snakemake.params.get('organism', 'hsapiens')
    sources = snakemake.params.get('sources', ['GO:BP', 'GO:MF', 'GO:CC', 'KEGG'])
    fdr_threshold = snakemake.params.get('fdr_threshold', 0.05)

    logger.info(f"Starting enrichment analysis")
    logger.info(f"DE results: {de_results_path}")
    logger.info(f"Organism: {organism}")
    logger.info(f"Sources: {sources}")

    # Create output directory
    output_json.parent.mkdir(parents=True, exist_ok=True)

    # Load DE results
    logger.info("Loading DE results...")
    with open(de_results_path, 'r') as f:
        de_results = json.load(f)

    # Extract significant genes
    logger.info("Extracting significant genes from DE results...")
    sig_genes = de_results.get('significant_genes', [])

    if isinstance(sig_genes, dict):
        sig_genes = sig_genes.get('genes', [])

    logger.info(f"Found {len(sig_genes)} significant genes for enrichment")

    if not sig_genes:
        logger.warning("No significant genes found for enrichment analysis")
        enrichment_output = {
            'status': 'no_genes',
            'message': 'No significant genes found for enrichment',
            'sample': snakemake.params.get('sample_name', 'unknown')
        }
    else:
        # Run g:Profiler enrichment
        logger.info("Running g:Profiler enrichment analysis...")
        enrichment_result = run_gprofiler_enrichment(
            genes=sig_genes,
            organism=organism,
            sources=sources,
            fdr_threshold=fdr_threshold
        )

        # Check if enrichment succeeded
        if enrichment_result.get('status') != 'success':
            logger.warning(
                f"Enrichment analysis had issues: {enrichment_result.get('error', 'Unknown error')}"
            )

        # Extract target genes if enrichment succeeded
        enriched_terms = enrichment_result.get('results', [])
        logger.info(f"Found {len(enriched_terms)} significantly enriched terms")

        enrichment_output = {
            'status': enrichment_result.get('status', 'success'),
            'sample': snakemake.params.get('sample_name', 'unknown'),
            'parameters': {
                'organism': organism,
                'sources': sources,
                'fdr_threshold': fdr_threshold,
                'input_genes': len(sig_genes)
            },
            'results': {
                'enriched_terms': len(enriched_terms),
                'terms': enriched_terms[:100]  # Top 100 terms
            }
        }

        if enrichment_result.get('error'):
            enrichment_output['warning'] = enrichment_result['error']

    # Save results as JSON
    logger.info(f"Saving enrichment results to {output_json}")
    with open(output_json, 'w') as f:
        json.dump(enrichment_output, f, indent=2, default=str)

    logger.info("Enrichment analysis completed")

except Exception as e:
    logger.error(f"Enrichment analysis failed: {e}", exc_info=True)
    raise
