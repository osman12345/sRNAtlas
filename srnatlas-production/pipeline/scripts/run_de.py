"""
Snakemake wrapper script for differential expression (DE) analysis.

Performs DESeq2 analysis on count matrix using pydeseq2.
Identifies significant genes and applies FDR correction.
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

import pandas as pd
from core.differential import (
    run_pydeseq2_analysis,
    apply_global_fdr,
    extract_significant_genes
)

try:
    # Get inputs and parameters
    count_matrix_path = Path(snakemake.input.count_matrix)
    metadata_path = Path(snakemake.input.metadata)
    output_json = Path(snakemake.output.de_results)

    # Get DE parameters
    fdr_threshold = snakemake.params.get('fdr_threshold', 0.05)
    log2fc_threshold = snakemake.params.get('log2fc_threshold', 1.0)
    design_formula = snakemake.params.get('design_formula', '~ condition')

    logger.info(f"Starting differential expression analysis")
    logger.info(f"Count matrix: {count_matrix_path}")
    logger.info(f"Metadata: {metadata_path}")

    # Create output directory
    output_json.parent.mkdir(parents=True, exist_ok=True)

    # Load count matrix
    logger.info("Loading count matrix...")
    count_matrix = pd.read_csv(count_matrix_path, index_col=0)
    logger.info(f"Count matrix shape: {count_matrix.shape}")

    # Load metadata
    logger.info("Loading metadata...")
    metadata = pd.read_csv(metadata_path, index_col=0)
    logger.info(f"Metadata shape: {metadata.shape}")

    # Run DESeq2 analysis
    logger.info(f"Running DESeq2 analysis with design: {design_formula}")
    de_result = run_pydeseq2_analysis(
        count_matrix=count_matrix,
        metadata=metadata,
        design_formula=design_formula
    )

    # Check if analysis succeeded
    if de_result.get('status') != 'success':
        raise RuntimeError(f"DESeq2 analysis failed: {de_result.get('error', 'Unknown error')}")

    # Apply global FDR correction
    logger.info(f"Applying global FDR correction (threshold={fdr_threshold})...")
    fdr_result = apply_global_fdr(
        de_result.get('results', pd.DataFrame()),
        fdr_threshold=fdr_threshold
    )

    de_result['fdr_results'] = fdr_result

    # Extract significant genes
    logger.info(f"Extracting significant genes (log2FC threshold={log2fc_threshold})...")
    sig_genes = extract_significant_genes(
        de_result.get('results', pd.DataFrame()),
        fdr_threshold=fdr_threshold,
        log2fc_threshold=log2fc_threshold
    )

    de_result['significant_genes'] = {
        'count': len(sig_genes),
        'genes': sig_genes
    }

    logger.info(f"Found {len(sig_genes)} significant genes")

    # Convert DataFrames to JSON-compatible format
    de_output = {
        'status': de_result.get('status'),
        'sample': snakemake.params.get('sample_name', 'unknown'),
        'parameters': {
            'design_formula': design_formula,
            'fdr_threshold': fdr_threshold,
            'log2fc_threshold': log2fc_threshold
        },
        'summary': {
            'total_features': int(count_matrix.shape[0]),
            'significant_genes': de_result['significant_genes']['count']
        },
        'significant_genes': de_result['significant_genes']['genes']
    }

    # Add results summary if available
    if 'results' in de_result and not de_result['results'].empty:
        results_df = de_result['results']
        de_output['results_summary'] = {
            'total_genes_tested': len(results_df),
            'upregulated': int((results_df['log2FoldChange'] > log2fc_threshold).sum()),
            'downregulated': int((results_df['log2FoldChange'] < -log2fc_threshold).sum())
        }

    # Save results as JSON
    logger.info(f"Saving DE results to {output_json}")
    with open(output_json, 'w') as f:
        json.dump(de_output, f, indent=2, default=str)

    logger.info("Differential expression analysis completed successfully")

except Exception as e:
    logger.error(f"DE analysis failed: {e}", exc_info=True)
    raise
