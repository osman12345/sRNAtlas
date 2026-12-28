"""
Snakemake wrapper script for miRNA target prediction.

Predicts mRNA targets for significant miRNAs using target prediction algorithms.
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

from core.targets import predict_targets_local, load_mirna_from_de_results

try:
    # Get inputs and parameters
    de_results_path = Path(snakemake.input.de_results)
    fasta_file = Path(snakemake.input.fasta)
    output_json = Path(snakemake.output.targets)

    # Get target prediction parameters
    algorithm = snakemake.params.get('algorithm', 'miranda')
    energy_threshold = snakemake.params.get('energy_threshold', -20)
    score_threshold = snakemake.params.get('score_threshold', 140)

    logger.info(f"Starting miRNA target prediction")
    logger.info(f"DE results: {de_results_path}")
    logger.info(f"mRNA FASTA: {fasta_file}")
    logger.info(f"Algorithm: {algorithm}")

    # Create output directory
    output_json.parent.mkdir(parents=True, exist_ok=True)

    # Load DE results and extract miRNA sequences
    logger.info("Loading DE results and extracting significant miRNAs...")
    with open(de_results_path, 'r') as f:
        de_results = json.load(f)

    sig_genes = de_results.get('significant_genes', [])
    if isinstance(sig_genes, dict):
        sig_genes = sig_genes.get('genes', [])

    logger.info(f"Found {len(sig_genes)} significant miRNAs")

    if not sig_genes:
        logger.warning("No significant miRNAs found for target prediction")
        target_output = {
            'status': 'no_mirnas',
            'message': 'No significant miRNAs found',
            'sample': snakemake.params.get('sample_name', 'unknown')
        }
    else:
        # Predict targets
        logger.info(f"Running target prediction ({algorithm})...")
        targets_result = predict_targets_local(
            mirna_sequences=sig_genes,
            mrna_file=fasta_file,
            algorithm=algorithm,
            energy_threshold=energy_threshold,
            score_threshold=score_threshold
        )

        if targets_result.get('status') != 'success':
            logger.warning(f"Target prediction had issues: {targets_result.get('error', 'Unknown error')}")

        target_predictions = targets_result.get('targets', [])
        logger.info(f"Found {len(target_predictions)} target predictions")

        target_output = {
            'status': targets_result.get('status', 'success'),
            'sample': snakemake.params.get('sample_name', 'unknown'),
            'parameters': {
                'algorithm': algorithm,
                'energy_threshold': energy_threshold,
                'score_threshold': score_threshold,
                'input_mirnas': len(sig_genes)
            },
            'results': {
                'total_predictions': len(target_predictions),
                'predictions': target_predictions[:1000]  # Top 1000 predictions
            }
        }

        if targets_result.get('error'):
            target_output['warning'] = targets_result['error']

    # Save results as JSON
    logger.info(f"Saving target predictions to {output_json}")
    with open(output_json, 'w') as f:
        json.dump(target_output, f, indent=2, default=str)

    logger.info("miRNA target prediction completed")

except Exception as e:
    logger.error(f"Target prediction failed: {e}", exc_info=True)
    raise
