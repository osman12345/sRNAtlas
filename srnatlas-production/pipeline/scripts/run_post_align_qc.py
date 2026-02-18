"""
Snakemake wrapper script for post-alignment QC.

Performs QC analysis on aligned BAM files including flagstat, basic statistics,
and RNA type distribution analysis.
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

from core.post_align_qc import (
    analyze_bam_basic,
    get_flagstat,
    analyze_rna_type_distribution
)

try:
    # Get inputs and parameters
    bam_file = Path(snakemake.input.bam)
    output_json = Path(snakemake.output.qc_json)
    sample_name = snakemake.params.sample_name

    # Get optional annotation file if provided
    annotation_file = None
    if hasattr(snakemake.input, 'annotation') and snakemake.input.annotation:
        annotation_file = Path(snakemake.input.annotation)

    logger.info(f"Starting post-alignment QC for sample: {sample_name}")
    logger.info(f"Input BAM: {bam_file}")

    # Create output directory
    output_json.parent.mkdir(parents=True, exist_ok=True)

    qc_results = {'sample': sample_name}

    # Run basic BAM analysis
    logger.info("Running basic BAM analysis...")
    basic_stats = analyze_bam_basic(bam_file)
    qc_results['basic_stats'] = basic_stats

    # Run flagstat
    logger.info("Running samtools flagstat...")
    flagstat_results = get_flagstat(bam_file)
    qc_results['flagstat'] = flagstat_results

    # Run RNA type distribution if annotation is available
    if annotation_file and annotation_file.exists():
        logger.info("Analyzing RNA type distribution...")
        rna_type_dist = analyze_rna_type_distribution(bam_file, annotation_file)
        qc_results['rna_type_distribution'] = rna_type_dist
    else:
        logger.info("Skipping RNA type distribution (no annotation file provided)")
        qc_results['rna_type_distribution'] = {'status': 'skipped', 'reason': 'No annotation file'}

    # Save results as JSON
    logger.info(f"Saving post-alignment QC results to {output_json}")
    with open(output_json, 'w') as f:
        json.dump(qc_results, f, indent=2, default=str)

    logger.info(f"Post-alignment QC completed successfully for {sample_name}")

except Exception as e:
    logger.error(f"Post-alignment QC failed: {e}", exc_info=True)
    raise
