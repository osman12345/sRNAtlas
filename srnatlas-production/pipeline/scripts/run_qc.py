"""
Snakemake wrapper script for Quality Control (QC) analysis.

Runs basic FASTQ analysis, size distribution analysis, and contamination detection.
Generates QC metrics and statistics for initial quality assessment.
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

from core.qc import (
    analyze_fastq_basic,
    analyze_size_distribution,
    analyze_fastq_contamination
)

try:
    # Get input and parameters
    fastq = Path(snakemake.input.fastq)
    max_reads = snakemake.params.max_reads
    sample_name = snakemake.params.sample_name

    logger.info(f"Starting QC analysis for sample: {sample_name}")
    logger.info(f"Input file: {fastq}")

    # Create output directory
    output_path = Path(snakemake.output.qc_json)
    output_path.parent.mkdir(parents=True, exist_ok=True)

    qc_results = {'sample': sample_name}

    # Run basic FASTQ analysis
    logger.info("Running basic FASTQ analysis...")
    basic_results = analyze_fastq_basic(fastq, max_reads=max_reads)
    qc_results['basic_stats'] = basic_results

    # Run size distribution analysis if basic analysis succeeded
    if basic_results.get('status') == 'success' and 'lengths' in basic_results:
        logger.info("Analyzing size distribution...")
        size_dist = analyze_size_distribution(basic_results['lengths'])
        qc_results['size_distribution'] = size_dist
    else:
        logger.warning("Skipping size distribution due to basic stats failure")

    # Run contamination detection
    logger.info("Checking for contamination...")
    contam = analyze_fastq_contamination(fastq, max_reads=max_reads)
    qc_results['contamination'] = contam

    # Save results as JSON
    logger.info(f"Saving QC results to {output_path}")
    with open(output_path, 'w') as f:
        json.dump(qc_results, f, indent=2, default=str)

    logger.info(f"QC completed successfully for {sample_name}")

except Exception as e:
    logger.error(f"QC analysis failed: {e}", exc_info=True)
    raise
