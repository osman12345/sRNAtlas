"""
Snakemake wrapper script for adapter trimming.

Uses Cutadapt to trim adapters and perform quality filtering on FASTQ files.
Outputs trimmed FASTQ file and trimming statistics.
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

from core.trimming import run_cutadapt

try:
    # Get inputs and parameters
    input_fastq = Path(snakemake.input.fastq)
    output_fastq = Path(snakemake.output.trimmed_fastq)
    stats_json = Path(snakemake.output.stats_json)
    sample_name = snakemake.params.sample_name

    # Get trimming parameters
    adapter_3 = snakemake.params.get('adapter_3', 'TGGAATTCTCGG')
    adapter_5 = snakemake.params.get('adapter_5', None)
    min_length = snakemake.params.get('min_length', 18)
    max_length = snakemake.params.get('max_length', 35)
    quality_cutoff = snakemake.params.get('quality_cutoff', 20)
    cores = snakemake.threads
    error_rate = snakemake.params.get('error_rate', 0.1)

    logger.info(f"Starting trimming for sample: {sample_name}")
    logger.info(f"Input: {input_fastq}")
    logger.info(f"Output: {output_fastq}")
    logger.info(f"Parameters: adapter_3={adapter_3}, min_length={min_length}, max_length={max_length}")

    # Create output directory
    output_fastq.parent.mkdir(parents=True, exist_ok=True)
    stats_json.parent.mkdir(parents=True, exist_ok=True)

    # Run trimming
    logger.info("Running Cutadapt...")
    trim_result = run_cutadapt(
        input_file=input_fastq,
        output_file=output_fastq,
        adapter_3=adapter_3,
        adapter_5=adapter_5,
        min_length=min_length,
        max_length=max_length,
        quality_cutoff=quality_cutoff,
        cores=cores,
        error_rate=error_rate
    )

    # Check if trimming was successful
    if trim_result.get('status') != 'success':
        raise RuntimeError(f"Trimming failed: {trim_result.get('error', 'Unknown error')}")

    # Save statistics as JSON
    logger.info(f"Saving trimming statistics to {stats_json}")
    with open(stats_json, 'w') as f:
        json.dump(trim_result, f, indent=2, default=str)

    logger.info(
        f"Trimming completed successfully for {sample_name}. "
        f"Reads written: {trim_result.get('reads_written', 0)}, "
        f"Pass rate: {trim_result.get('pass_rate', 0):.1f}%"
    )

except Exception as e:
    logger.error(f"Trimming failed: {e}", exc_info=True)
    raise
