"""
Snakemake wrapper script for isomiR detection and analysis.

Detects isomiR variants in BAM files and performs differential isomiR analysis.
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

from core.isomirs import detect_isomirs, analyze_differential_isomirs

try:
    # Get inputs and parameters
    bam_files = [Path(f) for f in snakemake.input.bams]
    reference_file = Path(snakemake.input.mirna_reference)
    output_json = Path(snakemake.output.isomirs)

    # Get isomiR parameters
    min_count = snakemake.params.get('min_count', 5)
    min_samples = snakemake.params.get('min_samples', 1)

    logger.info(f"Starting isomiR detection and analysis")
    logger.info(f"Input BAM files: {len(bam_files)}")
    logger.info(f"miRNA reference: {reference_file}")

    # Create output directory
    output_json.parent.mkdir(parents=True, exist_ok=True)

    isomirs_data = {
        'sample': snakemake.params.get('sample_name', 'unknown'),
        'parameters': {
            'min_count': min_count,
            'min_samples': min_samples
        },
        'results': []
    }

    # Process each BAM file
    for i, bam_file in enumerate(bam_files):
        logger.info(f"Processing BAM file {i+1}/{len(bam_files)}: {bam_file.name}")

        try:
            # Detect isomiRs in this BAM file
            isomirs_result = detect_isomirs(
                bam_file=bam_file,
                reference_file=reference_file,
                min_count=min_count
            )

            if isomirs_result.get('status') == 'success':
                isomirs_data['results'].append({
                    'sample': bam_file.stem,
                    'status': 'success',
                    'isomirs_detected': isomirs_result.get('isomirs', [])
                })
                logger.info(f"Found {len(isomirs_result.get('isomirs', []))} isomiRs in {bam_file.name}")
            else:
                logger.warning(f"isomiR detection failed for {bam_file.name}: {isomirs_result.get('error')}")
                isomirs_data['results'].append({
                    'sample': bam_file.stem,
                    'status': 'error',
                    'error': isomirs_result.get('error')
                })

        except Exception as e:
            logger.error(f"Error processing {bam_file.name}: {e}")
            isomirs_data['results'].append({
                'sample': bam_file.stem,
                'status': 'error',
                'error': str(e)
            })

    # Perform differential isomiR analysis if we have multiple samples
    if len(isomirs_data['results']) > 1:
        logger.info("Performing differential isomiR analysis...")

        try:
            # Collect all isomiRs from successful results
            all_isomirs = []
            for result in isomirs_data['results']:
                if result['status'] == 'success':
                    all_isomirs.extend(result.get('isomirs_detected', []))

            if all_isomirs:
                diff_analysis = analyze_differential_isomirs(
                    bam_files=bam_files,
                    reference_file=reference_file,
                    min_count=min_count,
                    min_samples=min_samples
                )

                if diff_analysis.get('status') == 'success':
                    isomirs_data['differential_analysis'] = diff_analysis.get('results', {})
                    logger.info("Differential isomiR analysis completed")
                else:
                    logger.warning(f"Differential analysis failed: {diff_analysis.get('error')}")
                    isomirs_data['differential_analysis'] = {
                        'status': 'error',
                        'error': diff_analysis.get('error')
                    }

        except Exception as e:
            logger.error(f"Error in differential isomiR analysis: {e}")
            isomirs_data['differential_analysis'] = {
                'status': 'error',
                'error': str(e)
            }

    # Save results as JSON
    logger.info(f"Saving isomiR results to {output_json}")
    with open(output_json, 'w') as f:
        json.dump(isomirs_data, f, indent=2, default=str)

    logger.info("isomiR detection and analysis completed")

except Exception as e:
    logger.error(f"isomiR analysis failed: {e}", exc_info=True)
    raise
