"""
Snakemake wrapper script for report generation.

Aggregates all analysis results from previous pipeline steps and generates
comprehensive HTML report and summary JSON.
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

from core.reports import generate_summary_stats, generate_html_report

try:
    # Get inputs and parameters
    qc_results_path = Path(snakemake.input.qc_results)
    trimming_stats_path = Path(snakemake.input.trimming_stats)
    alignment_stats_path = Path(snakemake.input.alignment_stats)
    post_align_qc_path = Path(snakemake.input.post_align_qc)
    counting_summary_path = Path(snakemake.input.counting_summary)

    # Optional inputs
    de_results_path = Path(snakemake.input.de_results) if hasattr(snakemake.input, 'de_results') else None
    enrichment_results_path = Path(snakemake.input.enrichment_results) if hasattr(snakemake.input, 'enrichment_results') else None
    targets_path = Path(snakemake.input.targets) if hasattr(snakemake.input, 'targets') else None
    isomirs_path = Path(snakemake.input.isomirs) if hasattr(snakemake.input, 'isomirs') else None
    novel_mirnas_path = Path(snakemake.input.novel_mirnas) if hasattr(snakemake.input, 'novel_mirnas') else None

    output_html = Path(snakemake.output.report_html)
    output_json = Path(snakemake.output.summary_json)

    logger.info(f"Starting report generation")
    logger.info(f"Output HTML: {output_html}")
    logger.info(f"Output JSON: {output_json}")

    # Create output directory
    output_html.parent.mkdir(parents=True, exist_ok=True)
    output_json.parent.mkdir(parents=True, exist_ok=True)

    # Aggregate all results
    logger.info("Aggregating analysis results...")
    all_results = {}

    # Load QC results
    try:
        with open(qc_results_path, 'r') as f:
            all_results['qc'] = json.load(f)
            logger.info("Loaded QC results")
    except Exception as e:
        logger.warning(f"Failed to load QC results: {e}")
        all_results['qc'] = {'status': 'error', 'error': str(e)}

    # Load trimming stats
    try:
        with open(trimming_stats_path, 'r') as f:
            all_results['trimming'] = json.load(f)
            logger.info("Loaded trimming stats")
    except Exception as e:
        logger.warning(f"Failed to load trimming stats: {e}")
        all_results['trimming'] = {'status': 'error', 'error': str(e)}

    # Load alignment stats
    try:
        with open(alignment_stats_path, 'r') as f:
            all_results['alignment'] = json.load(f)
            logger.info("Loaded alignment stats")
    except Exception as e:
        logger.warning(f"Failed to load alignment stats: {e}")
        all_results['alignment'] = {'status': 'error', 'error': str(e)}

    # Load post-align QC
    try:
        with open(post_align_qc_path, 'r') as f:
            all_results['post_align_qc'] = json.load(f)
            logger.info("Loaded post-alignment QC")
    except Exception as e:
        logger.warning(f"Failed to load post-alignment QC: {e}")
        all_results['post_align_qc'] = {'status': 'error', 'error': str(e)}

    # Load counting summary
    try:
        with open(counting_summary_path, 'r') as f:
            all_results['counting'] = json.load(f)
            logger.info("Loaded counting summary")
    except Exception as e:
        logger.warning(f"Failed to load counting summary: {e}")
        all_results['counting'] = {'status': 'error', 'error': str(e)}

    # Load optional results
    if de_results_path and de_results_path.exists():
        try:
            with open(de_results_path, 'r') as f:
                all_results['differential_expression'] = json.load(f)
                logger.info("Loaded DE results")
        except Exception as e:
            logger.warning(f"Failed to load DE results: {e}")

    if enrichment_results_path and enrichment_results_path.exists():
        try:
            with open(enrichment_results_path, 'r') as f:
                all_results['enrichment'] = json.load(f)
                logger.info("Loaded enrichment results")
        except Exception as e:
            logger.warning(f"Failed to load enrichment results: {e}")

    if targets_path and targets_path.exists():
        try:
            with open(targets_path, 'r') as f:
                all_results['targets'] = json.load(f)
                logger.info("Loaded target prediction results")
        except Exception as e:
            logger.warning(f"Failed to load target results: {e}")

    if isomirs_path and isomirs_path.exists():
        try:
            with open(isomirs_path, 'r') as f:
                all_results['isomirs'] = json.load(f)
                logger.info("Loaded isomiR results")
        except Exception as e:
            logger.warning(f"Failed to load isomiR results: {e}")

    if novel_mirnas_path and novel_mirnas_path.exists():
        try:
            with open(novel_mirnas_path, 'r') as f:
                all_results['novel_mirnas'] = json.load(f)
                logger.info("Loaded novel miRNA results")
        except Exception as e:
            logger.warning(f"Failed to load novel miRNA results: {e}")

    # Generate summary statistics
    logger.info("Generating summary statistics...")
    summary_stats = generate_summary_stats(all_results)

    # Save summary JSON
    logger.info(f"Saving summary JSON to {output_json}")
    with open(output_json, 'w') as f:
        json.dump(summary_stats, f, indent=2, default=str)

    # Generate HTML report
    logger.info(f"Generating HTML report...")
    html_result = generate_html_report(
        results=all_results,
        output_file=output_html
    )

    if html_result.get('status') == 'success':
        logger.info(f"HTML report saved to {output_html}")
    else:
        logger.warning(f"HTML report generation had issues: {html_result.get('error')}")

    # Verify output files
    if output_html.exists():
        logger.info(f"Report file size: {output_html.stat().st_size} bytes")
    else:
        logger.warning(f"Report file not found: {output_html}")

    if output_json.exists():
        logger.info(f"Summary file size: {output_json.stat().st_size} bytes")
    else:
        logger.warning(f"Summary file not found: {output_json}")

    logger.info("Report generation completed successfully")

except Exception as e:
    logger.error(f"Report generation failed: {e}", exc_info=True)
    raise
