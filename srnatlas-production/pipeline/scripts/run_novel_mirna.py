"""
Snakemake wrapper script for novel miRNA discovery.

Uses the plugin-based backend system to select the best available discovery
tool based on organism type (miRDeep2 for animals, miRDeep-P2 for plants,
ShortStack as universal, builtin heuristic as fallback).

Output:
  - novel_mirnas.json: Standardized discovery results with candidates
  - Per-candidate details: score, mature/star/precursor sequences, genomic
    coordinates, supporting read counts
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

from core.novel_mirna_plugins import (
    discover_novel_mirnas,
    get_available_backends,
    get_discovery_backend,
)

try:
    # ── Parse inputs ───────────────────────────────────────────────
    unaligned_fastq_files = [Path(f) for f in snakemake.input.unaligned_fastq]
    output_json = Path(snakemake.output.novel_mirnas)

    # ── Parameters ─────────────────────────────────────────────────
    organism = snakemake.params.get("organism", "")
    preferred_backend = snakemake.params.get("novel_mirna_backend", "")
    genome_fasta = snakemake.params.get("genome_fasta", "")
    genome_index = snakemake.params.get("genome_index", "")
    known_mirnas_fasta = snakemake.params.get("known_mirnas_fasta", "")
    min_read_count = int(snakemake.params.get("min_read_count", 10))
    threads = int(snakemake.params.get("threads", 4))
    sample_name = snakemake.params.get("sample_name", "unknown")

    # Legacy parameters (still supported, passed as kwargs)
    min_cluster_size = snakemake.params.get("min_cluster_size", 5)
    similarity_threshold = snakemake.params.get("similarity_threshold", 0.8)

    output_json.parent.mkdir(parents=True, exist_ok=True)

    logger.info(f"Starting novel miRNA discovery for sample: {sample_name}")
    logger.info(f"Input unaligned FASTQ files: {len(unaligned_fastq_files)}")
    for fq in unaligned_fastq_files:
        logger.info(f"  - {fq} (exists={fq.exists()})")
    logger.info(f"Organism: {organism}")
    logger.info(f"Preferred backend: {preferred_backend or 'auto'}")

    # ── Log available backends ─────────────────────────────────────
    backends = get_available_backends()
    for key, info in backends.items():
        logger.info(
            f"  Backend '{key}' ({info['name']}): "
            f"available={info['available']}, "
            f"organisms={info['supported_organisms']}"
        )

    # ── Check input files ──────────────────────────────────────────
    missing_files = [f for f in unaligned_fastq_files if not f.exists()]
    if missing_files:
        logger.warning(f"Some input files not found: {missing_files}")
        # Filter to only existing files
        unaligned_fastq_files = [f for f in unaligned_fastq_files if f.exists()]

    if not unaligned_fastq_files:
        logger.error("No valid input FASTQ files found")
        novel_output = {
            "status": "error",
            "message": "No valid input FASTQ files found",
            "sample": sample_name,
            "backend": "none",
        }
    else:
        # ── Resolve genome paths ───────────────────────────────────
        genome_path = Path(genome_fasta) if genome_fasta else None
        index_path = Path(genome_index) if genome_index else None
        known_path = Path(known_mirnas_fasta) if known_mirnas_fasta else None

        if genome_path and not genome_path.exists():
            logger.warning(f"Genome FASTA not found: {genome_path}")
            genome_path = None

        if index_path and not index_path.exists():
            logger.warning(f"Genome index not found: {index_path}")
            index_path = None

        if known_path and not known_path.exists():
            logger.warning(f"Known miRNAs FASTA not found: {known_path}")
            known_path = None

        # ── Select backend and log choice ──────────────────────────
        selected_backend = get_discovery_backend(organism, preferred_backend)
        logger.info(f"Selected backend: {selected_backend.name}")

        # ── Run discovery ──────────────────────────────────────────
        logger.info("Running novel miRNA discovery...")
        discovery_result = discover_novel_mirnas(
            unaligned_fastq=unaligned_fastq_files,
            genome_fasta=genome_path or Path("/dev/null"),
            organism=organism,
            preferred_backend=preferred_backend,
            genome_index=index_path,
            known_mirnas_fasta=known_path,
            output_dir=output_json.parent / f"{sample_name}_novel_mirna_workdir",
            threads=threads,
            min_reads=min_read_count,
            # Pass legacy params as kwargs for builtin backend
            min_length=18,
            max_length=25,
        )

        candidates = discovery_result.candidates
        logger.info(
            f"Discovery complete: {len(candidates)} candidates "
            f"(backend={discovery_result.backend_name}, "
            f"status={discovery_result.status})"
        )

        if discovery_result.status == "error":
            logger.warning(f"Discovery error: {discovery_result.error_message}")

        # ── Build output ───────────────────────────────────────────
        novel_output = {
            "status": discovery_result.status,
            "sample": sample_name,
            "backend": discovery_result.backend_name,
            "parameters": {
                "organism": organism,
                "preferred_backend": preferred_backend,
                "min_read_count": min_read_count,
                "genome_fasta": str(genome_fasta) if genome_fasta else None,
                "known_mirnas_fasta": str(known_mirnas_fasta) if known_mirnas_fasta else None,
            },
            "results": {
                "total_candidates": len(candidates),
                "candidates": [c.to_dict() for c in candidates[:500]],
            },
            "stats": discovery_result.stats,
        }

        if discovery_result.error_message:
            novel_output["warning"] = discovery_result.error_message

        if discovery_result.output_files:
            novel_output["output_files"] = discovery_result.output_files

    # ── Save results as JSON ───────────────────────────────────────
    logger.info(f"Saving novel miRNA results to {output_json}")
    with open(output_json, "w") as f:
        json.dump(novel_output, f, indent=2, default=str)

    logger.info("Novel miRNA discovery completed")

except Exception as e:
    logger.error(f"Novel miRNA discovery failed: {e}", exc_info=True)
    raise
