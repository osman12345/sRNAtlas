"""
Novel miRNA Discovery Core Logic

Identify unannotated small RNAs with miRNA-like characteristics.
This module provides pure business logic for discovering novel miRNA candidates
from unaligned sequencing reads.
"""

import logging
import gzip
import subprocess
from pathlib import Path
from typing import Dict, List, Optional, Tuple
from collections import defaultdict

import numpy as np
import pandas as pd
from Bio import SeqIO

logger = logging.getLogger(__name__)


def run_novel_discovery(
    input_files: List[str],
    reference_genome: Optional[str] = None,
    min_reads: int = 10,
    min_length: int = 18,
    max_length: int = 25,
    output_dir: Optional[Path] = None,
) -> Dict:
    """
    Run the novel miRNA discovery pipeline on unaligned reads.

    This function identifies potential novel miRNA candidates by:
    1. Reading sequences from input FASTQ files
    2. Filtering by length and read abundance
    3. Clustering similar sequences
    4. Optionally predicting hairpin structures
    5. Scoring candidates based on miRNA characteristics

    Args:
        input_files: List of FASTQ file paths (can be gzipped)
        reference_genome: Optional path to reference genome FASTA for structure prediction
        min_reads: Minimum read count threshold for candidate inclusion (default: 10)
        min_length: Minimum sequence length in nucleotides (default: 18)
        max_length: Maximum sequence length in nucleotides (default: 25)
        output_dir: Optional output directory for intermediate files

    Returns:
        Dictionary containing:
            - 'candidates': List of Dict with discovered miRNA candidates
            - 'stats': Dict with summary statistics
            - 'sequences': Dict mapping sequence to metadata
            - 'clusters': Optional list of sequence clusters

    Raises:
        IOError: If input files cannot be read
        ValueError: If invalid parameter ranges provided
    """
    if min_length > max_length:
        raise ValueError(f"min_length ({min_length}) cannot exceed max_length ({max_length})")

    if min_reads < 1:
        raise ValueError(f"min_reads must be >= 1, got {min_reads}")

    logger.info(
        f"Starting novel miRNA discovery on {len(input_files)} file(s) "
        f"(length: {min_length}-{max_length} nt, min_reads: {min_reads})"
    )

    # Step 1: Collect and count unique sequences
    seq_counts = _count_sequences_from_fastq(input_files, min_length, max_length)
    logger.info(f"Collected {len(seq_counts)} unique sequences after length filtering")

    # Step 2: Cluster similar sequences
    clusters = cluster_sequences(seq_counts, min_count=min_reads, similarity_threshold=0.9)
    logger.info(f"Identified {len(clusters)} sequence clusters")

    # Step 3: Generate candidates from clusters
    candidates = []
    for cluster in clusters:
        candidate = {
            "sequence": cluster["representative"],
            "length": len(cluster["representative"]),
            "count": cluster["total_count"],
            "cluster_members": len(cluster["members"]),
            "first_nt": cluster["representative"][0],
            "u_bias": cluster["representative"][0] in ["T", "U"],
            "gc_content": _calculate_gc_content(cluster["representative"]),
            "score": 0.0,
        }
        candidates.append(candidate)

    logger.info(f"Generated {len(candidates)} initial candidates")

    # Step 4: Optional hairpin structure prediction
    if reference_genome and output_dir:
        logger.info("Predicting hairpin structures for candidates")
        for candidate in candidates:
            structure_info = predict_hairpin_structure(candidate["sequence"])
            if structure_info:
                candidate["hairpin_score"] = structure_info.get("hairpin_score", 0.0)
                candidate["mfe"] = structure_info.get("mfe")
                candidate["structure"] = structure_info.get("structure")

    # Step 5: Filter and score candidates
    candidates = filter_novel_candidates(
        candidates,
        min_reads=min_reads,
        require_hairpin=bool(reference_genome),
    )

    # Step 6: Score candidates
    candidates = _score_candidates(candidates)
    candidates.sort(key=lambda x: x["score"], reverse=True)

    logger.info(f"Final candidate count: {len(candidates)}")

    results = {
        "candidates": candidates[:100],  # Top 100 candidates
        "stats": {
            "total_unique": len(seq_counts),
            "passed_filters": len(candidates),
            "with_u_bias": sum(1 for c in candidates if c["u_bias"]),
            "avg_reads": np.mean([c["count"] for c in candidates]) if candidates else 0,
        },
        "sequences": seq_counts,
        "clusters": clusters,
    }

    logger.info("Novel miRNA discovery completed successfully")
    return results


def _count_sequences_from_fastq(
    input_files: List[str], min_length: int, max_length: int
) -> Dict[str, int]:
    """
    Read FASTQ files and count unique sequences within length range.

    Args:
        input_files: List of FASTQ file paths
        min_length: Minimum sequence length
        max_length: Maximum sequence length

    Returns:
        Dictionary mapping sequence to count
    """
    seq_counts = defaultdict(int)

    for file_path in input_files:
        if not Path(file_path).exists():
            logger.warning(f"Input file not found: {file_path}")
            continue

        try:
            # Determine if file is gzipped
            opener = gzip.open if str(file_path).endswith(".gz") else open
            mode = "rt" if str(file_path).endswith(".gz") else "r"

            with opener(file_path, mode) as f:
                line_num = 0
                for line in f:
                    line_num += 1
                    # FASTQ format: every 4 lines, sequence is on line 2 (line_num % 4 == 2)
                    if line_num % 4 == 2:
                        seq = line.strip().upper()
                        # Filter by length
                        if min_length <= len(seq) <= max_length:
                            # Filter out sequences with N's
                            if "N" not in seq:
                                seq_counts[seq] += 1

            logger.debug(f"Processed {line_num // 4} reads from {Path(file_path).name}")

        except Exception as e:
            logger.error(f"Error reading {file_path}: {e}")

    return dict(seq_counts)


def cluster_sequences(
    sequences: Dict[str, int],
    min_count: int = 5,
    similarity_threshold: float = 0.9,
) -> List[Dict]:
    """
    Cluster similar sequences together using sequence similarity.

    This function groups sequences based on Hamming distance, returning
    representative sequences with aggregated counts.

    Args:
        sequences: Dictionary mapping sequence to read count
        min_count: Minimum count threshold for cluster inclusion
        similarity_threshold: Fraction of identical positions for clustering (0.0-1.0)

    Returns:
        List of cluster dictionaries, each containing:
            - 'representative': Representative sequence of cluster
            - 'members': List of similar sequences
            - 'total_count': Summed read count for cluster
            - 'similarity_scores': Dict of member -> similarity score
    """
    if not sequences:
        logger.warning("No sequences provided for clustering")
        return []

    if not 0.0 <= similarity_threshold <= 1.0:
        raise ValueError(f"similarity_threshold must be 0.0-1.0, got {similarity_threshold}")

    # Filter by minimum count
    filtered = {seq: count for seq, count in sequences.items() if count >= min_count}
    logger.info(f"Clustering {len(filtered)} sequences (min_count={min_count})")

    # Sort by count (descending) to use most abundant as representatives
    sorted_seqs = sorted(filtered.items(), key=lambda x: x[1], reverse=True)

    clusters = []
    used = set()

    for representative, rep_count in sorted_seqs:
        if representative in used:
            continue

        cluster_members = {representative: 1.0}  # similarity score
        cluster_count = rep_count
        used.add(representative)

        # Find similar sequences
        for candidate, cand_count in sorted_seqs:
            if candidate in used:
                continue

            # Skip if different length (can't cluster effectively)
            if len(candidate) != len(representative):
                continue

            # Calculate similarity
            similarity = _sequence_similarity(representative, candidate)

            if similarity >= similarity_threshold:
                cluster_members[candidate] = similarity
                cluster_count += cand_count
                used.add(candidate)

        clusters.append(
            {
                "representative": representative,
                "members": list(cluster_members.keys()),
                "similarity_scores": cluster_members,
                "total_count": cluster_count,
            }
        )

    logger.info(f"Generated {len(clusters)} clusters from {len(filtered)} sequences")
    return clusters


def _sequence_similarity(seq1: str, seq2: str) -> float:
    """
    Calculate sequence similarity as fraction of matching positions.

    Uses Hamming distance normalized by sequence length.

    Args:
        seq1: First sequence
        seq2: Second sequence

    Returns:
        Similarity score (0.0-1.0), or 0.0 if sequences different length
    """
    if len(seq1) != len(seq2):
        return 0.0

    matches = sum(1 for a, b in zip(seq1, seq2) if a == b)
    return matches / len(seq1)


def predict_hairpin_structure(sequence: str) -> Optional[Dict]:
    """
    Predict secondary structure and check for hairpin characteristics.

    If RNAfold from ViennaRNA is available, predicts structure and
    extracts folding free energy (MFE) and structure notation.

    Args:
        sequence: RNA sequence string

    Returns:
        Dictionary with:
            - 'structure': Dot-bracket notation structure
            - 'mfe': Minimum free energy (kcal/mol)
            - 'hairpin_score': Score for hairpin likelihood (0.0-1.0)
        Or None if RNAfold unavailable or prediction fails
    """
    # Check if RNAfold is available
    try:
        result = subprocess.run(
            ["RNAfold", "--version"],
            capture_output=True,
            text=True,
            timeout=5,
        )
        rnafold_available = result.returncode == 0
    except (FileNotFoundError, subprocess.TimeoutExpired):
        rnafold_available = False

    if not rnafold_available:
        logger.debug("RNAfold not available - skipping hairpin prediction")
        return None

    try:
        # Run RNAfold
        result = subprocess.run(
            ["RNAfold", "--noPS"],
            input=sequence,
            capture_output=True,
            text=True,
            timeout=30,
        )

        if result.returncode != 0:
            logger.warning(f"RNAfold failed for sequence {sequence[:20]}...")
            return None

        # Parse output: second line contains structure and MFE
        lines = result.stdout.strip().split("\n")
        if len(lines) < 2:
            return None

        structure_line = lines[1]
        # Format: "(((...))). (-25.3)"
        parts = structure_line.rsplit("(", 1)
        if len(parts) != 2:
            return None

        structure = parts[0].strip()
        mfe_str = parts[1].strip().rstrip(")")

        try:
            mfe = float(mfe_str)
        except ValueError:
            return None

        # Calculate hairpin score: more negative MFE = more stable
        # Normalize to 0-1 range (assume -50 to 0 kcal/mol range)
        hairpin_score = max(0.0, min(1.0, (mfe + 50) / 50))

        # Check structure for typical hairpin pattern (interior loop/bulge)
        has_hairpin_pattern = _check_hairpin_pattern(structure)

        return {
            "structure": structure,
            "mfe": mfe,
            "hairpin_score": hairpin_score if has_hairpin_pattern else hairpin_score * 0.5,
        }

    except subprocess.TimeoutExpired:
        logger.warning(f"RNAfold timeout for sequence {sequence[:20]}...")
        return None
    except Exception as e:
        logger.error(f"RNAfold error: {e}")
        return None


def _check_hairpin_pattern(structure: str) -> bool:
    """
    Check if structure contains typical hairpin pattern.

    A hairpin should have: opening parens, then unpaired region, then closing parens.

    Args:
        structure: Dot-bracket notation

    Returns:
        True if hairpin pattern detected
    """
    # Look for pattern: at least one opening paren, some dots/unpaired, closing paren
    opened = False
    seen_unpaired = False

    for char in structure:
        if char == "(":
            opened = True
        elif char == ".":
            if opened:
                seen_unpaired = True
        elif char == ")":
            if seen_unpaired and opened:
                return True

    return False


def filter_novel_candidates(
    candidates: List[Dict],
    min_reads: int = 10,
    require_hairpin: bool = False,
) -> List[Dict]:
    """
    Apply filters to narrow down novel miRNA candidates.

    Filters candidates based on:
    - Minimum read count
    - Optional hairpin structure requirement
    - Sequence quality (no ambiguous bases)

    Args:
        candidates: List of candidate dictionaries
        min_reads: Minimum read count for inclusion
        require_hairpin: If True, require hairpin_score > 0.5

    Returns:
        Filtered list of candidates
    """
    logger.info(f"Filtering {len(candidates)} candidates")
    filtered = []

    for candidate in candidates:
        # Check minimum reads
        if candidate.get("count", 0) < min_reads:
            continue

        # Check hairpin requirement
        if require_hairpin:
            hairpin_score = candidate.get("hairpin_score", 0.0)
            if hairpin_score < 0.5:
                continue

        # Ensure no ambiguous bases in representative sequence
        seq = candidate.get("sequence", "")
        if any(base not in "ACGTU" for base in seq):
            continue

        filtered.append(candidate)

    logger.info(f"After filtering: {len(filtered)} candidates")
    return filtered


def _score_candidates(candidates: List[Dict]) -> List[Dict]:
    """
    Calculate composite score for each candidate.

    Scoring considers:
    - Read abundance (normalized)
    - 5' U/T bias (strong indicator of miRNAs)
    - GC content (30-70% is typical)
    - Hairpin structure (if available)

    Args:
        candidates: List of candidate dictionaries

    Returns:
        Candidates with updated 'score' field
    """
    if not candidates:
        return candidates

    # Normalize read counts
    max_count = max(c.get("count", 1) for c in candidates)

    for candidate in candidates:
        score = 0.0

        # Read abundance score (0.0-0.4)
        count_score = min(candidate.get("count", 1) / max_count, 1.0) * 0.4
        score += count_score

        # 5' U/T bias (0.0-0.3)
        if candidate.get("u_bias", False):
            score += 0.3

        # GC content (0.0-0.2) - optimal around 40-50%
        gc = candidate.get("gc_content", 50.0)
        gc_score = 1.0 - abs(gc - 45.0) / 50.0  # Peak at 45%
        score += max(0.0, gc_score * 0.2)

        # Hairpin structure (0.0-0.1)
        if "hairpin_score" in candidate:
            hairpin = min(candidate["hairpin_score"], 1.0)
            score += hairpin * 0.1

        candidate["score"] = score

    return candidates


def _calculate_gc_content(sequence: str) -> float:
    """
    Calculate GC content as percentage.

    Args:
        sequence: DNA/RNA sequence

    Returns:
        GC percentage (0-100)
    """
    if not sequence:
        return 0.0

    gc_count = sequence.count("G") + sequence.count("C")
    return (gc_count / len(sequence)) * 100.0
