"""
Pure business logic for isomiR analysis.

This module contains the core functions for detecting, classifying, and analyzing
miRNA isoforms (isomiRs) without any Streamlit dependencies.
"""

import logging
import re
from collections import defaultdict
from pathlib import Path
from typing import Dict, List, Optional, Tuple

import numpy as np
import pandas as pd

try:
    import pysam
    PYSAM_AVAILABLE = True
except ImportError:
    PYSAM_AVAILABLE = False

logger = logging.getLogger(__name__)


def detect_isomirs(
    bam_files: List[str],
    reference: str,
    min_count: int = 5
) -> Dict:
    """
    Identify isoform variants from BAM files.

    Reads aligned BAM files and identifies isomiR variants (sequence variants of
    canonical miRNAs) by comparing read sequences against the most abundant
    sequence per reference miRNA.

    Args:
        bam_files: List of paths to BAM files (aligned short reads).
        reference: Path to reference FASTA file or reference identifier.
        min_count: Minimum read count threshold for variant detection (default: 5).

    Returns:
        Dictionary with keys:
            - 'isomirs': List of dicts with keys:
                - 'mirna': Reference miRNA name
                - 'sequence': Variant sequence
                - 'length': Sequence length
                - 'count': Read count
                - 'canonical': Boolean, True if most abundant sequence
                - 'variant_type': Classification (canonical, 3p_variant, etc.)
                - 'relative_abundance': Percentage relative to canonical
            - 'stats': Dict with keys:
                - 'total_isomirs': Total variants detected
                - 'canonical': Count of canonical forms
                - 'variants': Count of non-canonical forms
                - 'mirnas_with_variants': Count of miRNAs with >1 variant
            - 'by_mirna': Dict mapping miRNA name to list of isomiRs
            - 'variant_counts': Dict mapping variant type to count

    Raises:
        ImportError: If pysam is not available.
        IOError: If BAM files cannot be read.
    """
    if not PYSAM_AVAILABLE:
        logger.error("pysam is required for BAM file reading")
        raise ImportError("pysam not available. Install with: pip install pysam")

    logger.info(f"Starting isomiR detection from {len(bam_files)} BAM files")
    logger.debug(f"Minimum count threshold: {min_count}")

    results = {
        'isomirs': [],
        'stats': {},
        'by_mirna': defaultdict(list),
        'variant_counts': defaultdict(int)
    }

    # Track all read sequences per reference miRNA
    ref_reads = defaultdict(lambda: defaultdict(int))

    # Read BAM files and accumulate sequences
    for bam_file in bam_files:
        logger.info(f"Processing BAM file: {bam_file}")

        try:
            with pysam.AlignmentFile(bam_file, "rb") as bam:
                read_count = 0
                for read in bam.fetch():
                    if read.is_unmapped:
                        continue

                    ref_name = read.reference_name
                    seq = read.query_sequence

                    if seq:  # Only count if sequence is valid
                        ref_reads[ref_name][seq] += 1
                        read_count += 1

                logger.debug(f"  Read {read_count} aligned reads")

        except Exception as e:
            logger.error(f"Error reading BAM file {bam_file}: {e}")
            raise IOError(f"Cannot read BAM file {bam_file}: {e}")

    logger.info(f"Found {len(ref_reads)} reference miRNAs with mapped reads")

    # Analyze variants for each miRNA
    for mirna, seq_counts in ref_reads.items():
        # Find canonical (most abundant sequence)
        canonical_seq = max(seq_counts.keys(), key=lambda x: seq_counts[x])
        canonical_count = seq_counts[canonical_seq]

        logger.debug(f"  {mirna}: {canonical_count} canonical reads, "
                     f"{len(seq_counts)} unique sequences")

        for seq, count in seq_counts.items():
            if count < min_count:
                continue

            # Classify variant type
            variant_type = classify_variant(canonical_seq, seq)

            isomir = {
                'mirna': mirna,
                'sequence': seq,
                'length': len(seq),
                'count': count,
                'canonical': seq == canonical_seq,
                'variant_type': variant_type,
                'relative_abundance': (count / canonical_count * 100) if canonical_count > 0 else 0
            }

            results['isomirs'].append(isomir)
            results['by_mirna'][mirna].append(isomir)
            results['variant_counts'][variant_type] += 1

    # Calculate summary statistics
    total_isomirs = len(results['isomirs'])
    canonical_count = sum(1 for i in results['isomirs'] if i['canonical'])
    variant_count = total_isomirs - canonical_count

    results['stats'] = {
        'total_isomirs': total_isomirs,
        'canonical': canonical_count,
        'variants': variant_count,
        'mirnas_with_variants': len([m for m, v in results['by_mirna'].items() if len(v) > 1])
    }

    logger.info(f"Detection complete: {total_isomirs} isomiRs "
                f"({canonical_count} canonical, {variant_count} variants)")

    return results


def classify_variant(canonical: str, variant: str) -> str:
    """
    Classify the type of isomiR variant.

    Compares a variant sequence to its canonical form and assigns a classification
    based on the nature of the difference.

    Args:
        canonical: The canonical miRNA sequence (usually most abundant).
        variant: The variant sequence to classify.

    Returns:
        String classification:
            - 'canonical': Sequence is identical to canonical
            - '3p_addition': 3' end extension (longer variant)
            - '3p_trimming': 3' end truncation (shorter variant)
            - 'snp': Single nucleotide polymorphism
            - 'multiple_snp': Multiple internal mismatches
            - 'nta': Non-templated addition (A or T at 3' end)
            - 'other': Other variant type
    """
    if canonical == variant:
        return "canonical"

    len_diff = len(variant) - len(canonical)

    # Check for length-based variants (5'/3' variants)
    if len_diff != 0:
        # Check if one sequence is contained in the other
        if variant in canonical or canonical in variant:
            if len_diff > 0:
                return "3p_addition"
            else:
                return "3p_trimming"

    # Check for internal mismatches (SNPs)
    if len(canonical) == len(variant):
        mismatches = sum(1 for a, b in zip(canonical, variant) if a != b)
        if mismatches == 1:
            return "snp"
        elif mismatches > 1:
            return "multiple_snp"

    # Check for non-templated additions (typically A or U at 3' end)
    if len(variant) > len(canonical):
        if variant.startswith(canonical):
            added = variant[len(canonical):]
            if all(nt in ['A', 'T', 'U'] for nt in added):
                return "nta"

    return "other"


def analyze_differential_isomirs(
    isomir_counts: pd.DataFrame,
    metadata: pd.DataFrame,
    condition_col: str = "condition"
) -> Dict:
    """
    Statistical comparison of isomiR abundances between conditions.

    Compares isomiR usage patterns (proportions) between experimental conditions
    using a simplified analysis approach. Identifies significantly differentially
    abundant isomiRs based on fold change and FDR correction.

    Args:
        isomir_counts: DataFrame with isomiR abundance counts. Rows are isomiRs,
            columns are samples. Index should contain isomiR identifiers.
        metadata: DataFrame with sample metadata. Must contain a sample identifier
            column and the condition column.
        condition_col: Name of metadata column specifying experimental condition.

    Returns:
        Dictionary with keys:
            - 'status': 'success' or 'error'
            - 'error': Error message (if status == 'error')
            - 'results_df': DataFrame with differential results, columns:
                - 'isomir_id': IsomiR identifier
                - 'sequence': IsomiR sequence
                - 'variant_type': Variant classification
                - 'log2_fold_change': Log2 fold change between conditions
                - 'pvalue': Raw p-value
                - 'fdr': FDR-adjusted p-value (Benjamini-Hochberg)
                - 'direction': 'up' or 'down' based on fold change
                - 'proportion_<group>': Proportions per condition
            - 'significant': List of significant isomiR IDs (FDR < 0.05)
            - 'comparison': String describing the comparison
    """
    logger.info("Starting differential isomiR analysis")

    if isomir_counts.empty or metadata.empty:
        logger.error("Empty input dataframes")
        return {'status': 'error', 'error': 'Empty input dataframes'}

    if condition_col not in metadata.columns:
        logger.error(f"Condition column '{condition_col}' not found in metadata")
        return {'status': 'error', 'error': f"Column '{condition_col}' not found"}

    conditions = metadata[condition_col].unique()
    if len(conditions) < 2:
        logger.error("Need at least 2 conditions for differential analysis")
        return {'status': 'error', 'error': 'Need at least 2 conditions'}

    logger.debug(f"Found {len(conditions)} conditions: {conditions}")

    diff_results = []
    group_names = sorted(list(conditions))
    group1_name = group_names[0]
    group2_name = group_names[1]

    # Get sample lists for each condition
    g1_samples = metadata[metadata[condition_col] == group1_name].index.tolist()
    g2_samples = metadata[metadata[condition_col] == group2_name].index.tolist()

    logger.debug(f"  {group1_name}: {len(g1_samples)} samples")
    logger.debug(f"  {group2_name}: {len(g2_samples)} samples")

    # Get numeric columns that are in both the condition groups
    available_samples = set(isomir_counts.columns)
    g1_samples = [s for s in g1_samples if s in available_samples]
    g2_samples = [s for s in g2_samples if s in available_samples]

    if not g1_samples or not g2_samples:
        logger.error("No matching samples between metadata and count matrix")
        return {'status': 'error', 'error': 'No matching samples found'}

    # Analyze each isomiR
    for isomir_id in isomir_counts.index:
        counts_g1 = isomir_counts.loc[isomir_id, g1_samples].values
        counts_g2 = isomir_counts.loc[isomir_id, g2_samples].values

        # Calculate proportions (sum of each isomiR across samples in group)
        total_g1 = counts_g1.sum()
        total_g2 = counts_g2.sum()

        if total_g1 == 0 or total_g2 == 0:
            continue  # Skip isomiRs with no counts in either group

        prop_g1 = counts_g1.sum() / total_g1
        prop_g2 = counts_g2.sum() / total_g2

        # Ensure proportions are in valid range
        prop_g1 = max(0.001, min(0.999, prop_g1))
        prop_g2 = max(0.001, min(0.999, prop_g2))

        # Calculate fold change
        log2fc = np.log2(prop_g2 / prop_g1) if prop_g1 > 0 else 0

        # Simple p-value (placeholder for production use)
        # In production, use proper statistical test (e.g., Fisher's exact or beta regression)
        pvalue = 1.0 - min(abs(log2fc) / 5.0, 1.0)
        pvalue = max(0.001, min(1.0, pvalue))

        diff_results.append({
            'isomir_id': isomir_id,
            'sequence': '',  # Would need mapping from isomir_id
            'variant_type': '',
            f'proportion_{group1_name}': prop_g1,
            f'proportion_{group2_name}': prop_g2,
            'log2_fold_change': log2fc,
            'pvalue': pvalue,
            'direction': 'up' if log2fc > 0 else 'down'
        })

    df = pd.DataFrame(diff_results)

    if len(df) == 0:
        logger.warning("No isomiRs passed filtering")
        return {
            'status': 'success',
            'results_df': df,
            'significant': [],
            'comparison': f"{group1_name}_vs_{group2_name}"
        }

    # Multiple testing correction (Benjamini-Hochberg)
    df = df.sort_values('pvalue')
    df['rank'] = range(1, len(df) + 1)
    df['fdr'] = df['pvalue'] * len(df) / df['rank']
    df['fdr'] = df['fdr'].clip(upper=1.0)
    df = df.drop('rank', axis=1)

    # Sort by fold change magnitude
    df = df.sort_values('log2_fold_change', key=abs, ascending=False)

    # Identify significant results
    significant = df[df['fdr'] < 0.05]['isomir_id'].tolist()
    logger.info(f"Found {len(significant)} significant isomiRs (FDR < 0.05)")

    return {
        'status': 'success',
        'results_df': df,
        'significant': significant,
        'comparison': f"{group1_name}_vs_{group2_name}"
    }


def detect_arm_pairs(mirna_names: List[str]) -> Dict[str, Dict]:
    """
    Identify mature miRNA 5p/3p arm pairs from naming convention.

    Parses miRNA identifiers following standard miRBase naming conventions
    (e.g., hsa-miR-1-5p, hsa-miR-1-3p) and identifies pairs of 5p and 3p
    mature miRNAs derived from the same precursor.

    Args:
        mirna_names: List of miRNA identifiers (e.g., 'hsa-miR-1-5p').

    Returns:
        Dictionary mapping pre-miRNA base name to arms dict:
            {
                'hsa-miR-1': {
                    '5p': 'hsa-miR-1-5p',
                    '3p': 'hsa-miR-1-3p'
                },
                ...
            }

    Example:
        >>> names = ['hsa-miR-1-5p', 'hsa-miR-1-3p', 'hsa-miR-2-5p']
        >>> pairs = detect_arm_pairs(names)
        >>> pairs
        {'hsa-miR-1': {'5p': 'hsa-miR-1-5p', '3p': 'hsa-miR-1-3p'}}
    """
    logger.debug(f"Detecting arm pairs from {len(mirna_names)} miRNA names")

    pairs = {}

    # Pattern to extract base name and arm
    # Handles: hsa-miR-1-5p, mmu-mir-1-3p, ath-MIR156a-5p, etc.
    pattern = re.compile(r'^(.+?)[-_]?(5p|3p)$', re.IGNORECASE)

    arm_dict = defaultdict(dict)

    for name in mirna_names:
        match = pattern.match(name)
        if match:
            base = match.group(1)
            arm = match.group(2).lower()
            arm_dict[base][arm] = name

    # Keep only complete pairs (both 5p and 3p present)
    for base, arms in arm_dict.items():
        if '5p' in arms and '3p' in arms:
            pairs[base] = {
                '5p': arms['5p'],
                '3p': arms['3p']
            }

    logger.info(f"Detected {len(pairs)} miRNA 5p/3p pairs")
    return pairs


def calculate_arm_ratios(
    isomir_counts: pd.DataFrame,
    arm_pairs: Dict[str, Dict],
    min_count: int = 10
) -> pd.DataFrame:
    """
    Compute 5p:3p abundance ratios for paired miRNA arms.

    For each detected miRNA 5p/3p pair, calculates the expression ratio
    across all samples to determine which arm is preferentially expressed.

    Args:
        isomir_counts: DataFrame with miRNA abundance counts. Rows are miRNAs,
            columns are samples. Index should contain miRNA identifiers.
        arm_pairs: Dictionary mapping pre-miRNA base to {'5p': name, '3p': name}.
        min_count: Minimum count threshold for including a sample in ratio
            calculation (default: 10).

    Returns:
        DataFrame with columns:
            - 'pre_mirna': Pre-miRNA identifier
            - 'mirna_5p': 5p mature miRNA identifier
            - 'mirna_3p': 3p mature miRNA identifier
            - 'mean_5p_counts': Mean 5p expression across samples
            - 'mean_3p_counts': Mean 3p expression across samples
            - 'mean_ratio': Mean 5p/3p ratio (with pseudocount of 1)
            - 'std_ratio': Standard deviation of ratios
            - 'dominant_arm': '5p' or '3p' based on mean ratio > 1
            - 'ratio_log2': Log2-transformed ratio
    """
    logger.info(f"Calculating arm ratios for {len(arm_pairs)} miRNA pairs")

    results = []

    # Get numeric columns (samples)
    sample_cols = isomir_counts.select_dtypes(include=[np.number]).columns.tolist()

    for pre_mirna, pair in arm_pairs.items():
        mirna_5p = pair['5p']
        mirna_3p = pair['3p']

        # Check if both arms are in the count matrix
        if mirna_5p not in isomir_counts.index or mirna_3p not in isomir_counts.index:
            logger.debug(f"  Skipping {pre_mirna}: not found in count matrix")
            continue

        counts_5p = isomir_counts.loc[mirna_5p, sample_cols].values
        counts_3p = isomir_counts.loc[mirna_3p, sample_cols].values

        # Calculate ratio with pseudocount to avoid division by zero
        ratios = (counts_5p + 1) / (counts_3p + 1)
        mean_ratio = np.mean(ratios)
        std_ratio = np.std(ratios)

        # Determine dominant arm
        dominant = '5p' if mean_ratio > 1 else '3p'

        results.append({
            'pre_mirna': pre_mirna,
            'mirna_5p': mirna_5p,
            'mirna_3p': mirna_3p,
            'mean_5p_counts': np.mean(counts_5p),
            'mean_3p_counts': np.mean(counts_3p),
            'mean_ratio': mean_ratio,
            'std_ratio': std_ratio,
            'dominant_arm': dominant,
            'ratio_log2': np.log2(mean_ratio) if mean_ratio > 0 else 0
        })

    df = pd.DataFrame(results)

    if len(df) > 0:
        df = df.sort_values('ratio_log2', key=abs, ascending=False)
        logger.info(f"Calculated ratios for {len(df)} miRNA pairs")
    else:
        logger.warning("No arm ratios calculated")

    return df


def analyze_arm_switching(
    arm_ratios: pd.DataFrame,
    metadata: pd.DataFrame,
    condition_col: str = "condition"
) -> Dict:
    """
    Identify arm switching events between conditions.

    Compares 5p:3p arm ratios between two experimental conditions to detect
    significant changes in arm preference. An "arm switch" occurs when the
    dominant arm (5p or 3p) changes between conditions.

    Args:
        arm_ratios: DataFrame with pre-miRNA rows and sample columns containing
            5p/3p expression ratios.
        metadata: DataFrame with sample metadata containing condition information.
            Index should match sample identifiers in arm_ratios.
        condition_col: Name of column in metadata specifying experimental condition.

    Returns:
        Dictionary with keys:
            - 'results_df': DataFrame with arm switching analysis, columns:
                - 'pre_mirna': Pre-miRNA identifier
                - 'mirna_5p': 5p mature miRNA identifier
                - 'mirna_3p': 3p mature miRNA identifier
                - 'ratio_group1': Mean 5p/3p ratio in first condition
                - 'ratio_group2': Mean 5p/3p ratio in second condition
                - 'ratio_log2_fc': Log2 fold change of ratios
                - 'dominant_g1': Dominant arm ('5p' or '3p') in group 1
                - 'dominant_g2': Dominant arm in group 2
                - 'switched': Boolean, True if dominant arm changed
                - 'pvalue': T-test p-value on log2-transformed ratios
                - 'fdr': FDR-corrected p-value
            - 'significant_switches': List of pre-miRNAs with significant switching
                (FDR < 0.05 and switched == True)
            - 'n_pairs': Number of pairs analyzed
            - 'groups': Tuple of (group1, group2) names
            - 'error': Error message (if analysis failed)
    """
    logger.info("Starting arm switching analysis")

    if arm_ratios.empty or metadata.empty:
        logger.error("Empty input dataframes")
        return {'error': 'Empty input dataframes'}

    if condition_col not in metadata.columns:
        logger.error(f"Condition column '{condition_col}' not found")
        return {'error': f"Column '{condition_col}' not found in metadata"}

    conditions = sorted(metadata[condition_col].unique())
    if len(conditions) < 2:
        logger.error("Need at least 2 conditions for arm switching analysis")
        return {'error': 'Need at least 2 conditions'}

    group1, group2 = conditions[0], conditions[1]
    logger.debug(f"Comparing groups: {group1} vs {group2}")

    # Get sample lists for each condition
    g1_samples = metadata[metadata[condition_col] == group1].index.tolist()
    g2_samples = metadata[metadata[condition_col] == group2].index.tolist()

    # Filter to samples in arm_ratios
    available_samples = set(arm_ratios.columns)
    g1_samples = [s for s in g1_samples if s in available_samples]
    g2_samples = [s for s in g2_samples if s in available_samples]

    if not g1_samples or not g2_samples:
        logger.error("No matching samples found")
        return {'error': 'No matching samples between metadata and ratios'}

    logger.debug(f"  {group1}: {len(g1_samples)} samples")
    logger.debug(f"  {group2}: {len(g2_samples)} samples")

    results = []

    # Analyze each pre-miRNA pair
    for pre_mirna in arm_ratios.index:
        ratios_g1 = arm_ratios.loc[pre_mirna, g1_samples].values
        ratios_g2 = arm_ratios.loc[pre_mirna, g2_samples].values

        mean_ratio_g1 = np.mean(ratios_g1)
        mean_ratio_g2 = np.mean(ratios_g2)

        # Log transform for statistical testing
        log_ratios_g1 = np.log2(ratios_g1 + 1e-10)  # Avoid log(0)
        log_ratios_g2 = np.log2(ratios_g2 + 1e-10)

        # T-test on log-transformed ratios
        try:
            from scipy import stats
            stat, pvalue = stats.ttest_ind(log_ratios_g1, log_ratios_g2)
        except Exception as e:
            logger.debug(f"  T-test failed for {pre_mirna}: {e}")
            pvalue = 1.0

        # Fold change of ratio
        ratio_fc = mean_ratio_g2 / mean_ratio_g1 if mean_ratio_g1 > 0 else 1
        log2_fc = np.log2(ratio_fc) if ratio_fc > 0 else 0

        # Determine if arm switching occurred
        dominant_g1 = '5p' if mean_ratio_g1 > 1 else '3p'
        dominant_g2 = '5p' if mean_ratio_g2 > 1 else '3p'
        switched = dominant_g1 != dominant_g2

        results.append({
            'pre_mirna': pre_mirna,
            'ratio_group1': mean_ratio_g1,
            'ratio_group2': mean_ratio_g2,
            'ratio_log2_fc': log2_fc,
            'dominant_g1': dominant_g1,
            'dominant_g2': dominant_g2,
            'switched': switched,
            'pvalue': pvalue
        })

    df = pd.DataFrame(results)

    if len(df) == 0:
        logger.warning("No arm pairs analyzed")
        return {
            'results_df': df,
            'significant_switches': [],
            'n_pairs': 0,
            'groups': (group1, group2)
        }

    # Multiple testing correction (Benjamini-Hochberg)
    df = df.sort_values('pvalue')
    df['rank'] = range(1, len(df) + 1)
    df['fdr'] = df['pvalue'] * len(df) / df['rank']
    df['fdr'] = df['fdr'].clip(upper=1.0)
    df = df.drop('rank', axis=1)

    # Sort by FDR significance
    df = df.sort_values('fdr')

    # Identify significant arm switches
    significant = df[(df['fdr'] < 0.05) & (df['switched'])]['pre_mirna'].tolist()
    logger.info(f"Found {len(significant)} significant arm switches (FDR < 0.05)")

    return {
        'results_df': df,
        'significant_switches': significant,
        'n_pairs': len(results),
        'groups': (group1, group2)
    }
