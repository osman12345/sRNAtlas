"""
Quality Control Core Module for sRNAtlas

Pure business logic for QC analysis without UI or caching dependencies.
Provides functions for FASTQ analysis, FastQC integration, size distribution analysis,
rRNA contamination detection, and statistical outlier detection.

All functions are pure Python with no Streamlit dependencies and accept configuration
as parameters rather than relying on global state.
"""

import gzip
import logging
import subprocess
from collections import Counter, defaultdict
from pathlib import Path
from typing import Dict, List, Optional, Tuple

import numpy as np
import pandas as pd

logger = logging.getLogger(__name__)


def analyze_fastq_basic(
    fastq_file: Path,
    max_reads: int = 100000
) -> Dict:
    """
    Analyze FASTQ file with basic statistics.

    Reads up to max_reads sequences from a FASTQ file and computes basic quality metrics
    including read length statistics, quality scores, and GC content.

    Args:
        fastq_file: Path to FASTQ file (supports .fastq, .fq, .fastq.gz, .fq.gz)
        max_reads: Maximum number of reads to analyze (default: 100000)

    Returns:
        Dictionary with keys:
            - status: 'success' or 'error'
            - total_reads: Number of reads analyzed
            - total_bases: Total number of bases in all reads
            - mean_length: Mean read length in nucleotides
            - median_length: Median read length
            - min_length: Minimum read length
            - max_length: Maximum read length
            - std_length: Standard deviation of read lengths
            - mean_quality: Mean Phred quality score across all reads
            - mean_gc: Mean GC content percentage
            - length_distribution: Counter dict of {length: count}
            - lengths: List of read lengths (up to 10k samples for plotting)
            - qualities: List of mean quality scores (up to 10k samples)
            - error: Error message if status is 'error'
    """
    lengths = []
    qualities = []
    gc_contents = []
    read_count = 0
    total_bases = 0

    # Determine how to open file (handle gzip)
    is_gzipped = str(fastq_file).endswith('.gz')
    opener = gzip.open if is_gzipped else open
    mode = 'rt' if is_gzipped else 'r'

    try:
        with opener(fastq_file, mode) as f:
            while read_count < max_reads:
                # Read 4 lines (one FASTQ record)
                header = f.readline()
                if not header:
                    break

                sequence = f.readline().strip()
                plus = f.readline()
                quality = f.readline().strip()

                if not sequence:
                    break

                read_count += 1
                seq_len = len(sequence)
                lengths.append(seq_len)
                total_bases += seq_len

                # Calculate GC content
                gc = (sequence.upper().count('G') + sequence.upper().count('C')) / seq_len * 100
                gc_contents.append(gc)

                # Calculate mean quality score for this read (Phred+33 encoding)
                if quality:
                    qual_scores = [ord(c) - 33 for c in quality]
                    qualities.append(np.mean(qual_scores))

        if not lengths:
            return {
                'status': 'error',
                'error': 'No valid FASTQ records found'
            }

        # Calculate statistics
        lengths_arr = np.array(lengths)
        qualities_arr = np.array(qualities)
        gc_contents_arr = np.array(gc_contents)

        # Length distribution
        length_counts = Counter(lengths)

        logger.info(
            f"Analyzed {read_count} reads from {fastq_file.name}: "
            f"mean_length={np.mean(lengths_arr):.1f}, mean_quality={np.mean(qualities_arr):.1f}"
        )

        return {
            'status': 'success',
            'total_reads': read_count,
            'total_bases': total_bases,
            'mean_length': float(np.mean(lengths_arr)),
            'median_length': float(np.median(lengths_arr)),
            'min_length': int(np.min(lengths_arr)),
            'max_length': int(np.max(lengths_arr)),
            'std_length': float(np.std(lengths_arr)),
            'mean_quality': float(np.mean(qualities_arr)) if len(qualities_arr) > 0 else 0,
            'mean_gc': float(np.mean(gc_contents_arr)),
            'length_distribution': dict(length_counts),
            'lengths': lengths_arr.tolist()[:10000],
            'qualities': qualities_arr.tolist()[:10000],
        }

    except Exception as e:
        logger.error(f"Error analyzing FASTQ file {fastq_file}: {str(e)}")
        return {
            'status': 'error',
            'error': str(e)
        }


def run_fastqc(
    fastq_files: List[Path],
    output_dir: Path,
    threads: int = 4
) -> Dict:
    """
    Run FastQC on multiple FASTQ files.

    Executes the external FastQC tool on provided FASTQ files and parses results.

    Args:
        fastq_files: List of Path objects pointing to FASTQ files
        output_dir: Directory to save FastQC outputs (created if missing)
        threads: Number of threads for FastQC to use (default: 4)

    Returns:
        Dictionary mapping sample names to result dicts with keys:
            - status: 'success' or 'error'
            - data: Parsed FastQC data (if status == 'success')
            - error: Error message (if status == 'error')
    """
    output_dir.mkdir(parents=True, exist_ok=True)
    results = {}

    for fastq in fastq_files:
        # Extract sample name from filename
        sample_name = fastq.stem.replace('.fastq', '').replace('.fq', '').replace('.gz', '')

        cmd = [
            'fastqc',
            '--outdir', str(output_dir),
            '--threads', str(threads),
            '--extract',
            str(fastq)
        ]

        try:
            logger.info(f"Running FastQC on {fastq.name}")
            subprocess.run(cmd, check=True, capture_output=True, timeout=300)

            # Parse FastQC data
            fastqc_dir = output_dir / f"{sample_name}_fastqc"
            fastqc_data = parse_fastqc_data(fastqc_dir / 'fastqc_data.txt')

            results[sample_name] = {
                'status': 'success',
                'data': fastqc_data
            }
            logger.info(f"FastQC completed for {sample_name}")

        except subprocess.CalledProcessError as e:
            logger.error(f"FastQC failed for {fastq.name}: {str(e)}")
            results[sample_name] = {
                'status': 'error',
                'error': str(e)
            }
        except FileNotFoundError:
            logger.error("FastQC executable not found. Please ensure FastQC is installed and in PATH.")
            results[sample_name] = {
                'status': 'error',
                'error': 'FastQC not found. Please install FastQC.'
            }
        except subprocess.TimeoutExpired:
            logger.error(f"FastQC timed out for {fastq.name}")
            results[sample_name] = {
                'status': 'error',
                'error': 'FastQC execution timed out (>5 minutes)'
            }

    return results


def parse_fastqc_data(data_file: Path) -> Dict:
    """
    Parse FastQC output data file.

    Parses the fastqc_data.txt file generated by FastQC into a structured dictionary.

    Args:
        data_file: Path to fastqc_data.txt file

    Returns:
        Dictionary with parsed FastQC modules and data:
            - module_status: Dict mapping module names to pass/warn/fail status
            - basic_stats: Dict with key-value pairs from basic statistics
            - per_base_quality: List of [base_position, quality, ...] rows
            - per_sequence_quality: List of [quality_score, count, ...] rows
            - per_base_content: List of [position, %G, %A, %T, %C, ...] rows
            - gc_content: List of [gc_content, count] rows
            - sequence_length: List of [length, count] rows
            - duplication: List of duplication data rows
            - overrepresented: List of overrepresented sequences
            - adapter_content: List of adapter content data
    """
    if not data_file.exists():
        logger.warning(f"FastQC data file not found: {data_file}")
        return {}

    data = {
        'basic_stats': {},
        'per_base_quality': [],
        'per_sequence_quality': [],
        'per_base_content': [],
        'gc_content': [],
        'sequence_length': [],
        'duplication': [],
        'overrepresented': [],
        'adapter_content': [],
        'module_status': {}
    }

    current_module = None
    current_data = []

    try:
        with open(data_file, 'r') as f:
            for line in f:
                line = line.strip()

                if line.startswith('>>'):
                    # Save previous module data if exists
                    if current_module and current_data:
                        data[current_module] = current_data
                        current_data = []

                    # Parse module header: >>Module_Name	status
                    parts = line[2:].split('\t')
                    module_name = parts[0].lower().replace(' ', '_')
                    status = parts[1] if len(parts) > 1 else 'unknown'

                    current_module = module_name
                    data['module_status'][module_name] = status

                elif line.startswith('#'):
                    # Comment line, skip
                    continue

                elif line and current_module:
                    # Data line
                    current_data.append(line.split('\t'))

            # Save last module
            if current_module and current_data:
                data[current_module] = current_data

        # Parse basic statistics into key-value pairs
        if 'basic_statistics' in data:
            for row in data['basic_statistics']:
                if len(row) >= 2:
                    data['basic_stats'][row[0]] = row[1]

        logger.info(f"Parsed FastQC data from {data_file.name}")
        return data

    except Exception as e:
        logger.error(f"Error parsing FastQC data file {data_file}: {str(e)}")
        return {}


def analyze_size_distribution(
    lengths: List[int],
    size_ranges: Optional[Dict[str, Tuple[int, int]]] = None
) -> Dict:
    """
    Analyze read length distribution for small RNA type classification.

    Categorizes reads by their length into biological small RNA categories based on
    configurable size ranges. Detects length distribution peaks for quality assessment.

    Args:
        lengths: List of read lengths in nucleotides
        size_ranges: Optional dict mapping RNA type names to (min_nt, max_nt) tuples.
                    Default uses standard small RNA ranges:
                    {'miRNA': (18, 25), 'siRNA': (20, 24), 'piRNA': (24, 32), ...}

    Returns:
        Dictionary with keys:
            - length_counts: Counter dict of {length: count}
            - total_reads: Total number of reads
            - mean_length: Mean read length
            - median_length: Median read length
            - min_length: Minimum read length
            - max_length: Maximum read length
            - categorized: Dict mapping RNA types to {count, percentage, size_range}
            - peaks: List of top 5 length distribution peaks with length, count, percentage
    """
    if not lengths:
        return {
            'status': 'error',
            'error': 'Empty length list provided'
        }

    # Default size ranges for small RNAs if not provided
    if size_ranges is None:
        size_ranges = {
            'miRNA': (18, 25),
            'siRNA': (20, 24),
            'piRNA': (24, 32),
            'tRF': (14, 40),
            'rRNA-derived': (15, 40),
            'other': (1, 200),
        }

    length_counts = Counter(lengths)
    total_reads = len(lengths)

    # Categorize reads by size ranges
    categorized = {}
    for rna_type, (min_len, max_len) in size_ranges.items():
        count = sum(c for l, c in length_counts.items() if min_len <= l <= max_len)
        pct = 100 * count / total_reads if total_reads > 0 else 0
        categorized[rna_type] = {
            'count': count,
            'percentage': pct,
            'size_range': f"{min_len}-{max_len} nt"
        }

    # Peak detection: find local maxima in length distribution
    sorted_lengths = sorted(length_counts.items())
    peaks = []
    n_lengths = len(sorted_lengths)
    for i, (length, count) in enumerate(sorted_lengths):
        is_peak = False
        if n_lengths == 1:
            is_peak = True
        elif i == 0:
            is_peak = count > sorted_lengths[i + 1][1]
        elif i == n_lengths - 1:
            is_peak = count > sorted_lengths[i - 1][1]
        else:
            is_peak = count > sorted_lengths[i - 1][1] and count > sorted_lengths[i + 1][1]
        if is_peak:
            peaks.append({
                'length': length,
                'count': count,
                'percentage': 100 * count / total_reads
            })

    # Sort peaks by count (highest first)
    peaks.sort(key=lambda x: x['count'], reverse=True)

    logger.info(
        f"Size distribution analysis: mean={np.mean(lengths):.1f}, "
        f"median={np.median(lengths):.1f}, peaks={len(peaks)}"
    )

    return {
        'length_counts': dict(length_counts),
        'total_reads': total_reads,
        'mean_length': float(np.mean(lengths)),
        'median_length': float(np.median(lengths)),
        'min_length': int(min(lengths)),
        'max_length': int(max(lengths)),
        'categorized': categorized,
        'peaks': peaks[:5]  # Top 5 peaks
    }


def check_rrna_contamination(
    annotations: pd.DataFrame,
    count_matrix: pd.DataFrame
) -> Dict:
    """
    Check for rRNA contamination in count matrix.

    Calculates the percentage of reads mapping to rRNA features per sample.
    Useful for identifying library preparation or contamination issues.

    Args:
        annotations: DataFrame with feature annotations, must have 'RNA_category' column
        count_matrix: DataFrame with read counts (features x samples)

    Returns:
        Dictionary with keys:
            - rrna_reads: Dict mapping sample name to rRNA read count
            - total_reads: Dict mapping sample name to total reads
            - rrna_percentage: Dict mapping sample name to rRNA percentage
            - mean_rrna_pct: Mean rRNA percentage across all samples
            - samples_high_rrna: List of samples with >50% rRNA
            - error: Error message if required columns are missing
    """
    if 'RNA_category' not in annotations.columns:
        logger.error("Annotations DataFrame missing 'RNA_category' column")
        return {'error': 'No RNA_category column in annotations'}

    try:
        # Get rRNA feature IDs
        rrna_mask = annotations['RNA_category'] == 'rRNA'
        rrna_ids = annotations[rrna_mask].index

        # Identify sample columns (those not in annotations)
        sample_cols = [c for c in count_matrix.columns if c not in annotations.columns]

        rrna_reads = {}
        total_reads = {}

        for sample in sample_cols:
            sample_total = count_matrix[sample].sum()
            rrna_total = count_matrix.loc[count_matrix.index.isin(rrna_ids), sample].sum()

            total_reads[sample] = int(sample_total)
            rrna_reads[sample] = int(rrna_total)

        # Calculate percentages
        rrna_pct = {
            s: 100 * rrna_reads[s] / total_reads[s] if total_reads[s] > 0 else 0
            for s in sample_cols
        }

        high_rrna_samples = [s for s, p in rrna_pct.items() if p > 50]

        if high_rrna_samples:
            logger.warning(
                f"High rRNA contamination detected in samples: {', '.join(high_rrna_samples)}"
            )

        logger.info(
            f"rRNA analysis: mean={np.mean(list(rrna_pct.values())):.1f}%, "
            f"high_samples={len(high_rrna_samples)}"
        )

        return {
            'rrna_reads': rrna_reads,
            'total_reads': total_reads,
            'rrna_percentage': rrna_pct,
            'mean_rrna_pct': float(np.mean(list(rrna_pct.values()))),
            'samples_high_rrna': high_rrna_samples
        }

    except Exception as e:
        logger.error(f"Error checking rRNA contamination: {str(e)}")
        return {
            'error': str(e)
        }


def detect_qc_outliers(
    values: List[float],
    method: str = 'iqr',
    threshold: float = 1.5
) -> Dict:
    """
    Detect statistical outliers in QC metrics using robust methods.

    Uses either Median Absolute Deviation (MAD) or Interquartile Range (IQR) method
    to identify outlier samples. MAD is more robust to extreme values than IQR.

    Args:
        values: List of numeric QC metric values
        method: Detection method - 'iqr' (Interquartile Range) or 'mad' (Median Absolute Deviation)
               (default: 'iqr')
        threshold: Number of IQRs or MADs from median/Q1/Q3 to flag as outlier (default: 1.5)

    Returns:
        Dictionary with keys:
            - outliers: List of indices of outlier values
            - outlier_values: List of the actual outlier values
            - method: The method used for detection
            - threshold: The threshold used
            - lower_bound: Lower bound for normal values
            - upper_bound: Upper bound for normal values
            - median: Median of values
    """
    if not values:
        return {
            'outliers': [],
            'outlier_values': [],
            'error': 'Empty values list'
        }

    values_arr = np.array(values, dtype=float)
    median = np.median(values_arr)

    if method.lower() == 'mad':
        # Median Absolute Deviation method
        mad = np.median(np.abs(values_arr - median))

        # Handle case where MAD is 0 (all values identical)
        if mad == 0:
            mad = np.std(values_arr)
            if mad == 0:
                logger.warning("All values identical in outlier detection")
                return {
                    'outliers': [],
                    'outlier_values': [],
                    'method': 'mad',
                    'threshold': threshold,
                    'median': float(median),
                    'note': 'All values are identical'
                }

        # Modified Z-score method (0.6745 constant for Gaussian distribution)
        modified_z = 0.6745 * (values_arr - median) / mad
        lower_bound = median - threshold * mad / 0.6745
        upper_bound = median + threshold * mad / 0.6745
        outlier_mask = np.abs(modified_z) > threshold

    else:
        # Interquartile Range (IQR) method (default)
        q1 = np.percentile(values_arr, 25)
        q3 = np.percentile(values_arr, 75)
        iqr = q3 - q1

        # Handle case where IQR is 0
        if iqr == 0:
            logger.warning("IQR is zero in outlier detection")
            return {
                'outliers': [],
                'outlier_values': [],
                'method': 'iqr',
                'threshold': threshold,
                'median': float(median),
                'note': 'IQR is zero (insufficient variance)'
            }

        lower_bound = q1 - threshold * iqr
        upper_bound = q3 + threshold * iqr
        outlier_mask = (values_arr < lower_bound) | (values_arr > upper_bound)

    outlier_indices = np.where(outlier_mask)[0].tolist()
    outlier_values = values_arr[outlier_mask].tolist()

    logger.info(
        f"Outlier detection ({method}): found {len(outlier_indices)} outliers "
        f"(bounds: {lower_bound:.2f} to {upper_bound:.2f})"
    )

    return {
        'outliers': outlier_indices,
        'outlier_values': outlier_values,
        'method': method,
        'threshold': threshold,
        'lower_bound': float(lower_bound),
        'upper_bound': float(upper_bound),
        'median': float(median),
        'count': len(outlier_indices)
    }


def analyze_fastq_contamination(
    fastq_file: Path,
    max_reads: int = 50000
) -> Dict:
    """
    Analyze FASTQ file for contamination indicators.

    Detects common sequencing adapters, poly-A/T tracts, and overrepresented k-mers
    that may indicate sequencing artifacts or contamination.

    Args:
        fastq_file: Path to FASTQ file
        max_reads: Maximum reads to analyze (default: 50000)

    Returns:
        Dictionary with keys:
            - status: 'success' or 'error'
            - reads_analyzed: Number of reads examined
            - adapter_content: Dict mapping adapter names to percentage of reads containing them
            - adapters_detected: List of adapter names found at >1% frequency
            - poly_a_reads: Count of reads with >=10 consecutive A's
            - poly_a_pct: Percentage of reads with poly-A
            - poly_t_reads: Count of reads with >=10 consecutive T's
            - poly_t_pct: Percentage of reads with poly-T
            - n_content_pct: Percentage of ambiguous N bases
            - overrepresented_kmers: List of top overrepresented 6-mers with counts and percentages
            - error: Error message if status is 'error'
    """
    # Common adapter sequences (first 12bp) for multiple sequencing platforms
    adapters = {
        'Illumina Universal': 'AGATCGGAAGAG',
        'Illumina Small RNA': 'TGGAATTCTCGG',
        'Nextera': 'CTGTCTCTTATA',
        'Ion Torrent A': 'CCATCTCATCCC',
        'Ion Torrent P1': 'CCTCTCTATGGG',
        'Ion Torrent smRNA': 'ATCACCGACTGC',
        'BGI/MGI': 'AGTCGGAGGCCA',
        'Nanopore cDNA': 'ACTTGCCTGTCG',
        'QIAseq': 'AACTGTAGGCAC',
    }

    adapter_counts = {name: 0 for name in adapters}
    poly_a_count = 0
    poly_t_count = 0
    n_content_total = 0
    total_bases = 0
    read_count = 0

    # K-mer analysis (6-mers for overrepresentation)
    kmer_size = 6
    kmer_counts = Counter()

    # Determine how to open file (handle gzip)
    is_gzipped = str(fastq_file).endswith('.gz')
    opener = gzip.open if is_gzipped else open
    mode = 'rt' if is_gzipped else 'r'

    try:
        with opener(fastq_file, mode) as f:
            while read_count < max_reads:
                header = f.readline()
                if not header:
                    break

                sequence = f.readline().strip().upper()
                plus = f.readline()
                quality = f.readline()

                if not sequence:
                    break

                read_count += 1
                seq_len = len(sequence)
                total_bases += seq_len

                # Check for adapters
                for name, adapter in adapters.items():
                    if adapter in sequence:
                        adapter_counts[name] += 1

                # Check for poly-A/T (>= 10 consecutive)
                if 'AAAAAAAAAA' in sequence:
                    poly_a_count += 1
                if 'TTTTTTTTTT' in sequence:
                    poly_t_count += 1

                # Count N bases
                n_content_total += sequence.count('N')

                # K-mer counting (sample every 10th read for speed)
                if read_count % 10 == 0:
                    for i in range(len(sequence) - kmer_size + 1):
                        kmer = sequence[i:i + kmer_size]
                        if 'N' not in kmer:
                            kmer_counts[kmer] += 1

        # Calculate percentages
        adapter_pct = {
            name: 100 * count / read_count if read_count > 0 else 0
            for name, count in adapter_counts.items()
        }

        # Find overrepresented k-mers (>0.5% of sampled k-mers)
        total_kmers = sum(kmer_counts.values())
        overrep_kmers = []
        if total_kmers > 0:
            for kmer, count in kmer_counts.most_common(20):
                pct = 100 * count / total_kmers
                if pct > 0.5:  # More than 0.5% is notable for 6-mers
                    overrep_kmers.append({
                        'kmer': kmer,
                        'count': count,
                        'percentage': pct
                    })

        detected_adapters = [name for name, pct in adapter_pct.items() if pct > 1]
        if detected_adapters:
            logger.warning(
                f"Adapters detected in {fastq_file.name}: {', '.join(detected_adapters)}"
            )

        logger.info(
            f"Contamination analysis for {fastq_file.name}: "
            f"poly_a={poly_a_count} ({100*poly_a_count/read_count:.1f}%), "
            f"n_content={100*n_content_total/total_bases:.2f}%"
        )

        return {
            'status': 'success',
            'reads_analyzed': read_count,
            'adapter_content': adapter_pct,
            'adapters_detected': detected_adapters,
            'poly_a_reads': poly_a_count,
            'poly_a_pct': 100 * poly_a_count / read_count if read_count > 0 else 0,
            'poly_t_reads': poly_t_count,
            'poly_t_pct': 100 * poly_t_count / read_count if read_count > 0 else 0,
            'n_content_pct': 100 * n_content_total / total_bases if total_bases > 0 else 0,
            'overrepresented_kmers': overrep_kmers[:10]
        }

    except Exception as e:
        logger.error(f"Error analyzing contamination in {fastq_file}: {str(e)}")
        return {
            'status': 'error',
            'error': str(e)
        }
