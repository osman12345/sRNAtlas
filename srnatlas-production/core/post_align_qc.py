"""
Post-alignment QC Module

Provides comprehensive quality assessment of aligned small RNA reads using pysam
and samtools. Analyzes BAM files for mapping statistics, read length distributions,
strand bias, and RNA type composition.
"""

import logging
import subprocess
import tempfile
from collections import Counter, defaultdict
from pathlib import Path
from typing import Dict, List, Optional

import numpy as np

try:
    import pysam
    PYSAM_AVAILABLE = True
except ImportError:
    PYSAM_AVAILABLE = False

logger = logging.getLogger(__name__)


def check_pysam_installed() -> bool:
    """
    Check if pysam is available.

    Returns:
        bool: True if pysam is installed and importable, False otherwise.
    """
    try:
        import pysam
        return True
    except ImportError:
        logger.warning("pysam is not installed")
        return False


def analyze_bam_basic(bam_file: Path, max_reads: int = 100000) -> Dict:
    """
    Perform basic QC analysis on a BAM file.

    Computes alignment statistics including mapping rate, strand distribution,
    read length statistics, mapping quality distribution, and 5'/3' nucleotide
    composition for identification of RNA type biases (e.g., U-enrichment in miRNAs).

    Args:
        bam_file: Path to sorted, indexed BAM file.
        max_reads: Maximum number of reads to analyze. If file has more reads,
                   analysis will be based on first max_reads and flagged as truncated.

    Returns:
        Dictionary with keys:
            - status: 'success' or 'error'
            - error: Error message if status is 'error'
            - total_reads: Total number of reads analyzed
            - mapped_reads: Number of reads with alignment
            - unmapped_reads: Number of unmapped reads
            - unique_reads: Number of uniquely mapped reads
            - multi_mapped: Number of multi-mapped reads
            - forward_strand: Reads on forward strand
            - reverse_strand: Reads on reverse strand
            - mapping_rate: Percentage of mapped reads
            - unique_rate: Percentage of mapped reads that are uniquely mapped
            - strand_bias: Absolute difference between forward/reverse rates
            - strand_bias_qc: QC status (PASS, WARNING, FAIL)
            - mean_length: Mean read length
            - median_length: Median read length
            - min_length: Minimum read length
            - max_length: Maximum read length
            - length_distribution: Dict of length -> count
            - mean_mapq: Mean mapping quality score
            - mapq_distribution: Dict of MAPQ -> count
            - five_prime_nt: Counter of 5' nucleotides
            - three_prime_nt: Counter of 3' nucleotides
            - references: Counter of reference/chromosome names
            - _truncated: Boolean indicating if max_reads was reached
            - _truncation_warning: Warning message if truncated
    """
    if not PYSAM_AVAILABLE:
        return {
            'status': 'error',
            'error': 'pysam is not installed. Install with: pip install pysam'
        }

    bam_file = Path(bam_file)

    # Validate BAM file exists
    if not bam_file.exists():
        logger.error(f"BAM file not found: {bam_file}")
        return {
            'status': 'error',
            'error': f'BAM file not found: {bam_file}'
        }

    if bam_file.stat().st_size == 0:
        logger.error(f"BAM file is empty: {bam_file}")
        return {
            'status': 'error',
            'error': f'BAM file is empty: {bam_file}'
        }

    # Check for BAM index
    bai_file = Path(f"{bam_file}.bai")
    csi_file = bam_file.with_suffix('.bam.csi')
    if not bai_file.exists() and not csi_file.exists():
        logger.error(f"BAM index not found for {bam_file}")
        return {
            'status': 'error',
            'error': f'BAM index not found. Run: samtools index {bam_file}',
            'fix': f'samtools index {bam_file}'
        }

    try:
        stats = {
            'total_reads': 0,
            'mapped_reads': 0,
            'unmapped_reads': 0,
            'unique_reads': 0,
            'multi_mapped': 0,
            'forward_strand': 0,
            'reverse_strand': 0,
            'lengths': [],
            'mapq_scores': [],
            'five_prime_nt': Counter(),
            'three_prime_nt': Counter(),
            'references': Counter(),
        }

        samfile = pysam.AlignmentFile(str(bam_file), "rb")

        read_count = 0
        for read in samfile.fetch(until_eof=True):
            if read_count >= max_reads:
                break

            read_count += 1
            stats['total_reads'] += 1

            if read.is_unmapped:
                stats['unmapped_reads'] += 1
                continue

            stats['mapped_reads'] += 1

            # Strand
            if read.is_reverse:
                stats['reverse_strand'] += 1
            else:
                stats['forward_strand'] += 1

            # Length
            stats['lengths'].append(read.query_length)

            # Mapping quality
            stats['mapq_scores'].append(read.mapping_quality)

            # Multi-mapping (NH tag or MAPQ=0)
            try:
                nh = read.get_tag('NH')
                if nh > 1:
                    stats['multi_mapped'] += 1
                else:
                    stats['unique_reads'] += 1
            except KeyError:
                # No NH tag, use MAPQ as proxy
                if read.mapping_quality == 0:
                    stats['multi_mapped'] += 1
                else:
                    stats['unique_reads'] += 1

            # 5' and 3' nucleotide (important for miRNA - expect U/T enrichment at 5')
            seq = read.query_sequence
            if seq and len(seq) > 0:
                stats['five_prime_nt'][seq[0]] += 1
                stats['three_prime_nt'][seq[-1]] += 1

            # Reference/chromosome distribution
            if read.reference_name:
                stats['references'][read.reference_name] += 1

        samfile.close()

        # Warn if analysis was truncated
        stats['_truncated'] = read_count >= max_reads
        if stats['_truncated']:
            stats['_truncation_warning'] = (
                f'Analysis based on first {max_reads:,} reads only. '
                f'Increase max_reads for full analysis.'
            )
            logger.warning(stats['_truncation_warning'])

        # Calculate rates with safe division
        if stats['total_reads'] > 0:
            stats['mapping_rate'] = 100 * stats['mapped_reads'] / stats['total_reads']
        else:
            stats['mapping_rate'] = 0.0

        if stats['mapped_reads'] > 0:
            stats['unique_rate'] = 100 * stats['unique_reads'] / stats['mapped_reads']
            stats['strand_bias'] = abs(stats['forward_strand'] - stats['reverse_strand']) / stats['mapped_reads']
            # Add strand bias QC assessment
            if stats['strand_bias'] < 0.05:
                stats['strand_bias_qc'] = 'PASS'
            elif stats['strand_bias'] < 0.15:
                stats['strand_bias_qc'] = 'WARNING - Moderate strand bias'
            else:
                stats['strand_bias_qc'] = 'FAIL - High strand bias, possible library prep issue'
        else:
            stats['unique_rate'] = 0.0
            stats['strand_bias'] = 0.0
            stats['strand_bias_qc'] = 'N/A - No mapped reads'

        # Length statistics
        if stats['lengths']:
            lengths = np.array(stats['lengths'])
            stats['mean_length'] = float(np.mean(lengths))
            stats['median_length'] = float(np.median(lengths))
            stats['min_length'] = int(np.min(lengths))
            stats['max_length'] = int(np.max(lengths))
            stats['length_distribution'] = dict(Counter(lengths))

        # MAPQ statistics
        if stats['mapq_scores']:
            mapq = np.array(stats['mapq_scores'])
            stats['mean_mapq'] = float(np.mean(mapq))
            stats['mapq_distribution'] = dict(Counter(mapq))

        stats['status'] = 'success'
        logger.info(f"Successfully analyzed {bam_file.name}: {stats['total_reads']} reads, "
                   f"{stats['mapping_rate']:.1f}% mapping rate")
        return stats

    except Exception as e:
        logger.exception(f"Error analyzing BAM file {bam_file}")
        return {
            'status': 'error',
            'error': str(e)
        }


def get_flagstat(bam_file: Path) -> Dict:
    """
    Get samtools flagstat output for a BAM file.

    Runs samtools flagstat to get comprehensive mapping statistics. This provides
    additional validation of mapping statistics beyond what analyze_bam_basic provides.

    Args:
        bam_file: Path to BAM file.

    Returns:
        Dictionary with keys:
            - status: 'success' or 'error'
            - error: Error message if status is 'error'
            - raw_output: Full samtools flagstat output
            - total: Total read count
            - mapped: Number of mapped reads
            - mapped_pct: Percentage of mapped reads
            - duplicates: Number of duplicate reads
            - properly_paired: Number of properly paired reads (if paired-end)
    """
    try:
        result = subprocess.run(
            ['samtools', 'flagstat', str(bam_file)],
            capture_output=True,
            text=True,
            timeout=300
        )

        if result.returncode != 0:
            logger.error(f"samtools flagstat failed: {result.stderr}")
            return {'status': 'error', 'error': result.stderr}

        stats = {'raw_output': result.stdout}

        # Parse flagstat output
        for line in result.stdout.split('\n'):
            if 'in total' in line:
                stats['total'] = int(line.split()[0])
            elif 'mapped (' in line:
                stats['mapped'] = int(line.split()[0])
                # Extract percentage
                if '(' in line and '%' in line:
                    pct = line.split('(')[1].split('%')[0]
                    stats['mapped_pct'] = float(pct)
            elif 'duplicates' in line:
                stats['duplicates'] = int(line.split()[0])
            elif 'properly paired' in line:
                stats['properly_paired'] = int(line.split()[0])

        stats['status'] = 'success'
        logger.info(f"Flagstat for {bam_file.name}: {stats.get('total', 0)} total reads, "
                   f"{stats.get('mapped_pct', 0):.1f}% mapped")
        return stats

    except FileNotFoundError:
        logger.error("samtools not found in PATH")
        return {'status': 'error', 'error': 'samtools not found. Install with: conda install -c bioconda samtools'}
    except subprocess.TimeoutExpired:
        logger.error("samtools flagstat timed out")
        return {'status': 'error', 'error': 'samtools flagstat timed out (>5 minutes)'}
    except Exception as e:
        logger.exception("Unexpected error running flagstat")
        return {'status': 'error', 'error': str(e)}


def analyze_rna_type_distribution(bam_file: Path, annotation_file: Optional[Path] = None) -> Dict:
    """
    Analyze distribution of reads across RNA types.

    Classifies reads into RNA type categories based on read length. This uses
    empirical length cutoffs as a proxy for RNA type (miRNA ~18-23nt, piRNA ~24-32nt, etc.).
    For accurate classification, alignment to RNA-specific databases is recommended.

    Args:
        bam_file: Path to BAM file.
        annotation_file: Optional GFF/GTF annotation file (currently unused,
                        reserved for future enhancement).

    Returns:
        Dictionary with keys:
            - status: 'success' or 'error'
            - error: Error message if status is 'error'
            - categories: Dict mapping RNA type category to read count:
                - 'miRNA-like (18-23nt)': count
                - 'piRNA-like (24-32nt)': count
                - 'tRNA-fragment-like (33-40nt)': count
                - 'Other': count
    """
    if not PYSAM_AVAILABLE:
        logger.error("pysam not installed")
        return {'status': 'error', 'error': 'pysam not installed'}

    length_categories = {
        'miRNA-like (18-23nt)': 0,
        'piRNA-like (24-32nt)': 0,
        'tRNA-fragment-like (33-40nt)': 0,
        'Other': 0
    }

    try:
        samfile = pysam.AlignmentFile(str(bam_file), "rb")

        for read in samfile.fetch(until_eof=True):
            if read.is_unmapped:
                continue

            length = read.query_length

            # Exclusive categorization (priority-based, no double-counting)
            if 18 <= length <= 23:
                length_categories['miRNA-like (18-23nt)'] += 1
            elif 24 <= length <= 32:
                length_categories['piRNA-like (24-32nt)'] += 1
            elif 33 <= length <= 40:
                length_categories['tRNA-fragment-like (33-40nt)'] += 1
            else:
                length_categories['Other'] += 1

        samfile.close()

        logger.info(f"RNA type distribution analysis complete for {bam_file.name}")
        return {
            'status': 'success',
            'categories': length_categories
        }

    except FileNotFoundError:
        logger.error(f"BAM file not found: {bam_file}")
        return {'status': 'error', 'error': f'BAM file not found: {bam_file}'}
    except ValueError as e:
        logger.error(f"Invalid BAM file: {e}")
        return {'status': 'error', 'error': f'Invalid BAM file: {e}'}
    except Exception as e:
        logger.exception(f"Error analyzing {bam_file}")
        return {'status': 'error', 'error': f'Unexpected error analyzing {bam_file}: {e}'}
