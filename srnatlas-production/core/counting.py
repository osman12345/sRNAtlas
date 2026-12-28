"""
Core counting module for sRNAtlas.

Pure business logic for extracting and processing read counts from BAM files
without any UI framework dependencies. Handles BAM validation, count extraction,
multi-mapper handling, count matrix operations, and multiple counting strategies:

- PER_ENTRY: Each FASTA reference entry is a feature (default for miRBase/PmiREN).
- COORDINATE: GFF3/GTF annotation-based counting (featureCounts-like).
- CLUSTER: De-novo locus discovery from genomic alignments (ShortStack-style).
- isomiR detection with mirGFF3 output for miRNA variant analysis.
"""

import logging
import re
import subprocess
from pathlib import Path
from typing import List, Optional, Tuple, Callable, Dict, Any
from collections import defaultdict
from dataclasses import dataclass, field

import pandas as pd
import numpy as np

try:
    import pysam
except ImportError:
    pysam = None

logger = logging.getLogger(__name__)


# Counting mode constants
COUNTING_MODE_ALL = "all"
COUNTING_MODE_UNIQUE = "unique_only"
COUNTING_MODE_FRACTIONAL = "fractional"
COUNTING_MODE_PRIMARY = "primary_only"

COUNTING_MODES = {
    COUNTING_MODE_ALL: "All alignments (count multi-mappers fully)",
    COUNTING_MODE_UNIQUE: "Unique only (ignore multi-mappers)",
    COUNTING_MODE_FRACTIONAL: "Fractional (1/n weight for n alignments)",
    COUNTING_MODE_PRIMARY: "Primary only (use SAM primary flag)"
}


def validate_bam_before_counting(bam_file: Path) -> Tuple[bool, str]:
    """
    Validate BAM file integrity before attempting to read counts.

    Performs multiple validation checks:
    1. File existence and non-zero size
    2. BGZF magic bytes (gzip format)
    3. samtools quickcheck (if available)
    4. pysam readability test (reads first 100 records)

    Args:
        bam_file: Path to BAM file to validate.

    Returns:
        Tuple of (is_valid: bool, error_message: str). If valid, error_message is empty string.
    """
    # Check file exists
    if not bam_file.exists():
        msg = f"BAM file not found: {bam_file}"
        logger.warning(msg)
        return False, msg

    # Check file has content
    try:
        file_size = bam_file.stat().st_size
        if file_size == 0:
            msg = "BAM file is empty"
            logger.warning(msg)
            return False, msg
    except OSError as e:
        msg = f"Cannot stat BAM file: {e}"
        logger.warning(msg)
        return False, msg

    # Check BAM magic bytes (BGZF compressed)
    try:
        with open(bam_file, 'rb') as f:
            header = f.read(4)
            if header[:2] != b'\x1f\x8b':
                msg = "Invalid BAM file format (not BGZF compressed)"
                logger.warning(msg)
                return False, msg
    except Exception as e:
        msg = f"Cannot read BAM file: {e}"
        logger.warning(msg)
        return False, msg

    # Try samtools quickcheck if available
    try:
        result = subprocess.run(
            ['samtools', 'quickcheck', str(bam_file)],
            capture_output=True,
            text=True,
            timeout=30
        )
        if result.returncode != 0:
            msg = f"BAM file is corrupted: {result.stderr or 'quickcheck failed'}"
            logger.warning(msg)
            return False, msg
    except FileNotFoundError:
        logger.debug("samtools not available, skipping quickcheck")
    except subprocess.TimeoutExpired:
        msg = "BAM validation timed out"
        logger.warning(msg)
        return False, msg

    # Try to read BAM with pysam to catch BGZF errors
    if pysam is None:
        logger.warning("pysam not available, skipping readability check")
        return True, ""

    try:
        with pysam.AlignmentFile(str(bam_file), "rb") as bam:
            # Try to read first 100 reads to verify file is readable
            read_count = 0
            for read in bam:
                read_count += 1
                if read_count >= 100:
                    break
            if read_count == 0:
                msg = "BAM file contains no reads"
                logger.warning(msg)
                return False, msg
    except Exception as e:
        error_str = str(e)
        if 'BGZF' in error_str or 'bgzf' in error_str.lower():
            msg = f"BAM file is corrupted (BGZF error). Delete and re-run alignment."
        else:
            msg = f"Cannot read BAM file with pysam: {e}"
        logger.warning(msg)
        return False, msg

    logger.debug(f"BAM validation passed: {bam_file}")
    return True, ""


def count_reads_from_bam(
    bam_file: Path,
    annotation_file: Optional[Path] = None,
    count_mode: str = COUNTING_MODE_ALL,
    min_mapq: int = 0
) -> pd.DataFrame:
    """
    Extract read counts from a single BAM file.

    Reads alignments from a BAM file and aggregates counts by reference sequence
    (RNA ID). Handles multiple counting modes for dealing with multi-mapping reads.

    Args:
        bam_file: Path to sorted BAM file.
        annotation_file: Optional path to annotation file (currently unused, for API compatibility).
        count_mode: How to handle multi-mappers:
            - "all": Count all alignments (default, inflates multi-mapper counts)
            - "unique_only": Only count reads with MAPQ > threshold
            - "fractional": Each read contributes 1/n to each of n alignments
            - "primary_only": Only count primary alignments (SAM flag)
        min_mapq: Minimum mapping quality threshold (0 = include all).

    Returns:
        DataFrame with features (RNA IDs) as index and read counts as values.
        Returns empty DataFrame if no valid counts found.

    Raises:
        ValueError: If BAM file is invalid or counting fails.
    """
    if pysam is None:
        raise ImportError("pysam is required but not installed")

    # Validate BAM file first
    is_valid, error_msg = validate_bam_before_counting(bam_file)
    if not is_valid:
        raise ValueError(f"BAM validation failed: {error_msg}")

    logger.info(f"Counting reads from BAM: {bam_file}")

    counts = defaultdict(float)  # Use float for fractional counting
    stats = {
        'total_reads': 0,
        'mapped_reads': 0,
        'unmapped_reads': 0,
        'unique_reads': 0,
        'multi_mapped_reads': 0,
        'filtered_reads': 0,
    }

    try:
        with pysam.AlignmentFile(str(bam_file), "rb") as bam:
            # Check if BAM has any references
            if bam.nreferences == 0:
                raise ValueError('BAM file has no reference sequences. Check alignment reference.')

            # Iterate through all reads
            for read in bam:
                stats['total_reads'] += 1

                if read.is_unmapped:
                    stats['unmapped_reads'] += 1
                    continue

                stats['mapped_reads'] += 1

                # Get NH tag (number of hits) if available
                try:
                    nh = read.get_tag('NH')
                except KeyError:
                    nh = 1  # Assume unique if NH tag not present

                is_multi_mapper = nh > 1
                if is_multi_mapper:
                    stats['multi_mapped_reads'] += 1
                else:
                    stats['unique_reads'] += 1

                # Apply counting mode logic
                if count_mode == COUNTING_MODE_UNIQUE:
                    # Skip multi-mappers entirely
                    if is_multi_mapper or read.mapping_quality < min_mapq:
                        stats['filtered_reads'] += 1
                        continue
                    weight = 1.0

                elif count_mode == COUNTING_MODE_FRACTIONAL:
                    # Each alignment gets 1/NH weight
                    if read.mapping_quality < min_mapq:
                        stats['filtered_reads'] += 1
                        continue
                    weight = 1.0 / nh

                elif count_mode == COUNTING_MODE_PRIMARY:
                    # Only count primary alignments
                    if read.is_secondary or read.is_supplementary:
                        stats['filtered_reads'] += 1
                        continue
                    if read.mapping_quality < min_mapq:
                        stats['filtered_reads'] += 1
                        continue
                    weight = 1.0

                else:  # COUNTING_MODE_ALL (default)
                    # Count all alignments
                    if read.mapping_quality < min_mapq:
                        stats['filtered_reads'] += 1
                        continue
                    weight = 1.0

                # Get reference name (RNA ID from FASTA)
                if read.reference_id >= 0:
                    ref_name = bam.get_reference_name(read.reference_id)
                    counts[ref_name] += weight

        # Validate we got data
        if stats['total_reads'] == 0:
            raise ValueError('BAM file contains no reads')

        if stats['mapped_reads'] == 0:
            raise ValueError(
                f"BAM file has {stats['total_reads']} reads but none are mapped"
            )

        if len(counts) == 0:
            raise ValueError(
                f"No reads passed filters (mapped={stats['mapped_reads']}, "
                f"min_mapq={min_mapq}, mode={count_mode})"
            )

        # Convert to appropriate data type
        if count_mode != COUNTING_MODE_FRACTIONAL:
            counts = {k: int(v) for k, v in counts.items()}
        else:
            counts = {k: round(v, 4) for k, v in counts.items()}

        # Create DataFrame
        count_df = pd.DataFrame(list(counts.items()), columns=['feature_id', bam_file.stem])
        count_df = count_df.set_index('feature_id')

        logger.info(
            f"Extracted counts for {len(count_df)} features from {bam_file.stem}. "
            f"Mapped reads: {stats['mapped_reads']}, Alignment rate: "
            f"{100*stats['mapped_reads']/stats['total_reads']:.1f}%"
        )

        return count_df

    except Exception as e:
        error_msg = str(e)
        # Provide more helpful error messages
        if 'BGZF' in error_msg or 'bgzf' in error_msg.lower():
            error_msg = f"BAM file is corrupted or truncated. Try re-running alignment. Original error: {e}"
        elif 'truncated' in error_msg.lower():
            error_msg = f"BAM file appears to be truncated. Try re-running alignment. Original error: {e}"
        elif 'no index' in error_msg.lower():
            error_msg = f"BAM index missing. Re-run alignment to generate index. Original error: {e}"

        logger.error(f"Error counting reads from {bam_file}: {error_msg}")
        raise ValueError(error_msg) from e


def process_bam_files(
    bam_files: List[Path],
    annotation_file: Optional[Path] = None,
    count_mode: str = COUNTING_MODE_ALL,
    min_mapq: int = 0,
    progress_callback: Optional[Callable[[float, str], None]] = None
) -> pd.DataFrame:
    """
    Process multiple BAM files and create a merged count matrix.

    Counts reads from each BAM file independently, then merges them into
    a single count matrix with features as rows and samples as columns.

    Args:
        bam_files: List of sorted BAM file paths.
        annotation_file: Optional path to annotation file (for API compatibility).
        count_mode: Multi-mapper handling mode (see count_reads_from_bam).
        min_mapq: Minimum mapping quality threshold.
        progress_callback: Optional callback function called with (progress: float, message: str).

    Returns:
        DataFrame with features as rows, samples as columns, and read counts as values.
        Features are sorted by total abundance (descending), samples alphabetically.

    Raises:
        ValueError: If no valid counts could be extracted from any BAM file.
    """
    all_count_dfs = []

    for i, bam_file in enumerate(bam_files):
        # Extract sample name from filename
        sample_name = bam_file.stem.replace('_sorted', '').replace('_rnacentral', '')

        if progress_callback:
            progress_callback(i / len(bam_files), f"Processing {sample_name}...")

        try:
            count_df = count_reads_from_bam(bam_file, annotation_file, count_mode, min_mapq)
            # Rename column to sample name
            count_df.columns = [sample_name]
            all_count_dfs.append(count_df)
        except ValueError as e:
            logger.warning(f"Failed to count reads from {bam_file}: {e}")
            continue

    if not all_count_dfs:
        raise ValueError("No valid counts could be extracted from any BAM file")

    # Merge all count dataframes
    count_matrix = pd.concat(all_count_dfs, axis=1, sort=True)
    count_matrix = count_matrix.fillna(0)

    # Convert to appropriate data type
    if count_mode != COUNTING_MODE_FRACTIONAL:
        count_matrix = count_matrix.astype(int)
    else:
        count_matrix = count_matrix.round(4)

    # Sort rows by total counts (most abundant first)
    count_matrix['_total'] = count_matrix.sum(axis=1)
    count_matrix = count_matrix.sort_values('_total', ascending=False)
    count_matrix = count_matrix.drop('_total', axis=1)

    # Sort columns (samples) alphabetically
    count_matrix = count_matrix[sorted(count_matrix.columns)]

    logger.info(
        f"Created count matrix: {count_matrix.shape[0]} features × {count_matrix.shape[1]} samples"
    )

    return count_matrix


def annotate_count_matrix(
    count_matrix: pd.DataFrame,
    annotation_file: Path
) -> pd.DataFrame:
    """
    Merge count matrix with feature annotations.

    Loads annotations from file and merges with count matrix by feature ID.
    Annotations are expected to have a 'full_id' column matching count matrix index.

    Args:
        count_matrix: Count matrix with feature IDs as index.
        annotation_file: Path to annotation file (CSV/TSV with 'full_id' column).

    Returns:
        Count matrix with annotation columns appended.

    Raises:
        FileNotFoundError: If annotation file not found.
        ValueError: If annotation file missing required columns.
    """
    annotation_file = Path(annotation_file)
    if not annotation_file.exists():
        raise FileNotFoundError(f"Annotation file not found: {annotation_file}")

    logger.info(f"Loading annotations from {annotation_file}")

    # Detect delimiter
    with open(annotation_file, 'r') as f:
        first_line = f.readline()
        sep = '\t' if '\t' in first_line else ','

    # Load annotations
    annotations = pd.read_csv(annotation_file, sep=sep)

    # Verify required column
    if 'full_id' not in annotations.columns:
        raise ValueError(
            f"Annotation file must contain 'full_id' column. "
            f"Available columns: {list(annotations.columns)}"
        )

    # Reset count matrix index for merging
    counts_reset = count_matrix.reset_index()
    counts_reset.columns = ['full_id'] + list(count_matrix.columns)

    # Merge with annotations
    merged = counts_reset.merge(annotations, on='full_id', how='left')

    # Set index back to full_id
    merged = merged.set_index('full_id')

    logger.info(f"Annotated {len(merged)} features with columns: {list(annotations.columns)}")

    return merged


def filter_low_counts(
    count_matrix: pd.DataFrame,
    min_cpm: float = 0.5,
    min_samples: int = 2
) -> pd.DataFrame:
    """
    Filter out low-abundance features by CPM threshold.

    Removes features that don't meet minimum CPM (counts per million) threshold
    in at least min_samples samples. Improves statistical power for downstream
    analysis by removing noise.

    Args:
        count_matrix: Count matrix with features as rows, samples as columns.
        min_cpm: Minimum CPM threshold (default 0.5). Set to 0 to disable.
        min_samples: Minimum number of samples where feature must pass threshold
            (default 2). Must be <= number of samples.

    Returns:
        Filtered count matrix with low-abundance features removed.
    """
    # Auto-detect sample columns (numeric only)
    sample_cols = count_matrix.select_dtypes(include=[np.number]).columns.tolist()

    if not sample_cols:
        logger.warning("No numeric columns found in count matrix")
        return count_matrix.copy()

    logger.info(
        f"Filtering counts: min_cpm={min_cpm}, min_samples={min_samples}, "
        f"sample_cols={len(sample_cols)}"
    )

    # Calculate CPM
    lib_sizes = count_matrix[sample_cols].sum()
    cpm = count_matrix[sample_cols].div(lib_sizes) * 1e6

    # Apply filter: keep features that pass threshold in at least min_samples
    keep = (cpm >= min_cpm).sum(axis=1) >= min_samples
    filtered = count_matrix[keep].copy()

    n_removed = len(count_matrix) - len(filtered)
    logger.info(
        f"Filter removed {n_removed}/{len(count_matrix)} features "
        f"({100*n_removed/len(count_matrix):.1f}%). "
        f"{len(filtered)} features remain."
    )

    return filtered


def normalize_counts(
    count_matrix: pd.DataFrame,
    method: str = "cpm"
) -> pd.DataFrame:
    """
    Normalize read counts using specified method.

    Supports CPM (counts per million) and RPM (reads per million) normalization.
    Both methods divide each column by library size and scale to per-million reads.

    Args:
        count_matrix: Count matrix with features as rows, samples as columns.
        method: Normalization method:
            - "cpm": Counts per million (default)
            - "rpm": Reads per million (equivalent to CPM)

    Returns:
        Normalized count matrix with same shape as input.

    Raises:
        ValueError: If method not recognized.
    """
    if method not in ["cpm", "rpm"]:
        raise ValueError(f"Unknown normalization method: {method}. Use 'cpm' or 'rpm'.")

    logger.info(f"Normalizing counts using {method.upper()}")

    # Auto-detect sample columns
    sample_cols = count_matrix.select_dtypes(include=[np.number]).columns.tolist()

    if not sample_cols:
        logger.warning("No numeric columns found in count matrix")
        return count_matrix.copy()

    normalized = count_matrix.copy()

    # Calculate library sizes
    lib_sizes = count_matrix[sample_cols].sum()

    # Apply CPM/RPM normalization: divide by library size and multiply by 1e6
    normalized[sample_cols] = count_matrix[sample_cols].div(lib_sizes) * 1e6

    logger.info(f"Normalized {len(sample_cols)} samples using {method.upper()}")

    return normalized


# ═══════════════════════════════════════════════════════════════════════
# GFF3/GTF Annotation Parsing
# ═══════════════════════════════════════════════════════════════════════


@dataclass
class AnnotationFeature:
    """A single feature from a GFF3/GTF annotation file."""
    seqid: str
    source: str
    feature_type: str
    start: int          # 1-based inclusive
    end: int            # 1-based inclusive
    score: float
    strand: str         # +, -, .
    frame: str
    attributes: Dict[str, str] = field(default_factory=dict)
    feature_id: str = ""


def parse_gff3_attributes(attr_string: str) -> Dict[str, str]:
    """
    Parse GFF3 attribute column (key=value pairs separated by semicolons).

    Args:
        attr_string: GFF3 column 9 string.

    Returns:
        Dict of attribute key-value pairs.
    """
    attrs = {}
    if not attr_string or attr_string == ".":
        return attrs

    for pair in attr_string.strip().rstrip(";").split(";"):
        pair = pair.strip()
        if "=" in pair:
            key, value = pair.split("=", 1)
            # URL-decode common GFF3 encodings
            value = value.replace("%3B", ";").replace("%3D", "=").replace("%26", "&").replace("%2C", ",")
            attrs[key.strip()] = value.strip()
    return attrs


def parse_gtf_attributes(attr_string: str) -> Dict[str, str]:
    """
    Parse GTF attribute column (key "value" pairs separated by semicolons).

    Args:
        attr_string: GTF column 9 string.

    Returns:
        Dict of attribute key-value pairs.
    """
    attrs = {}
    if not attr_string or attr_string == ".":
        return attrs

    # GTF format: key "value"; key "value";
    for pair in attr_string.strip().rstrip(";").split(";"):
        pair = pair.strip()
        if not pair:
            continue
        # Match key "value" or key value
        match = re.match(r'(\S+)\s+"([^"]*)"', pair)
        if match:
            attrs[match.group(1)] = match.group(2)
        else:
            # Try key value (no quotes)
            parts = pair.split(None, 1)
            if len(parts) == 2:
                attrs[parts[0]] = parts[1].strip('"')
    return attrs


def load_annotation_file(
    annotation_path: Path,
    feature_types: Optional[List[str]] = None,
    attribute_id: str = "ID",
) -> List[AnnotationFeature]:
    """
    Load features from a GFF3 or GTF annotation file.

    Auto-detects format based on file extension and attribute syntax.
    Filters features by type if feature_types is specified.

    Args:
        annotation_path: Path to GFF3/GTF file.
        feature_types: List of feature types to include (e.g., ["exon", "gene"]).
            If None, includes all features.
        attribute_id: Attribute key to use as feature ID. Defaults to "ID" for
            GFF3, "gene_id" for GTF.

    Returns:
        List of AnnotationFeature objects, sorted by (seqid, start).

    Raises:
        FileNotFoundError: If annotation file does not exist.
        ValueError: If annotation file is empty or malformed.
    """
    annotation_path = Path(annotation_path)
    if not annotation_path.exists():
        raise FileNotFoundError(f"Annotation file not found: {annotation_path}")

    # Detect format from extension
    suffix = annotation_path.suffix.lower()
    if suffix == ".gz":
        # Handle .gff3.gz, .gtf.gz
        suffix = Path(annotation_path.stem).suffix.lower()

    is_gtf = suffix in (".gtf", ".gtf2")
    if is_gtf and attribute_id == "ID":
        attribute_id = "gene_id"

    features = []
    line_count = 0

    import gzip
    opener = gzip.open if str(annotation_path).endswith(".gz") else open

    with opener(annotation_path, "rt") as fh:
        for line in fh:
            line = line.strip()
            if not line or line.startswith("#"):
                continue

            parts = line.split("\t")
            if len(parts) < 9:
                continue

            line_count += 1
            ftype = parts[2]

            # Filter by feature type
            if feature_types and ftype not in feature_types:
                continue

            # Parse attributes
            if is_gtf:
                attrs = parse_gtf_attributes(parts[8])
            else:
                attrs = parse_gff3_attributes(parts[8])

            # Extract feature ID
            fid = attrs.get(attribute_id, "")
            if not fid:
                # Fallback: try common alternatives
                for alt_key in ("ID", "Name", "gene_id", "transcript_id"):
                    fid = attrs.get(alt_key, "")
                    if fid:
                        break
            if not fid:
                fid = f"{parts[0]}:{parts[3]}-{parts[4]}"

            try:
                score = float(parts[5]) if parts[5] != "." else 0.0
            except ValueError:
                score = 0.0

            features.append(AnnotationFeature(
                seqid=parts[0],
                source=parts[1],
                feature_type=ftype,
                start=int(parts[3]),
                end=int(parts[4]),
                score=score,
                strand=parts[6],
                frame=parts[7],
                attributes=attrs,
                feature_id=fid,
            ))

    if line_count == 0:
        raise ValueError(f"Annotation file is empty or contains only comments: {annotation_path}")

    # Sort by chromosome and position
    features.sort(key=lambda f: (f.seqid, f.start))

    logger.info(
        f"Loaded {len(features)} features from {annotation_path.name} "
        f"(filtered from {line_count} total lines)"
    )
    return features


def _build_interval_index(
    features: List[AnnotationFeature],
) -> Dict[str, List[AnnotationFeature]]:
    """
    Build a per-chromosome sorted feature index for interval overlap queries.

    Each chromosome's features are sorted by start position to enable the
    early-termination optimization in _find_overlapping_features.

    Args:
        features: List of AnnotationFeature objects.

    Returns:
        Dict mapping chromosome/seqid to sorted list of features.
    """
    index: Dict[str, List[AnnotationFeature]] = defaultdict(list)
    for feat in features:
        index[feat.seqid].append(feat)
    # Sort each chromosome's features by start position
    for chrom in index:
        index[chrom].sort(key=lambda f: f.start)
    return dict(index)


def _find_overlapping_features(
    chrom: str,
    start: int,
    end: int,
    strand: str,
    index: Dict[str, List[AnnotationFeature]],
    strand_specific: bool = True,
    min_overlap_frac: float = 0.0,
) -> List[AnnotationFeature]:
    """
    Find features that overlap a read's alignment interval.

    Uses binary search for efficient lookup on sorted intervals.

    Args:
        chrom: Chromosome/seqid name.
        start: 0-based alignment start.
        end: 0-based exclusive alignment end.
        strand: Read strand (+/-).
        index: Per-chromosome feature index from _build_interval_index.
        strand_specific: If True, only match features on same strand.
        min_overlap_frac: Minimum fraction of read length that must overlap
            feature (0.0 = any overlap).

    Returns:
        List of overlapping AnnotationFeature objects.
    """
    if chrom not in index:
        return []

    chrom_features = index[chrom]
    read_len = end - start
    hits = []

    # Binary search for first feature that could overlap
    # Features are sorted by start; we want features where feat.end > start
    import bisect
    # We need features where feat.start <= end and feat.end >= start (1-based)
    # Read coords are 0-based, feature coords are 1-based
    read_start_1based = start + 1
    read_end_1based = end

    for feat in chrom_features:
        if feat.start > read_end_1based:
            break  # Past the read, no more overlaps possible
        if feat.end < read_start_1based:
            continue  # Feature ends before read starts

        # Check strand
        if strand_specific and feat.strand != "." and strand != "." and feat.strand != strand:
            continue

        # Calculate overlap
        overlap_start = max(feat.start, read_start_1based)
        overlap_end = min(feat.end, read_end_1based)
        overlap_len = overlap_end - overlap_start + 1

        if overlap_len > 0:
            if min_overlap_frac > 0 and read_len > 0:
                if overlap_len / read_len < min_overlap_frac:
                    continue
            hits.append(feat)

    return hits


# ═══════════════════════════════════════════════════════════════════════
# Coordinate-Based Counting (featureCounts-like)
# ═══════════════════════════════════════════════════════════════════════


def count_reads_coordinate(
    bam_file: Path,
    annotation_path: Path,
    feature_types: Optional[List[str]] = None,
    attribute_id: str = "ID",
    count_mode: str = COUNTING_MODE_ALL,
    strand_specific: bool = True,
    min_overlap_frac: float = 0.0,
    min_mapq: int = 0,
) -> pd.DataFrame:
    """
    Count reads using GFF3/GTF coordinate-based annotation.

    Similar to featureCounts/htseq-count: reads are assigned to annotated
    features based on genomic coordinate overlap. Multi-feature overlaps
    are handled by assigning the read to all overlapping features (union mode).

    This is the appropriate strategy for genome-aligned BAMs where features
    are defined by genomic coordinates (e.g., ncRNA loci from Rfam, repeat
    elements, gene annotations).

    Args:
        bam_file: Path to sorted, indexed BAM file.
        annotation_path: Path to GFF3 or GTF annotation file.
        feature_types: Feature types to count (e.g., ["exon", "gene"]).
            If None, counts all feature types.
        attribute_id: Attribute key for feature identity (default "ID").
        count_mode: Multi-mapper handling mode.
        strand_specific: If True, only count reads on same strand as feature.
        min_overlap_frac: Minimum fraction of read that must overlap feature.
        min_mapq: Minimum mapping quality.

    Returns:
        DataFrame with feature IDs as index and counts as values.

    Raises:
        ImportError: If pysam not available.
        FileNotFoundError: If BAM or annotation file not found.
        ValueError: If BAM is invalid or no counts produced.
    """
    if pysam is None:
        raise ImportError("pysam is required for coordinate-based counting")

    # Validate BAM
    is_valid, error_msg = validate_bam_before_counting(bam_file)
    if not is_valid:
        raise ValueError(f"BAM validation failed: {error_msg}")

    # Load annotation
    features = load_annotation_file(annotation_path, feature_types, attribute_id)
    if not features:
        raise ValueError(f"No features loaded from annotation: {annotation_path}")

    feat_index = _build_interval_index(features)

    logger.info(
        f"Coordinate counting: {bam_file.name} against "
        f"{len(features)} features from {annotation_path.name}"
    )

    counts: Dict[str, float] = defaultdict(float)
    stats = {
        "total_reads": 0,
        "assigned_reads": 0,
        "unassigned_no_feature": 0,
        "unassigned_ambiguous": 0,
        "filtered_reads": 0,
    }

    with pysam.AlignmentFile(str(bam_file), "rb") as bam:
        for read in bam:
            stats["total_reads"] += 1

            if read.is_unmapped:
                continue
            if read.mapping_quality < min_mapq:
                stats["filtered_reads"] += 1
                continue

            # Get NH tag for multi-mapper weight
            try:
                nh = read.get_tag("NH")
            except KeyError:
                nh = 1

            # Determine weight based on counting mode
            if count_mode == COUNTING_MODE_UNIQUE and nh > 1:
                stats["filtered_reads"] += 1
                continue
            elif count_mode == COUNTING_MODE_FRACTIONAL:
                weight = 1.0 / nh
            elif count_mode == COUNTING_MODE_PRIMARY:
                if read.is_secondary or read.is_supplementary:
                    stats["filtered_reads"] += 1
                    continue
                weight = 1.0
            else:
                weight = 1.0

            # Get alignment coordinates
            chrom = bam.get_reference_name(read.reference_id)
            start = read.reference_start  # 0-based
            end = read.reference_end      # 0-based exclusive
            strand = "-" if read.is_reverse else "+"

            # Find overlapping features
            hits = _find_overlapping_features(
                chrom, start, end, strand, feat_index,
                strand_specific=strand_specific,
                min_overlap_frac=min_overlap_frac,
            )

            if not hits:
                stats["unassigned_no_feature"] += 1
                continue

            # Assign read to all overlapping features (union mode)
            # Weight is distributed equally among overlapping features
            # for multi-feature overlap to avoid double-counting
            per_feature_weight = weight / len(hits)
            for feat in hits:
                counts[feat.feature_id] += per_feature_weight

            stats["assigned_reads"] += 1

    if stats["total_reads"] == 0:
        raise ValueError("BAM file contains no reads")

    if not counts:
        raise ValueError(
            f"No reads assigned to any feature "
            f"(total={stats['total_reads']}, "
            f"no_feature={stats['unassigned_no_feature']})"
        )

    # Convert to int or keep float depending on mode
    if count_mode != COUNTING_MODE_FRACTIONAL:
        counts = {k: int(round(v)) for k, v in counts.items()}
    else:
        counts = {k: round(v, 4) for k, v in counts.items()}

    count_df = pd.DataFrame(
        list(counts.items()),
        columns=["feature_id", bam_file.stem],
    )
    count_df = count_df.set_index("feature_id")

    logger.info(
        f"Coordinate counting complete: {len(count_df)} features, "
        f"{stats['assigned_reads']}/{stats['total_reads']} reads assigned "
        f"({100*stats['assigned_reads']/max(1,stats['total_reads']):.1f}%), "
        f"{stats['unassigned_no_feature']} no feature"
    )

    return count_df


# ═══════════════════════════════════════════════════════════════════════
# Cluster-Based Counting (ShortStack-style)
# ═══════════════════════════════════════════════════════════════════════


@dataclass
class ReadCluster:
    """A de-novo genomic locus discovered from clustered read alignments."""
    cluster_id: str
    chrom: str
    start: int          # 0-based
    end: int            # 0-based exclusive
    strand: str
    read_count: float
    unique_reads: int
    dominant_size: int   # Most common read length in cluster
    size_distribution: Dict[int, int] = field(default_factory=dict)

    @property
    def length(self) -> int:
        return self.end - self.start

    def to_dict(self) -> Dict[str, Any]:
        return {
            "cluster_id": self.cluster_id,
            "chrom": self.chrom,
            "start": self.start,
            "end": self.end,
            "strand": self.strand,
            "length": self.length,
            "read_count": self.read_count,
            "unique_reads": self.unique_reads,
            "dominant_size": self.dominant_size,
            "size_distribution": self.size_distribution,
        }


def discover_read_clusters(
    bam_file: Path,
    merge_distance: int = 50,
    min_reads: int = 5,
    count_mode: str = COUNTING_MODE_ALL,
    min_mapq: int = 0,
    strand_specific: bool = True,
) -> List[ReadCluster]:
    """
    Discover de-novo genomic loci by clustering overlapping read alignments.

    Inspired by ShortStack's locus discovery algorithm:
    1. Reads are grouped by chromosome and strand
    2. Overlapping or nearby reads (within merge_distance) are merged
    3. Clusters with fewer than min_reads are discarded
    4. Each cluster records its size class distribution for sRNA classification

    This approach identifies novel sRNA-producing loci without prior annotation,
    which is essential for discovering new miRNAs, siRNAs (especially 24-nt
    hc-siRNAs in plants), and piRNA clusters.

    Args:
        bam_file: Path to sorted, indexed BAM file (genome-aligned).
        merge_distance: Maximum gap (bp) between reads to merge into one cluster.
        min_reads: Minimum reads per cluster to retain.
        count_mode: Multi-mapper handling mode.
        min_mapq: Minimum mapping quality.
        strand_specific: If True, cluster reads separately by strand.

    Returns:
        List of ReadCluster objects, sorted by (chrom, start).

    Raises:
        ImportError: If pysam not available.
        ValueError: If BAM is invalid.
    """
    if pysam is None:
        raise ImportError("pysam is required for cluster-based counting")

    is_valid, error_msg = validate_bam_before_counting(bam_file)
    if not is_valid:
        raise ValueError(f"BAM validation failed: {error_msg}")

    logger.info(f"Discovering read clusters from {bam_file.name}")

    # ── Phase 1: Collect read intervals per (chrom, strand) ──
    # For each read, store (start, end, weight, length)
    intervals: Dict[Tuple[str, str], List[Tuple[int, int, float, int]]] = defaultdict(list)

    with pysam.AlignmentFile(str(bam_file), "rb") as bam:
        for read in bam:
            if read.is_unmapped:
                continue
            if read.mapping_quality < min_mapq:
                continue

            try:
                nh = read.get_tag("NH")
            except KeyError:
                nh = 1

            if count_mode == COUNTING_MODE_UNIQUE and nh > 1:
                continue
            elif count_mode == COUNTING_MODE_FRACTIONAL:
                weight = 1.0 / nh
            elif count_mode == COUNTING_MODE_PRIMARY:
                if read.is_secondary or read.is_supplementary:
                    continue
                weight = 1.0
            else:
                weight = 1.0

            chrom = bam.get_reference_name(read.reference_id)
            start = read.reference_start
            end = read.reference_end
            strand = "-" if read.is_reverse else "+"
            read_len = read.query_length or (end - start)

            key = (chrom, strand) if strand_specific else (chrom, ".")
            intervals[key].append((start, end, weight, read_len))

    # ── Phase 2: Merge intervals into clusters ──
    clusters = []
    cluster_num = 0

    for (chrom, strand), reads in sorted(intervals.items()):
        if not reads:
            continue

        # Sort by start position
        reads.sort(key=lambda x: x[0])

        # Merge overlapping/nearby reads
        cluster_start = reads[0][0]
        cluster_end = reads[0][1]
        cluster_weight = reads[0][2]
        cluster_unique = 1
        size_dist: Dict[int, int] = defaultdict(int)
        size_dist[reads[0][3]] += 1

        for i in range(1, len(reads)):
            r_start, r_end, r_weight, r_len = reads[i]

            if r_start <= cluster_end + merge_distance:
                # Extend cluster
                cluster_end = max(cluster_end, r_end)
                cluster_weight += r_weight
                cluster_unique += 1
                size_dist[r_len] += 1
            else:
                # Emit current cluster if it passes threshold
                if cluster_unique >= min_reads:
                    cluster_num += 1
                    dominant = max(size_dist, key=size_dist.get) if size_dist else 0
                    clusters.append(ReadCluster(
                        cluster_id=f"Cluster_{cluster_num}",
                        chrom=chrom,
                        start=cluster_start,
                        end=cluster_end,
                        strand=strand,
                        read_count=round(cluster_weight, 4),
                        unique_reads=cluster_unique,
                        dominant_size=dominant,
                        size_distribution=dict(size_dist),
                    ))

                # Start new cluster
                cluster_start = r_start
                cluster_end = r_end
                cluster_weight = r_weight
                cluster_unique = 1
                size_dist = defaultdict(int)
                size_dist[r_len] += 1

        # Emit final cluster
        if cluster_unique >= min_reads:
            cluster_num += 1
            dominant = max(size_dist, key=size_dist.get) if size_dist else 0
            clusters.append(ReadCluster(
                cluster_id=f"Cluster_{cluster_num}",
                chrom=chrom,
                start=cluster_start,
                end=cluster_end,
                strand=strand,
                read_count=round(cluster_weight, 4),
                unique_reads=cluster_unique,
                dominant_size=dominant,
                size_distribution=dict(size_dist),
            ))

    clusters.sort(key=lambda c: (c.chrom, c.start))

    logger.info(
        f"Discovered {len(clusters)} read clusters from {bam_file.name} "
        f"(merge_distance={merge_distance}, min_reads={min_reads})"
    )

    return clusters


def count_reads_cluster(
    bam_file: Path,
    merge_distance: int = 50,
    min_reads: int = 5,
    count_mode: str = COUNTING_MODE_ALL,
    min_mapq: int = 0,
    strand_specific: bool = True,
) -> pd.DataFrame:
    """
    Count reads using de-novo cluster-based locus discovery.

    Wrapper around discover_read_clusters() that returns a count DataFrame
    compatible with the standard count matrix pipeline.

    Args:
        bam_file: Path to genome-aligned sorted BAM file.
        merge_distance: Max gap between reads to merge into cluster.
        min_reads: Min reads per cluster to retain.
        count_mode: Multi-mapper handling mode.
        min_mapq: Min mapping quality.
        strand_specific: Cluster reads by strand.

    Returns:
        DataFrame with cluster IDs as index and read counts.
    """
    clusters = discover_read_clusters(
        bam_file,
        merge_distance=merge_distance,
        min_reads=min_reads,
        count_mode=count_mode,
        min_mapq=min_mapq,
        strand_specific=strand_specific,
    )

    if not clusters:
        raise ValueError(f"No read clusters discovered from {bam_file}")

    # Build count DataFrame
    data = [(c.cluster_id, c.read_count) for c in clusters]
    count_df = pd.DataFrame(data, columns=["feature_id", bam_file.stem])
    count_df = count_df.set_index("feature_id")

    return count_df


def export_clusters_to_bed(
    clusters: List[ReadCluster],
    output_path: Path,
) -> Path:
    """
    Export read clusters to BED6 format for genome browser visualization.

    Args:
        clusters: List of ReadCluster objects.
        output_path: Path to write BED file.

    Returns:
        Path to written BED file.
    """
    output_path = Path(output_path)
    output_path.parent.mkdir(parents=True, exist_ok=True)

    with open(output_path, "w") as fh:
        for cluster in clusters:
            # BED6: chrom, start, end, name, score, strand
            fh.write(
                f"{cluster.chrom}\t{cluster.start}\t{cluster.end}\t"
                f"{cluster.cluster_id}\t{int(cluster.read_count)}\t"
                f"{cluster.strand}\n"
            )

    logger.info(f"Exported {len(clusters)} clusters to {output_path}")
    return output_path


# ═══════════════════════════════════════════════════════════════════════
# isomiR Detection and mirGFF3 Output
# ═══════════════════════════════════════════════════════════════════════


@dataclass
class IsomiRVariant:
    """
    A single isomiR variant detected from aligned reads.

    Follows the mirGFF3 specification for miRNA variant annotation.
    See: https://github.com/miRTop/mirGFF3
    """
    mirna_id: str           # Parent mature miRNA ID (e.g. hsa-miR-21-5p)
    variant_type: str       # iso_5p, iso_3p, iso_add3p, iso_snv, ref
    read_sequence: str      # Actual read sequence
    reference_sequence: str # Expected mature sequence
    count: float            # Read count (may be fractional)
    offset_5p: int          # 5' offset (negative = trimmed, positive = extended)
    offset_3p: int          # 3' offset (negative = trimmed, positive = extended)
    additions_3p: str       # Non-templated 3' additions (e.g. "A", "AA", "")
    snv_positions: List[int] = field(default_factory=list)  # 0-based SNV positions
    snv_changes: List[str] = field(default_factory=list)    # e.g. ["A>G"]
    uid: str = ""           # Unique identifier for this variant

    def to_mirgff3_variant_string(self) -> str:
        """
        Generate the mirGFF3 Variant attribute string.

        Returns:
            Variant string following mirGFF3 spec (e.g., "iso_5p:-1,iso_3p:+2").
        """
        parts = []
        if self.offset_5p != 0:
            sign = "+" if self.offset_5p > 0 else ""
            parts.append(f"iso_5p:{sign}{self.offset_5p}")
        if self.offset_3p != 0:
            sign = "+" if self.offset_3p > 0 else ""
            parts.append(f"iso_3p:{sign}{self.offset_3p}")
        if self.additions_3p:
            parts.append(f"iso_add3p:{self.additions_3p}")
        for i, change in enumerate(self.snv_changes):
            pos = self.snv_positions[i] if i < len(self.snv_positions) else 0
            parts.append(f"iso_snv:{pos}{change}")

        return ",".join(parts) if parts else "ref"


def detect_isomirs(
    bam_file: Path,
    mature_fasta: Path,
    count_mode: str = COUNTING_MODE_ALL,
    min_mapq: int = 0,
    max_mismatches: int = 1,
) -> Tuple[List[IsomiRVariant], Dict[str, float]]:
    """
    Detect isomiR variants from reads aligned to mature miRNA sequences.

    Compares each aligned read against its target mature miRNA reference
    to classify variants by type: 5' trimming/extension, 3' trimming/extension,
    non-templated 3' additions, and internal SNVs.

    This function expects BAM files aligned to a mature miRNA FASTA where each
    reference entry is a single mature miRNA. The read alignment coordinates
    relative to the reference reveal isomiR offsets.

    Args:
        bam_file: Path to BAM aligned against mature miRNA reference.
        mature_fasta: Path to the mature miRNA FASTA used for alignment.
        count_mode: Multi-mapper handling mode.
        min_mapq: Minimum mapping quality.
        max_mismatches: Max mismatches allowed (reads with more are skipped).

    Returns:
        Tuple of:
            - List of IsomiRVariant objects (one per unique variant per miRNA).
            - Dict mapping miRNA ID → total canonical count.

    Raises:
        ImportError: If pysam not available.
        ValueError: If BAM or FASTA is invalid.
    """
    if pysam is None:
        raise ImportError("pysam is required for isomiR detection")

    is_valid, error_msg = validate_bam_before_counting(bam_file)
    if not is_valid:
        raise ValueError(f"BAM validation failed: {error_msg}")

    # Load reference sequences from FASTA
    ref_seqs: Dict[str, str] = {}
    if not mature_fasta.exists():
        raise FileNotFoundError(f"Mature miRNA FASTA not found: {mature_fasta}")

    with pysam.FastaFile(str(mature_fasta)) as fasta:
        for ref_name in fasta.references:
            ref_seqs[ref_name] = fasta.fetch(ref_name).upper()

    logger.info(
        f"isomiR detection: {bam_file.name} against "
        f"{len(ref_seqs)} mature miRNA references"
    )

    # Track variants: key = (mirna_id, read_sequence)
    variant_counts: Dict[Tuple[str, str], float] = defaultdict(float)
    variant_info: Dict[Tuple[str, str], Dict] = {}
    canonical_counts: Dict[str, float] = defaultdict(float)

    with pysam.AlignmentFile(str(bam_file), "rb") as bam:
        for read in bam:
            if read.is_unmapped:
                continue
            if read.mapping_quality < min_mapq:
                continue

            try:
                nh = read.get_tag("NH")
            except KeyError:
                nh = 1

            # Counting mode
            if count_mode == COUNTING_MODE_UNIQUE and nh > 1:
                continue
            elif count_mode == COUNTING_MODE_FRACTIONAL:
                weight = 1.0 / nh
            elif count_mode == COUNTING_MODE_PRIMARY:
                if read.is_secondary or read.is_supplementary:
                    continue
                weight = 1.0
            else:
                weight = 1.0

            # Get alignment info
            mirna_id = bam.get_reference_name(read.reference_id)
            ref_seq = ref_seqs.get(mirna_id, "")
            if not ref_seq:
                continue

            read_seq = read.query_sequence
            if not read_seq:
                continue
            read_seq = read_seq.upper()

            # Check mismatch count via NM tag or MD tag
            try:
                nm = read.get_tag("NM")
            except KeyError:
                nm = 0
            if nm > max_mismatches:
                continue

            # Calculate 5' and 3' offsets
            ref_len = len(ref_seq)
            align_start = read.reference_start   # 0-based start on reference
            align_end = read.reference_end        # 0-based exclusive end

            offset_5p = -align_start  # negative if read starts after ref start (5' trimmed)
            # Actually: if align_start > 0, read missed the 5' end (trimmed)
            # offset_5p < 0 means trimmed; > 0 means extended
            offset_5p = -align_start

            offset_3p = (align_end - ref_len)  # positive if extends past ref end

            # Detect non-templated 3' additions
            additions_3p = ""
            if read.query_length and align_end < read.query_length:
                # Soft-clipped bases at 3' end could be NTAs
                cigar = read.cigartuples
                if cigar and cigar[-1][0] == 4:  # SOFT_CLIP at end
                    clip_len = cigar[-1][1]
                    additions_3p = read_seq[-clip_len:]

            # Detect internal SNVs using MD tag
            snv_positions = []
            snv_changes = []
            try:
                md_tag = read.get_tag("MD")
                _parse_md_for_snvs(md_tag, read_seq, align_start, snv_positions, snv_changes)
            except KeyError:
                pass

            # Classify variant
            is_canonical = (
                offset_5p == 0
                and offset_3p == 0
                and not additions_3p
                and not snv_changes
            )

            variant_key = (mirna_id, read_seq)
            variant_counts[variant_key] += weight

            if is_canonical:
                canonical_counts[mirna_id] += weight

            if variant_key not in variant_info:
                if is_canonical:
                    vtype = "ref"
                elif offset_5p != 0:
                    vtype = "iso_5p"
                elif additions_3p:
                    vtype = "iso_add3p"
                elif offset_3p != 0:
                    vtype = "iso_3p"
                elif snv_changes:
                    vtype = "iso_snv"
                else:
                    vtype = "ref"

                variant_info[variant_key] = {
                    "variant_type": vtype,
                    "offset_5p": offset_5p,
                    "offset_3p": offset_3p,
                    "additions_3p": additions_3p,
                    "snv_positions": snv_positions,
                    "snv_changes": snv_changes,
                    "reference_sequence": ref_seq,
                }

    # Build IsomiRVariant list
    variants = []
    for (mirna_id, read_seq), count in sorted(
        variant_counts.items(), key=lambda x: -x[1]
    ):
        info = variant_info[(mirna_id, read_seq)]
        variants.append(IsomiRVariant(
            mirna_id=mirna_id,
            variant_type=info["variant_type"],
            read_sequence=read_seq,
            reference_sequence=info["reference_sequence"],
            count=round(count, 4),
            offset_5p=info["offset_5p"],
            offset_3p=info["offset_3p"],
            additions_3p=info["additions_3p"],
            snv_positions=info["snv_positions"],
            snv_changes=info["snv_changes"],
            uid=f"{mirna_id}_{read_seq[:20]}",
        ))

    logger.info(
        f"isomiR detection complete: {len(variants)} unique variants "
        f"across {len(set(v.mirna_id for v in variants))} miRNAs"
    )

    return variants, dict(canonical_counts)


def _parse_md_for_snvs(
    md_tag: str,
    read_seq: str,
    align_start: int,
    snv_positions: List[int],
    snv_changes: List[str],
) -> None:
    """
    Parse MD tag to extract single-nucleotide variant positions.

    MD tag format: concatenation of match lengths, mismatches (ref base),
    and deletions (^bases). Example: "10A5^CG3" means 10 matches, then
    A→read_base mismatch, 5 matches, CG deletion, 3 matches.

    Args:
        md_tag: MD tag string from BAM alignment.
        read_seq: Read sequence string.
        align_start: 0-based alignment start on reference.
        snv_positions: List to append SNV positions (0-based on read).
        snv_changes: List to append SNV change strings (e.g., "A>G").
    """
    read_pos = 0
    i = 0
    md_str = str(md_tag)

    while i < len(md_str):
        # Match numbers (matched bases)
        if md_str[i].isdigit():
            num_str = ""
            while i < len(md_str) and md_str[i].isdigit():
                num_str += md_str[i]
                i += 1
            read_pos += int(num_str)

        # Deletion from reference (^bases)
        elif md_str[i] == "^":
            i += 1
            while i < len(md_str) and md_str[i].isalpha():
                i += 1
            # Deletions don't consume read bases

        # Mismatch (single base)
        elif md_str[i].isalpha():
            ref_base = md_str[i]
            if read_pos < len(read_seq):
                read_base = read_seq[read_pos]
                snv_positions.append(read_pos)
                snv_changes.append(f"{ref_base}>{read_base}")
            read_pos += 1
            i += 1

        else:
            i += 1


def write_mirgff3(
    variants: List[IsomiRVariant],
    output_path: Path,
    source: str = "sRNAtlas",
    genome_build: str = "",
) -> Path:
    """
    Write isomiR variants in mirGFF3 format.

    mirGFF3 is the community-standard format for miRNA/isomiR annotation,
    developed by miRTop (https://github.com/miRTop/mirGFF3). This format
    enables cross-tool interoperability for miRNA variant analysis.

    Args:
        variants: List of IsomiRVariant objects.
        output_path: Path to write mirGFF3 file.
        source: Source tool identifier (column 2 in GFF3).
        genome_build: Genome assembly used (e.g., "GRCh38").

    Returns:
        Path to written mirGFF3 file.
    """
    output_path = Path(output_path)
    output_path.parent.mkdir(parents=True, exist_ok=True)

    with open(output_path, "w") as fh:
        # Header
        fh.write("## mirGFF3\n")
        fh.write(f"## source-ontology: {source}\n")
        if genome_build:
            fh.write(f"## genome-build-id: {genome_build}\n")
        fh.write("## tool: sRNAtlas\n")
        fh.write("#\n")

        for variant in variants:
            # GFF3 columns: seqid source type start end score strand frame attributes
            # For mirGFF3, seqid is the precursor/mature ID
            attrs = (
                f"Read={variant.read_sequence};"
                f"UID={variant.uid};"
                f"Name={variant.mirna_id};"
                f"Parent={variant.mirna_id};"
                f"Variant={variant.to_mirgff3_variant_string()};"
                f"Expression={variant.count};"
                f"Filter=Pass"
            )

            fh.write(
                f"{variant.mirna_id}\t{source}\tisomiR\t"
                f"1\t{len(variant.read_sequence)}\t"
                f"{variant.count}\t+\t.\t{attrs}\n"
            )

    logger.info(f"Wrote {len(variants)} isomiR variants to {output_path}")
    return output_path


def summarize_isomirs(
    variants: List[IsomiRVariant],
) -> pd.DataFrame:
    """
    Summarize isomiR variants into a per-miRNA count table.

    Produces a DataFrame where each row is a miRNA and columns include
    canonical count, total count, and counts per variant type.

    Args:
        variants: List of IsomiRVariant objects.

    Returns:
        DataFrame with miRNA IDs as index and isomiR summary columns.
    """
    summary: Dict[str, Dict[str, float]] = defaultdict(
        lambda: {
            "canonical_count": 0.0,
            "iso_5p_count": 0.0,
            "iso_3p_count": 0.0,
            "iso_add3p_count": 0.0,
            "iso_snv_count": 0.0,
            "total_count": 0.0,
            "unique_variants": 0,
        }
    )

    for v in variants:
        entry = summary[v.mirna_id]
        entry["total_count"] += v.count
        entry["unique_variants"] += 1

        if v.variant_type == "ref":
            entry["canonical_count"] += v.count
        elif v.variant_type == "iso_5p":
            entry["iso_5p_count"] += v.count
        elif v.variant_type == "iso_3p":
            entry["iso_3p_count"] += v.count
        elif v.variant_type == "iso_add3p":
            entry["iso_add3p_count"] += v.count
        elif v.variant_type == "iso_snv":
            entry["iso_snv_count"] += v.count

    df = pd.DataFrame.from_dict(summary, orient="index")
    df.index.name = "mirna_id"

    # Add derived columns
    df["canonical_fraction"] = (
        df["canonical_count"] / df["total_count"].replace(0, np.nan)
    ).fillna(0).round(4)

    # Sort by total count descending
    df = df.sort_values("total_count", ascending=False)

    return df
