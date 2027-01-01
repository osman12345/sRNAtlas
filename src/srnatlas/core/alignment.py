"""
Core Alignment Module for sRNAtlas

Pure business logic for Bowtie alignment optimized for small RNA sequences.
No Streamlit dependencies. Uses only: subprocess, pathlib, typing, logging, numpy, pandas.
"""

import gzip
import logging
import subprocess
import tempfile
import threading
from pathlib import Path
from typing import List, Dict, Optional, Callable
import numpy as np
import pandas as pd
from Bio import SeqIO

from .alignments import annotate_sam

logger = logging.getLogger(__name__)

ALIGNMENT_TIMEOUT = 7200  # seconds


def check_bowtie_installed() -> bool:
    """
    Check if bowtie is installed and available in PATH.

    Returns:
        bool: True if bowtie is available, False otherwise.
    """
    try:
        result = subprocess.run(
            ['bowtie', '--version'],
            capture_output=True,
            text=True, errors='replace',
            timeout=10
        )
        return result.returncode == 0
    except (FileNotFoundError, subprocess.TimeoutExpired):
        return False
    except Exception as e:
        logger.debug(f"Error checking bowtie: {e}")
        return False


def check_samtools_installed() -> bool:
    """
    Check if samtools is installed and available in PATH.

    Returns:
        bool: True if samtools is available, False otherwise.
    """
    try:
        result = subprocess.run(
            ['samtools', '--version'],
            capture_output=True,
            text=True, errors='replace',
            timeout=10
        )
        return result.returncode == 0
    except (FileNotFoundError, subprocess.TimeoutExpired):
        return False
    except Exception as e:
        logger.debug(f"Error checking samtools: {e}")
        return False


def validate_bam_file(bam_file: Path) -> Dict:
    """
    Validate a BAM file is properly formatted and not corrupted.

    Checks:
    - File exists and has content
    - BAM magic bytes (BGZF gzip header)
    - samtools quickcheck validation
    - Read count via samtools idxstats

    Args:
        bam_file: Path to BAM file

    Returns:
        dict: {
            'valid': bool,
            'error': str or None,
            'read_count': int
        }
    """
    result = {
        'valid': False,
        'error': None,
        'read_count': 0
    }

    try:
        # Check file exists and has content
        if not bam_file.exists():
            result['error'] = "BAM file does not exist"
            return result

        if bam_file.stat().st_size == 0:
            result['error'] = "BAM file is empty"
            return result

        # Check BAM magic bytes (should start with gzip header for BGZF)
        with open(bam_file, 'rb') as f:
            header = f.read(4)
            if header[:2] != b'\x1f\x8b':
                result['error'] = "Invalid BAM file (not BGZF compressed)"
                return result

        # Use samtools quickcheck if available
        quickcheck = subprocess.run(
            ['samtools', 'quickcheck', str(bam_file)],
            capture_output=True,
            text=True, errors='replace',
            timeout=60
        )

        if quickcheck.returncode != 0:
            result['error'] = f"BAM file failed quickcheck: {quickcheck.stderr}"
            return result

        # Count reads via idxstats (requires .bai index, very fast)
        idxstats_result = subprocess.run(
            ['samtools', 'idxstats', str(bam_file)],
            capture_output=True,
            text=True, errors='replace',
            timeout=60
        )

        if idxstats_result.returncode == 0:
            read_count = 0
            for line in idxstats_result.stdout.strip().split('\n'):
                if not line:
                    continue
                parts = line.split('\t')
                if len(parts) >= 3:
                    try:
                        read_count += int(parts[2])  # mapped reads
                    except ValueError:
                        pass
            result['read_count'] = read_count
            result['valid'] = True
        else:
            result['error'] = f"Failed to count reads: {idxstats_result.stderr}"

    except subprocess.TimeoutExpired:
        result['error'] = "BAM validation timed out"
    except Exception as e:
        result['error'] = str(e)

    return result


def sample_name_from_fastq(fastq_file: Path) -> str:
    """Sample name used for output files: the file name without FASTQ extensions."""
    name = Path(fastq_file).stem
    for ext in ('.fastq', '.fq', '.gz'):
        name = name.removesuffix(ext)
    return name


def prepare_reference(source: Path, output: Path) -> int:
    """
    Write a DNA-alphabet, uncompressed copy of a reference FASTA for indexing.

    miRBase files use U, which bowtie-build does not treat as T.

    Returns:
        Number of sequences written.

    Raises:
        ValueError: If the file has no sequences or repeats a sequence name.
    """
    source, output = Path(source), Path(output)
    output.parent.mkdir(parents=True, exist_ok=True)
    seen = set()
    opener = gzip.open if source.suffix == '.gz' else open
    with opener(source, 'rt') as handle, open(output, 'w') as out:
        for record in SeqIO.parse(handle, 'fasta'):
            if record.id in seen:
                raise ValueError(f"Duplicate sequence name in reference: {record.id}")
            seen.add(record.id)
            out.write(f">{record.id}\n{str(record.seq).upper().replace('U', 'T')}\n")
    if not seen:
        raise ValueError("The reference FASTA contains no sequences")
    return len(seen)


def build_bowtie_index(
    fasta_file: Path,
    output_prefix: Path,
    threads: int = 8,
    timeout: int = 3600
) -> Dict:
    """
    Build Bowtie index from FASTA file.

    Args:
        fasta_file: Path to reference FASTA
        output_prefix: Prefix for index files (e.g., /path/to/reference)
        threads: Number of threads for bowtie-build (default: 8)
        timeout: Seconds after which the build is stopped

    Returns:
        dict: {
            'status': 'success' or 'error',
            'index_prefix': str (path to index prefix),
            'message': str or error details
        }
    """
    if not isinstance(fasta_file, Path):
        fasta_file = Path(fasta_file)
    if not isinstance(output_prefix, Path):
        output_prefix = Path(output_prefix)

    if not fasta_file.exists():
        return {
            'status': 'error',
            'error': f"FASTA file does not exist: {fasta_file}"
        }

    # Ensure output directory exists
    output_prefix.parent.mkdir(parents=True, exist_ok=True)

    cmd = [
        'bowtie-build',
        '--threads', str(threads),
        str(fasta_file),
        str(output_prefix)
    ]

    try:
        logger.info(f"Building Bowtie index: {' '.join(cmd)}")
        result = subprocess.run(
            cmd,
            capture_output=True,
            text=True, errors='replace',
            timeout=timeout
        )

        if result.returncode == 0:
            logger.info(f"Index built successfully: {output_prefix}")
            return {
                'status': 'success',
                'index_prefix': str(output_prefix),
                'message': 'Index built successfully'
            }
        else:
            logger.error(f"Index build failed: {result.stderr}")
            return {
                'status': 'error',
                'error': result.stderr
            }

    except subprocess.TimeoutExpired:
        logger.error(f"Index building timed out after {timeout} seconds")
        return {
            'status': 'error',
            'error': f'Index building timed out after {timeout} seconds'
        }
    except Exception as e:
        logger.error(f"Index build exception: {e}")
        return {
            'status': 'error',
            'error': str(e)
        }


def parse_bowtie_log(log_text: str) -> Dict:
    """
    Parse Bowtie stderr output for alignment statistics.

    Expected Bowtie output format (varies by version):
        # reads processed: 1000000
        # reads with at least one alignment: 850000 (85.00%)
        # reads that failed to align: 100000 (10.00%)
        # reads with alignments suppressed due to -m: 50000 (5.00%)
        Reported 1234567 alignments

    Args:
        log_text: Bowtie stderr output

    Returns:
        dict: {
            'total_reads': int,
            'aligned_reads': int,
            'not_aligned': int,
            'suppressed': int,
            'alignment_rate': float (percentage),
            'total_alignments': int
        }
    """
    stats = {
        'total_reads': 0,
        'aligned_reads': 0,
        'not_aligned': 0,
        'suppressed': 0,
        'alignment_rate': 0.0,
        'total_alignments': 0
    }

    for line in log_text.split('\n'):
        line = line.strip()

        if 'reads processed:' in line:
            try:
                stats['total_reads'] = int(line.split(':')[1].strip())
            except (ValueError, IndexError):
                pass

        # Match both "at least one alignment" and "at least one reported alignment"
        elif 'reads with at least one' in line and 'alignment' in line:
            try:
                num_str = line.split(':')[1].split('(')[0].strip()
                stats['aligned_reads'] = int(num_str)
            except (ValueError, IndexError):
                pass

        elif 'reads that failed to align:' in line:
            try:
                num_str = line.split(':')[1].split('(')[0].strip()
                stats['not_aligned'] = int(num_str)
            except (ValueError, IndexError):
                pass

        elif 'alignments suppressed due to -m:' in line:
            try:
                num_str = line.split(':')[1].split('(')[0].strip()
                stats['suppressed'] = int(num_str)
            except (ValueError, IndexError):
                pass

        elif line.startswith('Reported') and 'alignments' in line:
            try:
                # "Reported 4151903 alignments"
                stats['total_alignments'] = int(line.split()[1])
            except (ValueError, IndexError):
                pass

    # Calculate alignment rate
    if stats['total_reads'] > 0:
        stats['alignment_rate'] = (stats['aligned_reads'] / stats['total_reads']) * 100

    return stats


def run_alignment(
    fastq_file: Path,
    index_prefix: Path,
    output_dir: Path,
    threads: int = 8,
    mismatches: int = 1,
    max_alignments: int = 50,
    suppress_multi: int = 0,
    report_all: bool = False,
    best_mode: bool = True,
    strata: bool = True,
    forward_only: bool = True
) -> Dict:
    """
    Run Bowtie alignment for a single sample.

    Pipes bowtie stdout directly to samtools sort to avoid writing intermediate
    SAM files. Threads are split between bowtie and samtools sort. BAM is indexed
    and the NH tag and secondary flag, which Bowtie 1 omits, are added on the way.

    Args:
        fastq_file: Path to FASTQ file
        index_prefix: Bowtie index prefix (path without .ebwt extension)
        output_dir: Output directory for BAM files
        threads: Total threads to use (split between bowtie and samtools)
        mismatches: Number of mismatches allowed (-v flag)
        max_alignments: Max alignments to report per read (-k flag)
        suppress_multi: Suppress reads with >m alignments (-m flag, 0=disabled)
        report_all: Report all alignments instead of limiting (-a flag)
        best_mode: Report alignments in best-to-worst order (--best flag)
        strata: Only report alignments in best stratum (--strata flag)
        forward_only: Align to the forward strand only (--norc flag). Correct for
            references made of RNA sequences (miRNA hairpins, ncRNA), where a
            reverse-strand hit is not expression of that RNA. Set to False when
            the reference is a genome.

    Returns:
        dict: {
            'sample': str,
            'status': 'success' or 'error',
            'bam_file': str (path to sorted BAM) or None,
            'unaligned_file': str (path to unaligned FASTQ) or None,
            'stats': dict (alignment statistics) or None,
            'bam_read_count': int (number of mapped reads) or 0,
            'error': str or None
        }
    """
    if not isinstance(fastq_file, Path):
        fastq_file = Path(fastq_file)
    if not isinstance(index_prefix, Path):
        index_prefix = Path(index_prefix)
    if not isinstance(output_dir, Path):
        output_dir = Path(output_dir)

    # Extract sample name
    sample_name = sample_name_from_fastq(fastq_file)

    output_dir.mkdir(parents=True, exist_ok=True)

    bam_file = output_dir / f"{sample_name}_sorted.bam"
    bam_index = output_dir / f"{sample_name}_sorted.bam.bai"
    log_file = output_dir / f"{sample_name}_alignment.log"
    unaligned_file = output_dir / f"{sample_name}_unaligned.fq"

    result = {
        'sample': sample_name,
        'status': 'pending',
        'bam_file': None,
        'unaligned_file': None,
        'stats': None,
        'bam_read_count': 0,
        'error': None
    }

    try:
        # Validate inputs
        if not fastq_file.exists():
            result['status'] = 'error'
            result['error'] = f"FASTQ file does not exist: {fastq_file}"
            return result

        # Build bowtie command
        # All options MUST come before positional arguments for Bowtie1
        cmd = ['bowtie']

        # Threading
        cmd.extend(['-p', str(threads)])

        # Mismatch settings: -v allows exactly n mismatches in the entire read
        cmd.extend(['-v', str(mismatches)])

        # Multi-mapping settings
        if report_all:
            cmd.append('-a')  # Report all alignments
        else:
            cmd.extend(['-k', str(max_alignments)])  # Report up to k alignments

        if suppress_multi > 0:
            cmd.extend(['-m', str(suppress_multi)])  # Suppress if >m alignments

        if best_mode:
            cmd.append('--best')  # Report alignments in best-to-worst order

        if strata:
            cmd.append('--strata')  # Only report best stratum (requires --best)

        if forward_only:
            cmd.append('--norc')

        # Output unaligned reads
        cmd.extend(['--un', str(unaligned_file)])

        # SAM output to stdout
        cmd.append('-S')

        # Positional arguments
        cmd.append(str(index_prefix))  # Index prefix
        cmd.append(str(fastq_file))    # Input FASTQ

        logger.info(f"Starting alignment for {sample_name}")

        # ── Pipeline: bowtie | samtools sort → sorted BAM ──
        # Bowtie writes SAM to stdout, stats to stderr.
        # Pipe directly to samtools sort to avoid writing intermediate SAM to disk.

        # Split threads between bowtie and samtools
        sort_threads = max(1, threads // 2)
        bowtie_threads = max(1, threads - sort_threads)

        # Update bowtie thread count for actual execution
        cmd_adjusted = []
        for i, arg in enumerate(cmd):
            if arg == '-p' and i + 1 < len(cmd):
                cmd_adjusted.append(arg)
                cmd_adjusted.append(str(bowtie_threads))
                # Skip next arg (it's the old thread count)
                continue
            elif i > 0 and cmd[i - 1] == '-p':
                continue  # Skip this arg, we already added bowtie_threads
            else:
                cmd_adjusted.append(arg)

        sort_cmd = [
            'samtools', 'sort',
            '-@', str(sort_threads),
            '-m', '1G',  # Allow samtools to use more RAM
            '-o', str(bam_file),
            '-'  # Read from stdin
        ]

        # bowtie -> annotate_sam (NH tag, secondary flag) -> samtools sort.
        # stderr goes to files so that neither process can block on a full pipe.
        timed_out = threading.Event()
        with tempfile.TemporaryFile() as bowtie_err, tempfile.TemporaryFile() as sort_err:
            bowtie_proc = subprocess.Popen(cmd_adjusted, stdout=subprocess.PIPE, stderr=bowtie_err)
            sort_proc = subprocess.Popen(sort_cmd, stdin=subprocess.PIPE, stderr=sort_err)

            def stop():
                timed_out.set()
                bowtie_proc.kill()
                sort_proc.kill()

            timer = threading.Timer(ALIGNMENT_TIMEOUT, stop)
            timer.start()
            try:
                annotate_sam(bowtie_proc.stdout, sort_proc.stdin)
                sort_proc.stdin.close()
            except BrokenPipeError:
                bowtie_proc.kill()  # samtools exited early; reported below
            except BaseException:
                bowtie_proc.kill()
                sort_proc.kill()
                raise
            finally:
                bowtie_proc.stdout.close()
                bowtie_proc.wait()
                sort_proc.wait()
                timer.cancel()
            bowtie_err.seek(0)
            sort_err.seek(0)
            bowtie_stderr = bowtie_err.read().decode('utf-8', errors='replace')
            sort_stderr = sort_err.read().decode('utf-8', errors='replace')

        if timed_out.is_set():
            result['status'] = 'error'
            result['error'] = 'Alignment timed out (exceeded 2 hours)'
            return result

        # Write alignment log
        with open(log_file, 'w') as log:
            log.write(f"Command: {' '.join(cmd_adjusted)} | {' '.join(sort_cmd)}\n\n")
            log.write("Bowtie Alignment Statistics:\n")
            log.write(bowtie_stderr)

        if sort_proc.returncode != 0:
            result['status'] = 'error'
            result['error'] = f"BAM sorting failed: {sort_stderr}"
            logger.error(f"SAM sorting failed for {sample_name}: {sort_stderr}")
            return result

        if bowtie_proc.returncode != 0:
            result['status'] = 'error'
            result['error'] = f"Bowtie alignment failed: {bowtie_stderr}"
            logger.error(f"Bowtie failed for {sample_name}: {bowtie_stderr}")
            return result

        # Parse alignment statistics
        stats = parse_bowtie_log(bowtie_stderr)

        # ── Index BAM ──
        index_result = subprocess.run(
            ['samtools', 'index', '-@', str(threads), str(bam_file)],
            capture_output=True,
            text=True, errors='replace',
            timeout=600
        )
        if index_result.returncode != 0:
            result['status'] = 'error'
            result['error'] = f"BAM indexing failed: {index_result.stderr}"
            logger.error(f"BAM indexing failed for {sample_name}: {index_result.stderr}")
            return result

        # Validate BAM file exists and has content
        if not bam_file.exists() or bam_file.stat().st_size == 0:
            result['status'] = 'error'
            result['error'] = "BAM file is missing or empty after sorting"
            logger.error(f"BAM validation failed for {sample_name}")
            return result

        # Build final result
        result['status'] = 'success'
        result['bam_file'] = str(bam_file)
        result['unaligned_file'] = str(unaligned_file) if unaligned_file.exists() else None
        result['stats'] = stats
        result['bam_read_count'] = stats['aligned_reads']

        logger.info(
            f"Alignment complete for {sample_name}: "
            f"{stats['aligned_reads']} reads mapped ({stats['alignment_rate']:.1f}%)"
        )

    except Exception as e:
        result['status'] = 'error'
        result['error'] = str(e)
        logger.exception(f"Alignment exception for {sample_name}: {e}")

    return result


def run_batch_alignment(
    fastq_files: List[Path],
    index_prefix: Path,
    output_dir: Path,
    threads: int = 8,
    progress_callback: Optional[Callable] = None,
    **alignment_kwargs
) -> Dict:
    """
    Run alignment for multiple FASTQ files with per-sample error isolation.

    Each sample is processed independently. If one fails, others continue.
    Progress callback receives (fraction_complete, status_message).

    Args:
        fastq_files: List of FASTQ file paths
        index_prefix: Bowtie index prefix
        output_dir: Output directory for BAM files
        threads: Threads per alignment job
        progress_callback: Optional callback(progress: float, message: str)
        **alignment_kwargs: Additional arguments to pass to run_alignment()

    Returns:
        dict: {
            'sample_name': result_dict,
            ...
        }
        Where each result_dict has keys: sample, status, bam_file, stats, error, etc.
    """
    results = {}
    total = len(fastq_files)

    if not isinstance(index_prefix, Path):
        index_prefix = Path(index_prefix)
    if not isinstance(output_dir, Path):
        output_dir = Path(output_dir)

    logger.info(f"Starting batch alignment of {total} samples")

    for i, fastq in enumerate(fastq_files):
        try:
            if not isinstance(fastq, Path):
                fastq = Path(fastq)

            sample_name = sample_name_from_fastq(fastq)

            # Update progress
            if progress_callback:
                progress_callback(
                    i / total,
                    f"Aligning {fastq.name}"
                )

            # Run alignment with per-sample error isolation
            try:
                result = run_alignment(
                    fastq,
                    index_prefix,
                    output_dir,
                    threads=threads,
                    **alignment_kwargs
                )
                results[sample_name] = result
            except Exception as e:
                # Isolate sample error, continue processing
                logger.error(f"Error aligning {sample_name}: {e}")
                results[sample_name] = {
                    'sample': sample_name,
                    'status': 'error',
                    'bam_file': None,
                    'unaligned_file': None,
                    'stats': None,
                    'bam_read_count': 0,
                    'error': str(e)
                }

        except Exception as e:
            logger.error(f"Unexpected error in batch processing: {e}")
            continue

    # Final progress update
    if progress_callback:
        progress_callback(1.0, "Batch alignment complete")

    # Summary logging
    successful = sum(1 for r in results.values() if r.get('status') == 'success')
    failed = sum(1 for r in results.values() if r.get('status') == 'error')
    logger.info(f"Batch alignment complete: {successful} successful, {failed} failed")

    return results
