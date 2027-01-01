"""
Core trimming module for sRNAtlas
Provides pure business logic for adapter trimming using Cutadapt
No Streamlit dependencies - uses only standard library, subprocess, pathlib, typing, logging, pandas
"""

import subprocess
import re
import logging
from pathlib import Path
from typing import List, Dict, Optional, Tuple, Callable
import pandas as pd

from . import umis
from .methods import short_command

logger = logging.getLogger(__name__)


NO_UMI = ("No read is left. Check the adapter and the position and length of the UMI. A UMI after the adapter is only in "
          "reads that are long enough: at least 53 nt for a 22 nt miRNA with QIAseq.")


def check_cutadapt_installed() -> Tuple[bool, str]:
    """
    Check if cutadapt is installed and get version.

    Returns:
        Tuple[bool, str]: (installed, version_string)
            - installed: True if cutadapt is available, False otherwise
            - version_string: Version number if installed, error message if not
    """
    try:
        result = subprocess.run(
            ['cutadapt', '--version'],
            capture_output=True,
            text=True, errors='replace'
        )
        if result.returncode == 0:
            version = result.stdout.strip()
            return True, version
        return False, "Not found"
    except FileNotFoundError:
        return False, "Not installed"


def parse_cutadapt_output(stderr: str) -> Dict:
    """
    Parse cutadapt stderr output for statistics.

    Args:
        stderr: The stderr output from cutadapt command

    Returns:
        Dict with keys:
            - total_reads: Total reads processed
            - reads_with_adapter: Reads containing adapter
            - reads_written: Reads passing all filters
            - reads_too_short: Reads discarded for being too short
            - reads_too_long: Reads discarded for being too long
            - total_bp_input: Total basepairs in input
            - total_bp_output: Total basepairs in output
            - adapter_trimmed_bp: Basepairs trimmed from adapters
            - quality_trimmed_bp: Basepairs trimmed for quality
            - adapter_rate: Percentage of reads with adapters
            - pass_rate: Percentage of reads passing filters
    """
    stats = {
        'total_reads': 0,
        'reads_with_adapter': 0,
        'reads_written': 0,
        'reads_too_short': 0,
        'reads_too_long': 0,
        'total_bp_input': 0,
        'total_bp_output': 0,
        'adapter_trimmed_bp': 0,
        'quality_trimmed_bp': 0
    }

    # Parse statistics from cutadapt output
    patterns = {
        'total_reads': r'Total reads processed:\s+([\d,]+)',
        'reads_with_adapter': r'Reads with adapters:\s+([\d,]+)',
        'reads_written': r'Reads written \(passing filters\):\s+([\d,]+)',
        'reads_too_short': r'Reads that were too short:\s+([\d,]+)',
        'reads_too_long': r'Reads that were too long:\s+([\d,]+)',
        'total_bp_input': r'Total basepairs processed:\s+([\d,]+)',
        'total_bp_output': r'Total written \(filtered\):\s+([\d,]+)',
    }

    for key, pattern in patterns.items():
        match = re.search(pattern, stderr)
        if match:
            stats[key] = int(match.group(1).replace(',', ''))

    # Calculate percentages
    if stats['total_reads'] > 0:
        stats['adapter_rate'] = 100 * stats['reads_with_adapter'] / stats['total_reads']
        stats['pass_rate'] = 100 * stats['reads_written'] / stats['total_reads']
    else:
        stats['adapter_rate'] = 0.0
        stats['pass_rate'] = 0.0

    return stats


def run_cutadapt(
    input_file: Path,
    output_file: Path,
    adapter_3: str,
    adapter_5: Optional[str] = None,
    min_length: int = 18,
    max_length: int = 35,
    quality_cutoff: int = 20,
    trim_n: bool = True,
    discard_untrimmed: bool = False,
    cores: int = 4,
    error_rate: float = 0.1,
    clip_5p: int = 0,
    clip_3p: int = 0,
    umi: Optional[str] = None,
    umi_length: int = 12
) -> Dict:
    """
    Execute cutadapt on a single FASTQ file.

    Args:
        input_file: Input FASTQ file path
        output_file: Output trimmed FASTQ file path
        adapter_3: 3' adapter sequence
        adapter_5: Optional 5' adapter sequence
        min_length: Minimum read length after trimming (default: 18)
        max_length: Maximum read length after trimming (default: 35)
        quality_cutoff: Quality score cutoff for trimming the 3' end (default: 20).
            Applied after the adapter is gone: cutting first can leave one or two
            adapter bases, too few to recognise, on the insert.
        trim_n: Whether to trim N bases from ends (default: True)
        discard_untrimmed: Whether to discard reads without adapters (default: False)
        cores: Number of CPU cores to use (default: 4)
        error_rate: Maximum error rate for adapter matching (default: 0.1)
        clip_5p: Random bases to remove from the 5' end of the insert (default: 0)
        clip_3p: Random bases to remove from the 3' end of the insert, after the
            adapter is gone (default: 0). NEXTFLEX v3 needs 4 and 4. Reads without
            an adapter are discarded, because their insert end is unknown.
        umi: Where the UMI is, one of srnatlas.core.umis.POSITIONS, or None (default).
            With UMIs, reads_written is the number of molecules: PCR copies are
            removed last, after all other steps.
        umi_length: Length of the UMI (default: 12)

    Returns:
        Dict with keys:
            - status: 'success' or 'error'
            - total_reads: (if success) Total reads processed
            - reads_with_adapter: (if success) Reads containing adapter
            - reads_written: (if success) Reads passing all filters
            - reads_too_short: (if success) Reads discarded for being too short
            - reads_too_long: (if success) Reads discarded for being too long
            - adapter_rate: (if success) Percentage of reads with adapters
            - pass_rate: (if success) Percentage of reads passing filters
            - output_file: (if success) Output file path
            - error: (if error) Error message
    """
    # Validate parameters
    if min_length > max_length:
        return {
            'status': 'error',
            'error': f'min_length ({min_length}) cannot exceed max_length ({max_length})'
        }

    if not adapter_3:
        return {
            'status': 'error',
            'error': 'No 3\' adapter sequence provided'
        }

    clip = clip_5p + clip_3p
    if clip_5p < 0 or clip_3p < 0:
        return {'status': 'error', 'error': 'clip_5p and clip_3p cannot be negative'}
    if clip and adapter_5:
        return {'status': 'error', 'error': 'Clipping cannot be combined with a 5\' adapter'}

    problem = umis.check(umi, umi_length, adapter_5, clip_3p)
    if problem:
        return {'status': 'error', 'error': problem}
    umi_inside = umi == umis.BEFORE_ADAPTER

    # cutadapt clips and quality-trims before adapter removal, so both are a second pass.
    second_pass = bool(clip or quality_cutoff or umi_inside)
    output_file = Path(output_file)
    trimmed = output_file.with_name(f'trimmed_{output_file.name}') if umi else output_file
    adapter_trimmed = output_file.with_name(f'first_{output_file.name}') if second_pass else trimmed

    # Build cutadapt command. Length limits apply to the clipped insert.
    extra = clip + (umi_length if umi_inside else 0)
    adapter = adapter_3
    if umi == umis.AFTER_ADAPTER:  # the whole adapter and UMI must be in the read
        adapter += f"{'N' * umi_length};min_overlap={len(adapter_3) + umi_length};noindels"
    cmd = [
        'cutadapt',
        '-a', adapter,  # 3' adapter
        '-m', str(min_length + extra),  # Minimum length
        '-M', str(max_length + extra),  # Maximum length
        '-e', str(error_rate),  # Error rate
        '-j', str(cores),  # Cores
        '-o', str(adapter_trimmed),  # Output
    ]

    # Optional parameters
    if adapter_5:
        cmd.extend(['-g', adapter_5])  # 5' adapter

    if umi == umis.AFTER_ADAPTER:
        cmd += ['--rename', '{id}_{match_sequence}']
    elif umi == umis.START:
        cmd += ['-u', str(umi_length), '--rename', '{id}_{cut_prefix}']

    if trim_n and not umi_inside:  # would move the UMI
        cmd.append('--trim-n')

    if discard_untrimmed or clip or umi in (umis.AFTER_ADAPTER, umis.BEFORE_ADAPTER):
        cmd.append('--discard-untrimmed')

    # Add input file
    cmd.append(str(input_file))
    commands = [cmd]

    try:
        # Verify input file exists and has content
        if not input_file.exists():
            return {
                'status': 'error',
                'error': f'Input file not found: {input_file}'
            }

        file_size = input_file.stat().st_size
        if file_size == 0:
            return {
                'status': 'error',
                'error': f'Input file is empty: {input_file}'
            }

        result = subprocess.run(
            cmd,
            capture_output=True,
            text=True, errors='replace',
            timeout=3600  # 1 hour timeout
        )

        if result.returncode != 0:
            return {
                'status': 'error',
                'error': result.stderr or result.stdout or 'Unknown error'
            }

        second_output = None
        if second_pass:
            clip_cmd = ['cutadapt', '-j', str(cores), '-m', str(min_length), '-o', str(trimmed)]
            if quality_cutoff:
                clip_cmd += ['-q', str(quality_cutoff)]
            if trim_n:
                clip_cmd.append('--trim-n')
            if clip_5p:
                clip_cmd += ['-u', str(clip_5p)]
            if clip_3p:
                clip_cmd += ['-u', str(-clip_3p)]
            if umi_inside:
                clip_cmd += ['-u', str(-umi_length), '--rename', '{id}_{cut_suffix}']
            clip_cmd.append(str(adapter_trimmed))
            commands.append(clip_cmd)
            clipped = subprocess.run(
                clip_cmd, capture_output=True, text=True, errors='replace', timeout=3600
            )
            adapter_trimmed.unlink(missing_ok=True)
            if clipped.returncode != 0:
                return {'status': 'error', 'error': clipped.stderr or 'Quality trimming failed'}
            second_output = clipped.stderr or clipped.stdout

        # Parse cutadapt output (cutadapt reports to stderr)
        # Try stderr first, then stdout (some versions differ)
        output_text = result.stderr if result.stderr else result.stdout
        stats = parse_cutadapt_output(output_text)
        if second_output:
            second = parse_cutadapt_output(second_output)
            stats['reads_too_short'] += second['reads_too_short']
            stats['reads_written'] = second['reads_written']
            stats['total_bp_output'] = second['total_bp_output']
            if stats['total_reads']:
                stats['pass_rate'] = 100 * stats['reads_written'] / stats['total_reads']

        if umi:
            if not stats['reads_written']:
                return {'status': 'error', 'error': NO_UMI if stats['total_reads'] else 'The file has no reads'}
            deduplicated = umis.deduplicate(trimmed, output_file, umi_length, cores)
            trimmed.unlink()
            stats.update(deduplicated, reads_written=deduplicated['umi_molecules'])
            stats['pass_rate'] = 100 * stats['reads_written'] / stats['total_reads']
            if umi == umis.AFTER_ADAPTER and stats['adapter_rate'] < umis.FEW_READS:
                stats['umi_warning'] = (
                    f"Only {stats['adapter_rate']:.0f}% of the reads contain the whole adapter and UMI. The others were "
                    f"discarded. Check the settings and that the reads are long enough. {stats['umi_warning']}").strip()
            if stats['umi_warning']:
                logger.warning(f"{input_file.name}: {stats['umi_warning']}")

        # If no reads parsed, store raw output for debugging
        if stats['total_reads'] == 0:
            stats['debug_stderr'] = result.stderr[:1000] if result.stderr else 'No stderr output'
            stats['debug_stdout'] = result.stdout[:1000] if result.stdout else 'No stdout output'
            stats['input_file_size'] = file_size
            stats['debug_cmd'] = ' '.join(cmd)

        stats['command'] = '\n'.join(short_command(c) for c in commands)
        stats['status'] = 'success'
        stats['output_file'] = str(output_file)

        logger.info(f"Successfully trimmed {input_file.name}: {stats['reads_written']} reads passed filters")

        return stats

    except subprocess.TimeoutExpired:
        return {
            'status': 'error',
            'error': 'Trimming timed out (>1 hour)'
        }
    except Exception as e:
        logger.error(f"Error trimming {input_file.name}: {str(e)}")
        return {
            'status': 'error',
            'error': str(e)
        }


def batch_trim_files(
    input_files: List[Path],
    output_dir: Path,
    adapter_3: str,
    adapter_5: Optional[str] = None,
    min_length: int = 18,
    max_length: int = 35,
    quality_cutoff: int = 20,
    cores: int = 4,
    progress_callback: Optional[Callable] = None,
    trim_n: bool = True,
    discard_untrimmed: bool = False,
    error_rate: float = 0.1,
    umi: Optional[str] = None,
    umi_length: int = 12
) -> Tuple[List[Path], pd.DataFrame]:
    """
    Trim multiple FASTQ files in batch.

    Args:
        input_files: List of input FASTQ file paths
        output_dir: Output directory for trimmed files
        adapter_3: 3' adapter sequence
        adapter_5: Optional 5' adapter sequence
        min_length: Minimum read length (default: 18)
        max_length: Maximum read length (default: 35)
        quality_cutoff: Quality cutoff (default: 20)
        cores: Number of CPU cores (default: 4)
        progress_callback: Optional callable(progress: float, message: str) for progress updates
        trim_n, discard_untrimmed, error_rate, umi, umi_length: See run_cutadapt

    Returns:
        Tuple of:
            - List[Path]: Output file paths that passed trimming and have content
            - pd.DataFrame: Statistics dataframe with columns:
                - sample: Sample name (from input filename)
                - total_reads: Total reads processed
                - reads_with_adapter: Reads containing adapter
                - reads_written: Reads passing filters
                - reads_too_short: Reads too short
                - adapter_rate: Percentage with adapters
                - pass_rate: Percentage passing filters
                - status: 'success' or 'error'
                - output_file: Output file path (if success)
                - output_size: Output file size in bytes (if success)
                - warning: Warning message if any (if success but issue occurred)
                - error: Error message (if error)
    """
    output_dir.mkdir(parents=True, exist_ok=True)

    output_files = []
    all_stats = []

    for i, input_file in enumerate(input_files):
        # Call progress callback if provided
        if progress_callback:
            try:
                progress_callback(i / len(input_files), f"Trimming {input_file.name}...")
            except Exception:
                pass  # Don't let callback failure stop processing

        # Generate output filename
        stem = input_file.stem
        if stem.endswith('.fastq'):
            stem = stem[:-6]
        elif stem.endswith('.fq'):
            stem = stem[:-3]

        output_file = output_dir / f"{stem}_trimmed.fastq.gz"

        # Run cutadapt
        stats = run_cutadapt(
            input_file=input_file,
            output_file=output_file,
            adapter_3=adapter_3,
            adapter_5=adapter_5,
            min_length=min_length,
            max_length=max_length,
            quality_cutoff=quality_cutoff,
            cores=cores,
            trim_n=trim_n,
            discard_untrimmed=discard_untrimmed,
            error_rate=error_rate,
            umi=umi,
            umi_length=umi_length
        )

        stats['sample'] = input_file.stem

        # Check if output file was created and has content
        if stats['status'] == 'success':
            if output_file.exists():
                output_size = output_file.stat().st_size
                stats['output_size'] = output_size
                if output_size > 0:
                    output_files.append(output_file)
                else:
                    stats['warning'] = 'Output file is empty'
            else:
                stats['warning'] = 'Output file not created'

        all_stats.append(stats)

    # Create statistics dataframe
    stats_df = pd.DataFrame(all_stats)

    logger.info(f"Batch trimming complete: {len(output_files)}/{len(input_files)} files passed")

    return output_files, stats_df
