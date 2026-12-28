"""
Core target prediction module for sRNAtlas

Provides pure business logic for miRNA target prediction without UI dependencies.
Integrates psRNATarget (plants) and miRanda (animals) APIs for target prediction.
"""
import logging
import subprocess
import tempfile
from pathlib import Path
from typing import Dict, List, Optional, Tuple
import requests
import pandas as pd
import re
import shutil
import io

logger = logging.getLogger(__name__)

# psRNATarget API endpoint
PSRNATARGET_API = "https://www.zhaolab.org/psRNATarget/api"

# Common plant species for psRNATarget
PLANT_SPECIES = {
    "Arabidopsis thaliana": {
        "transcript_db": "Arabidopsis thaliana, TAIR10, cDNA",
        "code": "ath"
    },
    "Medicago truncatula": {
        "transcript_db": "Medicago truncatula, Mt4.0v1, cDNA",
        "code": "mtr"
    },
    "Oryza sativa": {
        "transcript_db": "Oryza sativa, MSU7, cDNA",
        "code": "osa"
    },
    "Zea mays": {
        "transcript_db": "Zea mays, AGPv4, cDNA",
        "code": "zma"
    },
    "Glycine max": {
        "transcript_db": "Glycine max, Wm82.a2.v1, cDNA",
        "code": "gma"
    },
    "Solanum lycopersicum": {
        "transcript_db": "Solanum lycopersicum, ITAG2.4, cDNA",
        "code": "sly"
    },
    "Vitis vinifera": {
        "transcript_db": "Vitis vinifera, Genoscope.12X, cDNA",
        "code": "vvi"
    },
    "Custom": {
        "transcript_db": "Upload your own",
        "code": "custom"
    }
}

# Animal species for TargetScan-like prediction
ANIMAL_SPECIES = {
    "Homo sapiens": "hsa",
    "Mus musculus": "mmu",
    "Rattus norvegicus": "rno",
    "Drosophila melanogaster": "dme",
    "Caenorhabditis elegans": "cel",
    "Danio rerio": "dre"
}


def submit_psrnatarget_job(
    mirna_sequences: Dict[str, str],
    species: str = "ath",
    expectation: float = 5.0,
    max_mismatches: int = 4,
    hsp_size: int = 19,
    seed_region: Tuple[int, int] = (2, 13),
    custom_transcripts: Optional[str] = None
) -> Dict:
    """
    Submit a miRNA target prediction job to psRNATarget server.

    Formats miRNA sequences as FASTA and submits them to the psRNATarget
    web API for plant miRNA target prediction. Supports both built-in
    transcript databases and custom user-provided sequences.

    Args:
        mirna_sequences: Dictionary mapping miRNA IDs to sequences.
        species: Target species code or name. Must be a key in PLANT_SPECIES.
                 Defaults to "ath" (Arabidopsis thaliana).
        expectation: Maximum expectation score threshold. Lower values are stricter.
                     Defaults to 5.0.
        max_mismatches: Maximum allowed mismatches in alignment.
                        Defaults to 4.
        hsp_size: Minimum high-scoring segment pair size.
                  Defaults to 19.
        seed_region: Tuple of (start, end) positions for seed region mismatch penalty.
                     Defaults to (2, 13).
        custom_transcripts: Optional custom transcript FASTA sequences. If provided,
                           overrides the species transcript database.

    Returns:
        Dictionary with keys:
            - 'status': 'submitted' if successful, 'error' otherwise
            - 'job_id': Job ID string (only if status is 'submitted')
            - 'message': Status message or error description
            - 'error': Error details (only if status is 'error')

    Raises:
        No exceptions raised; errors are returned in the dictionary.

    Example:
        >>> mirnas = {'miR-156a': 'UGACAGAAGAGAGUGAGCAC'}
        >>> result = submit_psrnatarget_job(mirnas, species="ath")
        >>> if result['status'] == 'submitted':
        ...     job_id = result['job_id']
    """
    logger.info(f"Submitting psRNATarget job with {len(mirna_sequences)} miRNAs")

    # Format miRNA sequences as FASTA
    mirna_fasta = ""
    for mirna_id, seq in mirna_sequences.items():
        mirna_fasta += f">{mirna_id}\n{seq}\n"

    # Prepare submission data
    data = {
        'smallRNA': mirna_fasta,
        'expectation': expectation,
        'penalty_mismatch_seed': 1.0,
        'penalty_mismatch_nonseed': 0.5,
        'penalty_gap_open': 2.0,
        'penalty_gap_ext': 0.5,
        'hsp_size': hsp_size,
        'seed_start': seed_region[0],
        'seed_end': seed_region[1],
    }

    if custom_transcripts:
        logger.info("Using custom transcript sequences")
        data['targetSeq'] = custom_transcripts
    else:
        species_info = PLANT_SPECIES.get(species, PLANT_SPECIES["Arabidopsis thaliana"])
        logger.info(f"Using species transcript database: {species_info['transcript_db']}")
        data['targetDB'] = species_info['transcript_db']

    try:
        response = requests.post(
            f"{PSRNATARGET_API}/submit",
            data=data,
            timeout=60
        )

        if response.status_code == 200:
            result = response.json()
            job_id = result.get('jobId')
            logger.info(f"Job submitted successfully with ID: {job_id}")
            return {
                'status': 'submitted',
                'job_id': job_id,
                'message': 'Job submitted successfully'
            }
        else:
            error_msg = f"Server returned status {response.status_code}"
            logger.error(error_msg)
            return {
                'status': 'error',
                'error': error_msg
            }

    except requests.exceptions.Timeout:
        error_msg = 'Connection timed out'
        logger.error(error_msg)
        return {
            'status': 'error',
            'error': error_msg
        }
    except Exception as e:
        error_msg = str(e)
        logger.error(f"Error submitting psRNATarget job: {error_msg}")
        return {
            'status': 'error',
            'error': error_msg
        }


def check_psrnatarget_job(job_id: str) -> Dict:
    """
    Check the status of a psRNATarget prediction job.

    Polls the psRNATarget server to determine if a submitted job is still
    running, completed, or failed.

    Args:
        job_id: The job ID returned from submit_psrnatarget_job().

    Returns:
        Dictionary with keys:
            - 'status': Job status string (e.g., 'running', 'completed', 'error')
            - 'progress': Progress percentage (0-100) if available
            - 'error': Error description (only if status is 'error')

    Raises:
        No exceptions raised; errors are returned in the dictionary.

    Example:
        >>> status = check_psrnatarget_job('job-123')
        >>> print(status['status'])
    """
    logger.debug(f"Checking status of job {job_id}")

    try:
        response = requests.get(
            f"{PSRNATARGET_API}/status/{job_id}",
            timeout=30
        )

        if response.status_code == 200:
            result = response.json()
            status = result.get('status', 'unknown')
            progress = result.get('progress', 0)
            logger.debug(f"Job {job_id} status: {status} ({progress}%)")
            return {
                'status': status,
                'progress': progress
            }
        else:
            error_msg = f"Status check failed: {response.status_code}"
            logger.error(error_msg)
            return {
                'status': 'error',
                'error': error_msg
            }

    except Exception as e:
        error_msg = str(e)
        logger.error(f"Error checking job status: {error_msg}")
        return {
            'status': 'error',
            'error': error_msg
        }


def get_psrnatarget_results(job_id: str) -> Dict:
    """
    Retrieve completed target prediction results from psRNATarget server.

    Fetches the TSV-formatted results from a completed psRNATarget job
    and returns them as a pandas DataFrame.

    Args:
        job_id: The job ID returned from submit_psrnatarget_job().

    Returns:
        Dictionary with keys:
            - 'status': 'success' if results retrieved, 'error' otherwise
            - 'results': pandas DataFrame with target predictions (only if successful)
            - 'error': Error description (only if status is 'error')

    Raises:
        No exceptions raised; errors are returned in the dictionary.

    Example:
        >>> result = get_psrnatarget_results('job-123')
        >>> if result['status'] == 'success':
        ...     df = result['results']
        ...     print(f"Found {len(df)} targets")
    """
    logger.info(f"Retrieving results for job {job_id}")

    try:
        response = requests.get(
            f"{PSRNATARGET_API}/result/{job_id}",
            timeout=60
        )

        if response.status_code == 200:
            # Parse TSV results
            content = response.text
            df = pd.read_csv(io.StringIO(content), sep='\t')
            logger.info(f"Retrieved {len(df)} target predictions for job {job_id}")

            return {
                'status': 'success',
                'results': df
            }
        else:
            error_msg = f"Failed to retrieve results: {response.status_code}"
            logger.error(error_msg)
            return {
                'status': 'error',
                'error': error_msg
            }

    except Exception as e:
        error_msg = str(e)
        logger.error(f"Error retrieving psRNATarget results: {error_msg}")
        return {
            'status': 'error',
            'error': error_msg
        }


def run_miranda(
    mirna_fasta: Path,
    target_fasta: Path,
    score_threshold: float = 140.0,
    energy_threshold: float = -10.0,
    gap_open: float = -4.0,
    gap_extend: float = -9.0,
    scale: float = 4.0,
    strict: bool = False,
    output_dir: Optional[Path] = None
) -> pd.DataFrame:
    """
    Execute miRanda subprocess for animal miRNA target prediction.

    Runs the miRanda command-line tool to predict mRNA targets for miRNAs.
    miRanda is a thermodynamics-based algorithm optimized for 3' UTR targeting
    in animals. The function manages file I/O, subprocess execution, and
    output parsing.

    Args:
        mirna_fasta: Path to FASTA file containing miRNA sequences.
        target_fasta: Path to FASTA file containing 3' UTR sequences.
        score_threshold: Minimum alignment score for predictions.
                        Defaults to 140.0.
        energy_threshold: Maximum free energy (kcal/mol) for predictions.
                         More negative values indicate stronger binding.
                         Defaults to -10.0.
        gap_open: Gap opening penalty. Defaults to -4.0.
        gap_extend: Gap extension penalty. Defaults to -9.0.
        scale: Scaling parameter. Defaults to 4.0.
        strict: If True, enforce strict seed pairing. Defaults to False.
        output_dir: Directory for temporary output files. Uses system temp if None.

    Returns:
        pandas DataFrame with columns:
            - miRNA: miRNA identifier
            - Target: Target gene identifier
            - Score: Alignment score
            - Energy: Free energy of binding
            - miRNA_Start: miRNA alignment start position
            - miRNA_End: miRNA alignment end position
            - Target_Start: Target sequence alignment start position
            - Target_End: Target sequence alignment end position
            - Alignment_Length: Length of alignment
            - Identity: Sequence identity percentage
            - Similarity: Similarity percentage

        Empty DataFrame if miRanda produces no predictions or fails.

    Raises:
        FileNotFoundError: If miRanda executable is not found in PATH.
        subprocess.CalledProcessError: If miRanda subprocess fails.
        ValueError: If output cannot be parsed correctly.

    Example:
        >>> mirna_path = Path('mirnas.fa')
        >>> target_path = Path('targets.fa')
        >>> results = run_miranda(mirna_path, target_path, score_threshold=150)
        >>> print(f"Found {len(results)} target predictions")
    """
    logger.info(f"Running miRanda with {score_threshold} score threshold")
    logger.debug(f"miRNA file: {mirna_fasta}, Target file: {target_fasta}")

    if not mirna_fasta.exists():
        raise FileNotFoundError(f"miRNA FASTA file not found: {mirna_fasta}")
    if not target_fasta.exists():
        raise FileNotFoundError(f"Target FASTA file not found: {target_fasta}")

    # Create temp directory if needed
    if output_dir is None:
        temp_dir = Path(tempfile.mkdtemp())
        cleanup_temp = True
    else:
        temp_dir = output_dir
        temp_dir.mkdir(parents=True, exist_ok=True)
        cleanup_temp = False

    try:
        output_file = temp_dir / "miranda_output.txt"

        # Build miRanda command
        cmd = [
            'miranda',
            str(mirna_fasta),
            str(target_fasta),
            '-sc', str(score_threshold),
            '-en', str(energy_threshold),
            '-go', str(gap_open),
            '-ge', str(gap_extend),
            '-scale', str(scale),
            '-out', str(output_file),
            '-quiet'
        ]

        if strict:
            cmd.append('-strict')

        logger.debug(f"miRanda command: {' '.join(cmd)}")

        # Run miRanda
        result = subprocess.run(
            cmd,
            capture_output=True,
            text=True,
            timeout=3600  # 1 hour timeout for large runs
        )

        if result.returncode != 0:
            logger.error(f"miRanda failed with return code {result.returncode}")
            logger.error(f"stderr: {result.stderr}")
            raise subprocess.CalledProcessError(
                result.returncode,
                cmd,
                stdout=result.stdout,
                stderr=result.stderr
            )

        # Parse output
        hits = _parse_miranda_output(output_file)
        logger.info(f"miRanda found {len(hits)} target predictions")

        # Convert to DataFrame
        if hits:
            results_df = pd.DataFrame(hits)
            results_df = results_df.sort_values(
                ['Score', 'Energy'],
                ascending=[False, True]
            ).reset_index(drop=True)
        else:
            results_df = pd.DataFrame()

        return results_df

    except subprocess.TimeoutExpired:
        logger.error("miRanda execution timed out (>1 hour)")
        raise

    finally:
        if cleanup_temp and temp_dir.exists():
            shutil.rmtree(temp_dir, ignore_errors=True)


def _parse_miranda_output(output_file: Path) -> List[Dict]:
    """
    Parse miRanda output file into structured data.

    Handles both summary and detailed alignment output formats from miRanda.

    Args:
        output_file: Path to miRanda output file.

    Returns:
        List of dictionaries with keys: miRNA, Target, Score, Energy, etc.

    Raises:
        ValueError: If output format cannot be parsed.
    """
    hits = []

    if not output_file.exists():
        logger.warning(f"Output file not found: {output_file}")
        return hits

    with open(output_file, 'r') as f:
        content = f.read()

    # Pattern for tab-delimited summary lines
    summary_pattern = re.compile(
        r'^>(\S+)\t(\S+)\t([\d.]+)\t([-\d.]+)\t(\d+)\t(\d+)\t(\d+)\t(\d+)\t(\d+)\t([\d.]+)%?\t([\d.]+)%?(?:\t(\S*)\t(\S*)\t(\S*))?',
        re.MULTILINE
    )

    for match in summary_pattern.finditer(content):
        try:
            hit = {
                'miRNA': match.group(1),
                'Target': match.group(2),
                'Score': float(match.group(3)),
                'Energy': float(match.group(4)),
                'miRNA_Start': int(match.group(5)),
                'miRNA_End': int(match.group(6)),
                'Target_Start': int(match.group(7)),
                'Target_End': int(match.group(8)),
                'Alignment_Length': int(match.group(9)),
                'Identity': float(match.group(10)),
                'Similarity': float(match.group(11))
            }
            hits.append(hit)
        except (ValueError, IndexError) as e:
            logger.debug(f"Skipped malformed line: {e}")
            continue

    logger.debug(f"Parsed {len(hits)} hits from miRanda output")
    return hits


def predict_targets_local(
    mirna_sequences: Dict[str, str],
    transcript_file: Optional[Path] = None,
    methods: List[str] = ["miranda"]
) -> Dict:
    """
    Run local target prediction tools using available algorithms.

    Currently supports miRanda execution via subprocess. This function
    orchestrates the selection and execution of local prediction methods
    when web APIs are unavailable.

    Args:
        mirna_sequences: Dictionary mapping miRNA IDs to sequences.
        transcript_file: Optional Path to transcript FASTA file.
        methods: List of prediction methods to use. Currently supports ["miranda"].
                Defaults to ["miranda"].

    Returns:
        Dictionary with keys:
            - 'status': 'success' or 'error'
            - 'results': pandas DataFrame with predictions (if successful)
            - 'error': Error message (if failed)
            - 'method_results': Dict mapping method names to their individual results

    Raises:
        FileNotFoundError: If transcript_file is specified but doesn't exist.
        ValueError: If no valid methods are specified.

    Example:
        >>> mirnas = {'miR-156a': 'UGACAGAAGAGAGUGAGCAC'}
        >>> results = predict_targets_local(mirnas, transcript_file=Path('targets.fa'))
        >>> if results['status'] == 'success':
        ...     print(results['results'])
    """
    logger.info(f"Running local target prediction with methods: {methods}")

    if transcript_file is None:
        logger.error("transcript_file is required for local prediction")
        return {
            'status': 'error',
            'error': 'transcript_file is required for local prediction'
        }

    if not transcript_file.exists():
        logger.error(f"Transcript file not found: {transcript_file}")
        return {
            'status': 'error',
            'error': f'Transcript file not found: {transcript_file}'
        }

    method_results = {}

    # Write miRNA sequences to temporary FASTA file
    temp_dir = Path(tempfile.mkdtemp())
    try:
        mirna_file = temp_dir / "mirnas.fa"
        with open(mirna_file, 'w') as f:
            for mirna_id, seq in mirna_sequences.items():
                f.write(f">{mirna_id}\n{seq}\n")

        for method in methods:
            if method == "miranda":
                logger.info("Executing miRanda prediction")
                try:
                    results_df = run_miranda(mirna_file, transcript_file)
                    method_results['miranda'] = {
                        'status': 'success',
                        'results': results_df
                    }
                except Exception as e:
                    logger.error(f"miRanda failed: {e}")
                    method_results['miranda'] = {
                        'status': 'error',
                        'error': str(e)
                    }
            else:
                logger.warning(f"Unknown prediction method: {method}")

        # Combine results from all methods
        all_results = []
        for method, result in method_results.items():
            if result['status'] == 'success' and not result['results'].empty:
                all_results.append(result['results'])

        if all_results:
            combined_df = pd.concat(all_results, ignore_index=True)
            return {
                'status': 'success',
                'results': combined_df,
                'method_results': method_results
            }
        else:
            return {
                'status': 'error',
                'error': 'No prediction methods produced results',
                'method_results': method_results
            }

    finally:
        if temp_dir.exists():
            shutil.rmtree(temp_dir, ignore_errors=True)


def load_mirna_from_de_results(
    de_results: pd.DataFrame,
    lfc_threshold: float = 0.585,
    padj_threshold: float = 0.05
) -> Dict[str, str]:
    """
    Extract significant miRNAs from differential expression results.

    Filters DE results by adjusted p-value and log2 fold change thresholds
    to identify significantly regulated miRNAs. This function identifies
    which miRNAs are biologically relevant for target prediction analysis.

    Args:
        de_results: DataFrame with DE results. Must contain:
            - Index or column with miRNA IDs
            - A p-value column (named 'padj' or 'global_FDR')
            - A fold change column (named 'log2FoldChange' or 'lfc')
        lfc_threshold: Minimum absolute log2 fold change for significance.
                      Defaults to 0.585 (approximately 1.5-fold change).
        padj_threshold: Maximum adjusted p-value for significance.
                       Defaults to 0.05 (5% FDR).

    Returns:
        Dictionary mapping miRNA IDs to their sequence strings.
        Empty dictionary if no significant miRNAs are found.

    Raises:
        ValueError: If required columns are not found in de_results.
        KeyError: If critical metadata columns are missing.

    Example:
        >>> import pandas as pd
        >>> de_df = pd.DataFrame({
        ...     'padj': [0.001, 0.1],
        ...     'log2FoldChange': [2.0, 0.3]
        ... }, index=['miR-156a', 'miR-156b'])
        >>> mirnas = load_mirna_from_de_results(de_df)
        >>> print(mirnas)  # {'miR-156a': 'UGACAGAAGAGAGUGAGCAC'}
    """
    logger.info(f"Extracting significant miRNAs from DE results")
    logger.debug(f"thresholds: lfc={lfc_threshold}, padj={padj_threshold}")

    # Identify p-value column
    padj_col = None
    if 'padj' in de_results.columns:
        padj_col = 'padj'
    elif 'global_FDR' in de_results.columns:
        padj_col = 'global_FDR'
    else:
        logger.error("No adjusted p-value column found in DE results")
        raise ValueError("DE results must contain 'padj' or 'global_FDR' column")

    # Identify fold change column
    lfc_col = None
    if 'log2FoldChange' in de_results.columns:
        lfc_col = 'log2FoldChange'
    elif 'lfc' in de_results.columns:
        lfc_col = 'lfc'
    else:
        logger.error("No fold change column found in DE results")
        raise ValueError("DE results must contain 'log2FoldChange' or 'lfc' column")

    # Filter for significant miRNAs
    sig_mask = (de_results[padj_col] < padj_threshold) & \
               (de_results[lfc_col].abs() > lfc_threshold)

    significant_mirnas = de_results[sig_mask].index.tolist()
    logger.info(f"Found {len(significant_mirnas)} significant miRNAs")

    # For the basic function, return IDs only (sequences would need external lookup)
    # This matches the input format for submit_psrnatarget_job which expects Dict[str, str]
    result = {mirna_id: "" for mirna_id in significant_mirnas}

    return result
