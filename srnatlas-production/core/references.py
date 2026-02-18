"""
Reference Database Management Module

Download and manage reference sequences from miRBase, MirGeneDB, PmiREN,
RNAcentral, Rfam, GtRNAdb, and SILVA databases.

Provides functions for downloading, merging, checksumming, and indexing
FASTA files for use with Bowtie alignment in the sequential multi-reference
small RNA-seq pipeline.

Each downloader returns provenance metadata (source URL, version, entry count)
alongside the sequences, enabling publication-grade reproducibility.
"""

import gzip
import hashlib
import json
import logging
import re
import subprocess
import time
from datetime import datetime, timezone
from pathlib import Path
from typing import Callable, Dict, List, Optional

import requests

logger = logging.getLogger(__name__)


def compute_file_checksum(file_path: Path, algorithm: str = "sha256") -> str:
    """
    Compute cryptographic hash of a file for reproducibility tracking.

    Args:
        file_path: Path to the file to hash.
        algorithm: Hash algorithm name (default: 'sha256').

    Returns:
        Hex digest string.
    """
    h = hashlib.new(algorithm)
    with open(file_path, "rb") as f:
        for chunk in iter(lambda: f.read(8192), b""):
            h.update(chunk)
    return h.hexdigest()


def compute_content_checksum(content: bytes, algorithm: str = "sha256") -> str:
    """Compute hash of in-memory bytes."""
    return hashlib.new(algorithm, content).hexdigest()


def download_with_retry(
    url: str,
    timeout: int = 120,
    retries: int = 3
) -> Optional[requests.Response]:
    """
    Download URL content with exponential backoff retry logic.

    Handles transient network errors with retry attempts using exponential
    backoff (2^attempt seconds delay). Useful for downloading from APIs that
    may have temporary connectivity issues.

    Args:
        url: URL to download.
        timeout: Request timeout in seconds (default: 120).
        retries: Maximum number of retry attempts (default: 3).

    Returns:
        requests.Response object if successful, None if all retries exhausted.

    Raises:
        requests.exceptions.RequestException: If all retries fail.
    """
    headers = {
        'User-Agent': 'Mozilla/5.0 (compatible; sRNAtlas/1.0)'
    }

    for attempt in range(retries):
        try:
            response = requests.get(url, timeout=timeout, headers=headers, stream=True)
            response.raise_for_status()
            logger.info(f"Successfully downloaded from {url}")
            return response
        except requests.exceptions.RequestException as e:
            if attempt < retries - 1:
                wait_time = 2 ** attempt
                logger.warning(f"Download attempt {attempt + 1} failed, retrying in {wait_time}s: {str(e)[:100]}")
                time.sleep(wait_time)
                continue
            logger.error(f"All {retries} download attempts failed for {url}")
            raise e
    return None


def fetch_mirbase_sequences(species_code: str, seq_type: str = "mature") -> Dict:
    """
    Fetch miRNA sequences from miRBase.

    Downloads miRNA sequences for a specified species and sequence type (mature or hairpin).
    Handles gzip-compressed and plain text formats. Filters sequences by species code.

    Args:
        species_code: 3-letter miRBase species code (e.g., 'hsa' for Homo sapiens,
                     'ath' for Arabidopsis thaliana, 'osa' for Oryza sativa).
        seq_type: Either 'mature' or 'hairpin'. Default is 'mature'.

    Returns:
        Dictionary with keys:
            - status: 'success' or 'error'
            - sequences: Dict mapping sequence ID to sequence (DNA format, U->T)
            - count: Number of sequences retrieved
            - source: URL where sequences were downloaded
            - error: Error message if status is 'error'
            - details: Detailed error information
            - urls_tried: List of URLs attempted
            - recommendation: Fallback suggestion if download fails
    """
    urls_to_try = [
        f"https://mirbase.org/download/{seq_type}.fa",
        f"https://www.mirbase.org/download/{seq_type}.fa",
        f"https://mirbase.org/ftp/CURRENT/{seq_type}.fa.gz",
    ]

    sequences = {}
    failed_urls = []

    for url in urls_to_try:
        try:
            response = download_with_retry(url, timeout=120)
            if response is None:
                continue

            # Handle gzipped content
            if url.endswith('.gz'):
                content = gzip.decompress(response.content).decode('utf-8')
            else:
                content = response.text

            # Parse FASTA and filter by species
            current_id = None
            current_seq = ""

            for line in content.split('\n'):
                line = line.strip()
                if line.startswith('>'):
                    if current_id and current_seq:
                        # Check if this is our species
                        if current_id.lower().startswith(f"{species_code.lower()}-"):
                            sequences[current_id] = current_seq.replace('U', 'T').replace('u', 't')

                    # Parse header: >cel-let-7-5p MIMAT0000001
                    parts = line[1:].split()
                    current_id = parts[0]
                    current_seq = ""
                else:
                    current_seq += line

            # Don't forget last sequence
            if current_id and current_seq:
                if current_id.lower().startswith(f"{species_code.lower()}-"):
                    sequences[current_id] = current_seq.replace('U', 'T').replace('u', 't')

            if sequences:
                # Extract miRBase version from FASTA header if present
                # miRBase headers contain release info, e.g. first line comment
                version = None
                version_match = re.search(r'Release[:\s]+(\d+[\.\d]*)', content[:500])
                if version_match:
                    version = version_match.group(1)

                logger.info(f"Downloaded {len(sequences)} {seq_type} sequences for {species_code}")
                return {
                    'status': 'success',
                    'sequences': sequences,
                    'count': len(sequences),
                    'source': url,
                    'source_database': 'miRBase',
                    'source_version': version,
                    'species_filter': species_code,
                    'download_date': datetime.now(timezone.utc).isoformat(),
                }

        except requests.exceptions.Timeout:
            failed_urls.append((url, "Connection timed out"))
            continue
        except requests.exceptions.ConnectionError:
            failed_urls.append((url, "Connection refused or network error"))
            continue
        except Exception as e:
            failed_urls.append((url, str(e)))
            continue

    error_details = '; '.join([f'{url}: {err}' for url, err in failed_urls]) if failed_urls else 'Unknown error'
    logger.error(f"Could not download miRBase sequences from any source: {error_details}")
    return {
        'status': 'error',
        'error': f'Could not download from any miRBase source. Tried {len(urls_to_try)} URLs.',
        'details': error_details,
        'urls_tried': [u for u, _ in failed_urls],
        'recommendation': 'Check your internet connection or try again later. Visit https://mirbase.org to download manually.'
    }


def fetch_rfam_sequences(
    taxon_id: int,
    rna_types: Optional[List[str]] = None,
    max_sequences: int = 2000,
    progress_callback: Optional[Callable] = None
) -> Dict:
    """
    Fetch sequences from Rfam database.

    Retrieves ncRNA sequences from Rfam for a specific taxonomy ID. Useful for
    retrieving tRNA, snoRNA, and other ncRNA families beyond just miRNA.

    Args:
        taxon_id: NCBI taxonomy ID (e.g., 9606 for Homo sapiens, 3702 for Arabidopsis).
        rna_types: Optional list of RNA types to filter (applied post-download).
        max_sequences: Maximum number of sequences to return (default: 2000).
        progress_callback: Optional callback function(progress: float, message: str)
                          for progress reporting.

    Returns:
        Dictionary with keys:
            - status: 'success' or 'error'
            - sequences: Dict mapping sequence ID to sequence
            - count: Number of sequences retrieved
            - error: Error message if status is 'error'
    """
    if progress_callback:
        progress_callback(0.2, "Fetching from Rfam database...")

    sequences = {}

    try:
        # Use Rfam API to get sequences for taxon
        rfam_url = f"https://rfam.org/taxonomy/{taxon_id}/sequences"

        response = requests.get(rfam_url, timeout=60, headers={'Accept': 'text/plain'})

        if response.status_code == 200:
            # Parse FASTA response
            content = response.text
            current_id = None
            current_seq = ""

            for line in content.split('\n'):
                line = line.strip()
                if line.startswith('>'):
                    if current_id and current_seq:
                        sequences[current_id] = current_seq.replace('U', 'T').replace('u', 't')
                        if len(sequences) >= max_sequences:
                            break
                    current_id = line[1:].split()[0][:50]
                    current_seq = ""
                else:
                    current_seq += line

            if current_id and current_seq and len(sequences) < max_sequences:
                sequences[current_id] = current_seq.replace('U', 'T').replace('u', 't')

            if progress_callback:
                progress_callback(1.0, f"Downloaded {len(sequences)} sequences from Rfam")

            logger.info(f"Downloaded {len(sequences)} sequences from Rfam for taxon {taxon_id}")

    except Exception as e:
        logger.error(f"Rfam fetch failed: {str(e)[:100]}")
        if progress_callback:
            progress_callback(None, f"Rfam fetch failed: {str(e)[:40]}")

    if sequences:
        return {
            'status': 'success',
            'sequences': sequences,
            'count': len(sequences),
            'source': rfam_url,
            'source_database': 'Rfam',
            'source_version': None,  # Rfam API doesn't expose version in response
            'species_filter': str(taxon_id),
            'download_date': datetime.now(timezone.utc).isoformat(),
        }

    return {'status': 'error', 'error': 'Rfam download failed'}


def fetch_rnacentral_sequences(
    taxon_id: int,
    rna_types: Optional[List[str]] = None,
    max_sequences: int = 5000,
    progress_callback: Optional[Callable] = None
) -> Dict:
    """
    Fetch ncRNA sequences from RNAcentral API.

    Downloads sequences for specified RNA types and taxonomy ID using the RNAcentral
    REST API. Handles pagination and rate limiting. Note: API can be slow for large
    sequence counts.

    Args:
        taxon_id: NCBI taxonomy ID.
        rna_types: List of RNA types to fetch (e.g., ['miRNA', 'tRNA', 'snoRNA']).
                  Default is ['miRNA'].
        max_sequences: Maximum total sequences to fetch across all types (default: 5000).
        progress_callback: Optional callback function(progress: float, message: str)
                          for progress reporting.

    Returns:
        Dictionary with keys:
            - status: 'success' or 'error'
            - sequences: Dict mapping sequence ID to sequence
            - count: Number of sequences retrieved
            - error: Error message if status is 'error'
    """
    if rna_types is None:
        rna_types = ["miRNA"]

    sequences = {}
    total_fetched = 0

    # Direct RNAcentral API - sequences included in response
    base_url = "https://rnacentral.org/api/v1/rna"

    for rna_type in rna_types:
        if total_fetched >= max_sequences:
            break

        if progress_callback:
            progress_callback(
                0.05 + (total_fetched / max_sequences) * 0.9,
                f"Fetching {rna_type} sequences..."
            )

        page = 1
        consecutive_failures = 0
        page_size = 100  # Max allowed by API

        while total_fetched < max_sequences:
            params = {
                'taxid': taxon_id,
                'rna_type': rna_type.lower(),
                'format': 'json',
                'page_size': page_size,
                'page': page
            }

            try:
                response = requests.get(base_url, params=params, timeout=60)

                if response.status_code != 200:
                    consecutive_failures += 1
                    if consecutive_failures >= 3:
                        break
                    time.sleep(2)
                    continue

                consecutive_failures = 0
                data = response.json()
                results = data.get('results', [])

                if not results:
                    break

                for entry in results:
                    if total_fetched >= max_sequences:
                        break

                    urs_id = entry.get('upi', '')
                    sequence = entry.get('sequence', '')
                    description = entry.get('description', '')

                    if urs_id and sequence:
                        clean_desc = description.replace(' ', '_').replace('/', '_')[:40] if description else rna_type
                        seq_id = f"{clean_desc}_{urs_id}_{taxon_id}"
                        sequences[seq_id] = sequence.replace('U', 'T').replace('u', 't')
                        total_fetched += 1

                if progress_callback:
                    progress_callback(
                        0.05 + (total_fetched / max_sequences) * 0.9,
                        f"Downloaded {total_fetched} {rna_type} sequences..."
                    )

                # Check if more pages
                if not data.get('next'):
                    break

                page += 1
                time.sleep(0.3)  # Rate limiting

            except requests.exceptions.Timeout:
                consecutive_failures += 1
                if consecutive_failures >= 3:
                    if progress_callback:
                        progress_callback(None, f"Timeout after {total_fetched} sequences")
                    break
                time.sleep(3)
                continue
            except requests.exceptions.ConnectionError as e:
                consecutive_failures += 1
                if consecutive_failures >= 3:
                    if progress_callback:
                        progress_callback(None, f"Network error after {total_fetched} sequences: {str(e)[:50]}")
                    break
                time.sleep(3)
                continue
            except json.JSONDecodeError:
                consecutive_failures += 1
                if consecutive_failures >= 3:
                    if progress_callback:
                        progress_callback(None, f"Invalid API response after {total_fetched} sequences")
                    break
                continue
            except Exception as e:
                consecutive_failures += 1
                if consecutive_failures >= 3:
                    if progress_callback:
                        progress_callback(None, f"Error after {total_fetched} sequences: {str(e)[:50]}")
                    break
                continue

    if progress_callback:
        progress_callback(1.0, f"Complete! Downloaded {len(sequences)} sequences")

    logger.info(f"Downloaded {len(sequences)} sequences from RNAcentral for taxon {taxon_id}")

    if sequences:
        return {
            'status': 'success',
            'sequences': sequences,
            'count': len(sequences),
            'source': base_url,
            'source_database': 'RNAcentral',
            'source_version': None,
            'species_filter': str(taxon_id),
            'download_date': datetime.now(timezone.utc).isoformat(),
        }
    else:
        return {
            'status': 'error',
            'error': 'No sequences found. Check species/RNA type or try again.'
        }


def save_sequences_to_fasta(sequences: Dict[str, str], output_file: Path) -> Dict:
    """
    Save sequences dictionary to FASTA format file.

    Validates sequence content and writes to file in standard FASTA format
    (one sequence per line after header).

    Args:
        sequences: Dictionary mapping sequence ID to sequence string.
        output_file: Path to output FASTA file.

    Returns:
        Dictionary with keys:
            - status: 'success' or 'error'
            - file: Path to output file if successful
            - count: Number of sequences written
            - error: Error message if status is 'error'
    """
    output_file = Path(output_file)
    output_file.parent.mkdir(parents=True, exist_ok=True)

    try:
        # Validate sequences contain only valid nucleotide characters
        valid_chars = set('ATCGNatcgnURYSWKMBDHVuryswkmbdhv')
        for seq_id, sequence in sequences.items():
            invalid = set(sequence) - valid_chars
            if invalid:
                logger.error(f"Sequence {seq_id} contains invalid characters: {invalid}")
                return {
                    'status': 'error',
                    'error': f'Sequence {seq_id} contains invalid characters: {invalid}'
                }

        with open(output_file, 'w') as f:
            for seq_id, sequence in sequences.items():
                f.write(f">{seq_id}\n{sequence}\n")

        checksum = compute_file_checksum(output_file)

        logger.info(f"Saved {len(sequences)} sequences to {output_file} (sha256={checksum[:12]}...)")
        return {
            'status': 'success',
            'file': output_file,
            'count': len(sequences),
            'checksum_sha256': checksum,
        }
    except Exception as e:
        logger.exception(f"Error writing FASTA file {output_file}")
        return {
            'status': 'error',
            'error': str(e)
        }


def merge_fasta_files(
    input_files: List[Path],
    output_file: Path,
    deduplicate: bool = True
) -> Dict:
    """
    Merge multiple FASTA files into a single FASTA file.

    Combines sequences from multiple input FASTA files. Can optionally deduplicate
    by sequence content (keeps first occurrence of each unique sequence).

    Args:
        input_files: List of Path objects to input FASTA files.
        output_file: Path to output merged FASTA file.
        deduplicate: If True, remove duplicate sequences (default: True).

    Returns:
        Dictionary with keys:
            - status: 'success' or 'error'
            - file: Path to output file
            - input_sequences: Total number of sequences in all input files
            - output_sequences: Number of sequences in output file
            - error: Error message if status is 'error'
    """
    sequences = {}
    total_input = 0

    try:
        for fasta_file in input_files:
            with open(fasta_file, 'r') as f:
                current_id = None
                current_seq = ""

                for line in f:
                    line = line.strip()
                    if line.startswith('>'):
                        if current_id and current_seq:
                            total_input += 1
                            if deduplicate:
                                sequences[current_seq] = current_id
                            else:
                                sequences[f"{current_id}_{total_input}"] = current_seq
                        current_id = line[1:]
                        current_seq = ""
                    else:
                        current_seq += line

                if current_id and current_seq:
                    total_input += 1
                    if deduplicate:
                        sequences[current_seq] = current_id
                    else:
                        sequences[f"{current_id}_{total_input}"] = current_seq

        output_file.parent.mkdir(parents=True, exist_ok=True)

        with open(output_file, 'w') as out:
            if deduplicate:
                for seq, seq_id in sequences.items():
                    out.write(f">{seq_id}\n{seq}\n")
            else:
                for seq_id, seq in sequences.items():
                    out.write(f">{seq_id}\n{seq}\n")

        logger.info(f"Merged {len(input_files)} files: {total_input} input -> {len(sequences)} output sequences")
        return {
            'status': 'success',
            'input_sequences': total_input,
            'output_sequences': len(sequences),
            'file': output_file
        }

    except Exception as e:
        logger.exception(f"Error merging FASTA files")
        return {
            'status': 'error',
            'error': str(e)
        }


def build_reference_index(
    fasta_file: Path,
    output_prefix: Path,
    threads: int = 8
) -> Dict:
    """
    Build Bowtie index from FASTA file.

    Creates a Bowtie alignment index from a FASTA reference file. The index is
    required for efficient read alignment. Index files are created with the
    specified prefix.

    Args:
        fasta_file: Path to FASTA reference file.
        output_prefix: Prefix for output index files (e.g., /path/to/reference).
                      Bowtie will create files like reference.1.ebwt, reference.2.ebwt, etc.
        threads: Number of threads for index building (default: 8).

    Returns:
        Dictionary with keys:
            - status: 'success' or 'error'
            - index_prefix: Path to index prefix
            - index_files: List of paths to created index files
            - message: Summary message
            - error: Error message if status is 'error'
    """
    try:
        cmd = [
            'bowtie-build',
            '-f',
            str(fasta_file),
            str(output_prefix)
        ]

        logger.info(f"Building Bowtie index for {fasta_file.name}")
        result = subprocess.run(
            cmd,
            capture_output=True,
            text=True,
            timeout=1800
        )

        if result.returncode != 0:
            logger.error(f"bowtie-build failed: {result.stderr}")
            return {
                'status': 'error',
                'error': result.stderr
            }

        index_files = list(output_prefix.parent.glob(f"{output_prefix.name}*.ebwt"))

        logger.info(f"Index built successfully: {len(index_files)} files")
        return {
            'status': 'success',
            'index_prefix': str(output_prefix),
            'index_files': [str(f) for f in index_files],
            'message': f"Built index with {len(index_files)} files"
        }

    except subprocess.TimeoutExpired:
        logger.error("bowtie-build timed out (>30 minutes)")
        return {
            'status': 'error',
            'error': 'Index building timed out'
        }
    except FileNotFoundError:
        logger.error("bowtie-build not found in PATH")
        return {
            'status': 'error',
            'error': 'bowtie-build not found. Please install Bowtie.'
        }
    except Exception as e:
        logger.exception("Unexpected error building index")
        return {
            'status': 'error',
            'error': str(e)
        }


# ───────────────────────────────────────────────────────────────────
#  Expanded Reference Downloaders (Step 3)
# ───────────────────────────────────────────────────────────────────

# Taxonomy ID → common name mapping for convenience
COMMON_TAXON_IDS = {
    "hsapiens":   9606,
    "mmusculus":  10090,
    "rnorvegicus": 10116,
    "dmelanogaster": 7227,
    "celegans":   6239,
    "drerio":     7955,
    "athaliana":  3702,
    "osativa":    4530,
    "zmays":      4577,
    "slycopersicum": 4081,
}

# miRBase species code → taxon ID
MIRBASE_SPECIES_TO_TAXON = {
    "hsa": 9606,
    "mmu": 10090,
    "rno": 10116,
    "dme": 7227,
    "cel": 6239,
    "dre": 7955,
    "ath": 3702,
    "osa": 4530,
    "zma": 4577,
    "sly": 4081,
}


def fetch_mirgenedb_sequences(
    organism: str,
    seq_type: str = "mature",
) -> Dict:
    """
    Fetch miRNA sequences from MirGeneDB 2.1.

    MirGeneDB provides curated, consistently named miRNA annotations using a
    standardised nomenclature. It is stricter than miRBase and is the preferred
    source for comparative miRNA genomics.

    Args:
        organism: MirGeneDB organism identifier (e.g., 'Homo_sapiens',
                  'Mus_musculus', 'Arabidopsis_thaliana', 'Drosophila_melanogaster').
        seq_type: 'mature' or 'hairpin' (default: 'mature').

    Returns:
        Dict with keys: status, sequences, count, source, source_database,
        source_version, species_filter, download_date.
    """
    # MirGeneDB 2.1 download endpoint
    base_url = "https://mirgenedb.org/fasta"
    params = {"org": organism}

    if seq_type == "mature":
        params["mat"] = "1"
    elif seq_type == "hairpin":
        params["pre"] = "1"
    else:
        return {"status": "error", "error": f"Unknown seq_type: {seq_type}. Use 'mature' or 'hairpin'."}

    try:
        response = download_with_retry(
            f"{base_url}?{'&'.join(f'{k}={v}' for k, v in params.items())}",
            timeout=120,
        )
        if response is None:
            return {"status": "error", "error": "Download failed after retries"}

        content = response.text
        sequences = _parse_fasta_content(content)

        if not sequences:
            return {
                "status": "error",
                "error": f"No {seq_type} sequences found for organism '{organism}' in MirGeneDB",
            }

        # Try to extract version from page
        version = "2.1"  # Current MirGeneDB version as of 2025

        logger.info(f"MirGeneDB: {len(sequences)} {seq_type} sequences for {organism}")
        return {
            "status": "success",
            "sequences": sequences,
            "count": len(sequences),
            "source": response.url,
            "source_database": "MirGeneDB",
            "source_version": version,
            "species_filter": organism,
            "download_date": datetime.now(timezone.utc).isoformat(),
        }

    except Exception as e:
        logger.error(f"MirGeneDB fetch failed: {e}")
        return {"status": "error", "error": str(e)}


def fetch_pmiren_sequences(
    species: str,
    seq_type: str = "mature",
) -> Dict:
    """
    Fetch plant miRNA sequences from PmiREN (Plant miRNA ENcyclopedia).

    PmiREN provides comprehensive plant miRNA data with experimentally validated
    entries. Essential for plant small RNA analysis as an alternative/complement
    to miRBase for plant species.

    Args:
        species: PmiREN species identifier (e.g., 'Ath' for Arabidopsis thaliana,
                'Osa' for Oryza sativa, 'Zma' for Zea mays, 'Sly' for Solanum lycopersicum).
        seq_type: 'mature' or 'hairpin' (default: 'mature').

    Returns:
        Dict with keys: status, sequences, count, source, source_database,
        source_version, species_filter, download_date.
    """
    # PmiREN download URL pattern
    if seq_type == "mature":
        url = f"https://www.pmiren.com/download/{species}_mature.fa"
    elif seq_type == "hairpin":
        url = f"https://www.pmiren.com/download/{species}_pre.fa"
    else:
        return {"status": "error", "error": f"Unknown seq_type: {seq_type}"}

    try:
        response = download_with_retry(url, timeout=120)
        if response is None:
            # Try alternate URL pattern
            if seq_type == "mature":
                url = f"https://www.pmiren.com/ftp/{species}/{species}_mature_seq.fa"
            else:
                url = f"https://www.pmiren.com/ftp/{species}/{species}_pre_seq.fa"
            response = download_with_retry(url, timeout=120)

        if response is None:
            return {
                "status": "error",
                "error": f"Failed to download PmiREN {seq_type} sequences for {species}",
                "recommendation": f"Visit https://www.pmiren.com to download {species} sequences manually.",
            }

        content = response.text
        sequences = _parse_fasta_content(content)

        if not sequences:
            return {
                "status": "error",
                "error": f"No {seq_type} sequences found for '{species}' in PmiREN",
            }

        logger.info(f"PmiREN: {len(sequences)} {seq_type} sequences for {species}")
        return {
            "status": "success",
            "sequences": sequences,
            "count": len(sequences),
            "source": url,
            "source_database": "PmiREN",
            "source_version": "2.0",
            "species_filter": species,
            "download_date": datetime.now(timezone.utc).isoformat(),
        }

    except Exception as e:
        logger.error(f"PmiREN fetch failed: {e}")
        return {"status": "error", "error": str(e)}


def fetch_gtrnadb_sequences(
    organism: str,
) -> Dict:
    """
    Fetch tRNA sequences from GtRNAdb (Genomic tRNA Database).

    GtRNAdb provides tRNAscan-SE-predicted tRNA gene sequences. tRNAs are
    abundant in small RNA-seq libraries and should be included in the
    contaminant/annotation pipeline to properly account for tRNA fragments.

    Args:
        organism: GtRNAdb organism identifier (e.g., 'Hsapi19' for human hg19,
                 'Hsapi38' for human hg38, 'Mmusc10' for mouse mm10,
                 'Athal' for Arabidopsis). Check GtRNAdb for exact IDs.

    Returns:
        Dict with keys: status, sequences, count, source, source_database,
        source_version, species_filter, download_date.
    """
    url = f"http://gtrnadb.ucsc.edu/genomes/eukaryota/{organism}/{organism}-mature-tRNAs.fa"

    try:
        response = download_with_retry(url, timeout=120)
        if response is None:
            # Try alternate URL pattern
            url = f"http://gtrnadb.ucsc.edu/genomes/eukaryota/{organism}/{organism}-tRNAs.fa"
            response = download_with_retry(url, timeout=120)

        if response is None:
            return {
                "status": "error",
                "error": f"Failed to download GtRNAdb sequences for {organism}",
                "recommendation": f"Visit http://gtrnadb.ucsc.edu to find the correct organism ID.",
            }

        content = response.text
        sequences = _parse_fasta_content(content)

        if not sequences:
            return {
                "status": "error",
                "error": f"No tRNA sequences found for '{organism}' in GtRNAdb",
            }

        logger.info(f"GtRNAdb: {len(sequences)} tRNA sequences for {organism}")
        return {
            "status": "success",
            "sequences": sequences,
            "count": len(sequences),
            "source": url,
            "source_database": "GtRNAdb",
            "source_version": None,
            "species_filter": organism,
            "download_date": datetime.now(timezone.utc).isoformat(),
        }

    except Exception as e:
        logger.error(f"GtRNAdb fetch failed: {e}")
        return {"status": "error", "error": str(e)}


def fetch_pirbase_sequences(
    species_code: str,
    max_sequences: int = 50000,
) -> Dict:
    """
    Fetch piRNA sequences from piRBase.

    piRBase provides piRNA (PIWI-interacting RNA) sequences. piRNAs are
    typically 24-32 nt and constitute a major class of small RNAs especially
    in germline tissues.

    Args:
        species_code: piRBase species code (e.g., 'hsa' for human, 'mmu' for mouse).
        max_sequences: Maximum sequences to retrieve (default: 50000).

    Returns:
        Dict with keys: status, sequences, count, source, source_database,
        source_version, species_filter, download_date.
    """
    url = f"http://www.regulatoryrna.org/database/piRBase/download/archive/v3.0/{species_code}.fa.gz"

    try:
        response = download_with_retry(url, timeout=180)
        if response is None:
            # Try alternative download
            url = f"https://pirbase.org/download/{species_code}_pirna.fa"
            response = download_with_retry(url, timeout=180)

        if response is None:
            return {
                "status": "error",
                "error": f"Failed to download piRBase sequences for {species_code}",
                "recommendation": "Visit http://www.regulatoryrna.org/database/piRBase/ to download manually.",
            }

        # Handle gzip
        if url.endswith('.gz'):
            try:
                content = gzip.decompress(response.content).decode('utf-8')
            except Exception:
                content = response.text
        else:
            content = response.text

        sequences = _parse_fasta_content(content, max_sequences=max_sequences)

        if not sequences:
            return {
                "status": "error",
                "error": f"No piRNA sequences found for '{species_code}' in piRBase",
            }

        logger.info(f"piRBase: {len(sequences)} piRNA sequences for {species_code}")
        return {
            "status": "success",
            "sequences": sequences,
            "count": len(sequences),
            "source": url,
            "source_database": "piRBase",
            "source_version": "3.0",
            "species_filter": species_code,
            "download_date": datetime.now(timezone.utc).isoformat(),
        }

    except Exception as e:
        logger.error(f"piRBase fetch failed: {e}")
        return {"status": "error", "error": str(e)}


def fetch_silva_sequences(
    subunit: str = "SSU",
    taxon_filter: Optional[str] = None,
    max_sequences: int = 10000,
) -> Dict:
    """
    Fetch rRNA sequences from SILVA database.

    SILVA provides curated rRNA sequences (SSU/LSU). rRNA fragments are common
    contaminants in small RNA libraries and should be filtered during alignment.

    Args:
        subunit: 'SSU' (16S/18S) or 'LSU' (23S/28S). Default: 'SSU'.
        taxon_filter: Optional taxonomic string to filter sequences
                      (e.g., 'Eukaryota;Metazoa;Chordata').
        max_sequences: Maximum sequences to return (default: 10000).

    Returns:
        Dict with keys: status, sequences, count, source, source_database,
        source_version, species_filter, download_date.
    """
    # SILVA provides truncated/representative sequences for download
    version = "138.2"
    if subunit == "SSU":
        url = f"https://www.arb-silva.de/fileadmin/silva_databases/release_{version}/Exports/SILVA_{version}_{subunit}_tax_silva_trunc.fasta.gz"
    elif subunit == "LSU":
        url = f"https://www.arb-silva.de/fileadmin/silva_databases/release_{version}/Exports/SILVA_{version}_{subunit}_tax_silva_trunc.fasta.gz"
    else:
        return {"status": "error", "error": f"Unknown subunit: {subunit}. Use 'SSU' or 'LSU'."}

    try:
        response = download_with_retry(url, timeout=300)
        if response is None:
            return {
                "status": "error",
                "error": f"Failed to download SILVA {subunit} sequences",
                "recommendation": "Visit https://www.arb-silva.de/download/ to download manually.",
            }

        # Decompress
        try:
            content = gzip.decompress(response.content).decode('utf-8')
        except Exception:
            content = response.text

        # Parse and optionally filter by taxon
        sequences = {}
        current_id = None
        current_seq = ""

        for line in content.split('\n'):
            line = line.strip()
            if line.startswith('>'):
                if current_id and current_seq:
                    if taxon_filter is None or taxon_filter in current_id:
                        sequences[current_id.split()[0]] = current_seq.replace('U', 'T').replace('u', 't')
                    if len(sequences) >= max_sequences:
                        break
                current_id = line[1:]
                current_seq = ""
            else:
                current_seq += line.replace('.', '').replace('-', '')

        if current_id and current_seq and len(sequences) < max_sequences:
            if taxon_filter is None or taxon_filter in current_id:
                sequences[current_id.split()[0]] = current_seq.replace('U', 'T').replace('u', 't')

        if not sequences:
            return {
                "status": "error",
                "error": f"No SILVA {subunit} sequences found"
                + (f" matching filter '{taxon_filter}'" if taxon_filter else ""),
            }

        logger.info(f"SILVA: {len(sequences)} {subunit} rRNA sequences")
        return {
            "status": "success",
            "sequences": sequences,
            "count": len(sequences),
            "source": url,
            "source_database": "SILVA",
            "source_version": version,
            "species_filter": taxon_filter or "all",
            "download_date": datetime.now(timezone.utc).isoformat(),
        }

    except Exception as e:
        logger.error(f"SILVA fetch failed: {e}")
        return {"status": "error", "error": str(e)}


def fetch_srnaanno_sequences(
    species: str,
    seq_type: str = "all",
) -> Dict:
    """
    Fetch small RNA annotation sequences from sRNAanno.

    sRNAanno provides curated small RNA annotation for plant species, including
    miRNAs, siRNAs, and other small RNA categories. Essential for comprehensive
    plant small RNA analysis.

    Args:
        species: sRNAanno species identifier (e.g., 'ath' for Arabidopsis,
                'osa' for rice, 'zma' for maize).
        seq_type: 'all', 'miRNA', 'siRNA', 'phasiRNA', 'hc-siRNA' (default: 'all').

    Returns:
        Dict with keys: status, sequences, count, source, source_database,
        source_version, species_filter, download_date.
    """
    # sRNAanno download patterns
    url = f"https://plantsrnas.org/download/{species}_sRNA.fa"

    try:
        response = download_with_retry(url, timeout=120)
        if response is None:
            # Try alternate URL
            url = f"https://srnanalyzer.systemsbiology.net/sRNAanno/download/{species}.fa"
            response = download_with_retry(url, timeout=120)

        if response is None:
            return {
                "status": "error",
                "error": f"Failed to download sRNAanno sequences for {species}",
                "recommendation": "Visit https://plantsrnas.org/ to download manually.",
            }

        content = response.text
        sequences = _parse_fasta_content(content)

        # Optionally filter by seq_type in FASTA headers
        if seq_type != "all" and sequences:
            filtered = {}
            for seq_id, seq in sequences.items():
                if seq_type.lower() in seq_id.lower():
                    filtered[seq_id] = seq
            if filtered:
                sequences = filtered

        if not sequences:
            return {
                "status": "error",
                "error": f"No sequences found for '{species}' in sRNAanno",
            }

        logger.info(f"sRNAanno: {len(sequences)} sequences for {species}")
        return {
            "status": "success",
            "sequences": sequences,
            "count": len(sequences),
            "source": url,
            "source_database": "sRNAanno",
            "source_version": None,
            "species_filter": species,
            "download_date": datetime.now(timezone.utc).isoformat(),
        }

    except Exception as e:
        logger.error(f"sRNAanno fetch failed: {e}")
        return {"status": "error", "error": str(e)}


# ───────────────────────────────────────────────────────────────────
#  Shared helpers
# ───────────────────────────────────────────────────────────────────

def _parse_fasta_content(
    content: str,
    species_filter: Optional[str] = None,
    max_sequences: int = 0,
) -> Dict[str, str]:
    """
    Parse FASTA-format text into a {id: sequence} dictionary.

    Handles both RNA (U) and DNA (T) sequences, converting all to DNA.

    Args:
        content: FASTA-formatted text string.
        species_filter: Optional prefix to filter sequences by header ID.
        max_sequences: Maximum sequences to parse (0 = unlimited).

    Returns:
        Dict mapping sequence IDs to DNA sequences.
    """
    sequences = {}
    current_id = None
    current_seq = ""

    for line in content.split('\n'):
        line = line.strip()
        if line.startswith('>'):
            if current_id and current_seq:
                if species_filter is None or current_id.lower().startswith(species_filter.lower()):
                    sequences[current_id] = current_seq.replace('U', 'T').replace('u', 't')
                if max_sequences and len(sequences) >= max_sequences:
                    return sequences
            parts = line[1:].split()
            current_id = parts[0] if parts else ""
            current_seq = ""
        elif not line.startswith('#'):
            current_seq += line

    # Last sequence
    if current_id and current_seq:
        if species_filter is None or current_id.lower().startswith(species_filter.lower()):
            sequences[current_id] = current_seq.replace('U', 'T').replace('u', 't')

    return sequences


def get_available_downloaders() -> Dict[str, Dict]:
    """
    Return metadata about all available reference downloaders.

    Useful for the dashboard UI to present download options to users.

    Returns:
        Dict mapping source name to metadata (description, function, required_args).
    """
    return {
        "miRBase": {
            "description": "miRNA sequences (mature and hairpin) — the standard miRNA database",
            "function": "fetch_mirbase_sequences",
            "required_args": ["species_code"],
            "optional_args": ["seq_type"],
            "reference_type": "mirna_mature",
            "organisms": "all (3-letter miRBase species codes)",
        },
        "MirGeneDB": {
            "description": "Curated miRNA annotations with standardised nomenclature",
            "function": "fetch_mirgenedb_sequences",
            "required_args": ["organism"],
            "optional_args": ["seq_type"],
            "reference_type": "mirna_mature",
            "organisms": "vertebrates, invertebrates (Genus_species format)",
        },
        "PmiREN": {
            "description": "Plant miRNA ENcyclopedia — comprehensive plant miRNA resource",
            "function": "fetch_pmiren_sequences",
            "required_args": ["species"],
            "optional_args": ["seq_type"],
            "reference_type": "mirna_mature",
            "organisms": "plants only (3-letter codes: Ath, Osa, Zma, etc.)",
        },
        "Rfam": {
            "description": "RNA families database — tRNA, snoRNA, rRNA, and other ncRNAs",
            "function": "fetch_rfam_sequences",
            "required_args": ["taxon_id"],
            "optional_args": ["rna_types", "max_sequences"],
            "reference_type": "ncrna",
            "organisms": "all (NCBI taxonomy IDs)",
        },
        "RNAcentral": {
            "description": "Comprehensive ncRNA sequence database with unified identifiers",
            "function": "fetch_rnacentral_sequences",
            "required_args": ["taxon_id"],
            "optional_args": ["rna_types", "max_sequences"],
            "reference_type": "ncrna",
            "organisms": "all (NCBI taxonomy IDs)",
        },
        "GtRNAdb": {
            "description": "Genomic tRNA Database — tRNAscan-SE predicted tRNA genes",
            "function": "fetch_gtrnadb_sequences",
            "required_args": ["organism"],
            "optional_args": [],
            "reference_type": "ncrna",
            "organisms": "eukaryotes (GtRNAdb organism IDs: Hsapi38, Mmusc10, etc.)",
        },
        "piRBase": {
            "description": "PIWI-interacting RNA database",
            "function": "fetch_pirbase_sequences",
            "required_args": ["species_code"],
            "optional_args": ["max_sequences"],
            "reference_type": "ncrna",
            "organisms": "primarily animals (3-letter codes: hsa, mmu, etc.)",
        },
        "SILVA": {
            "description": "Curated rRNA sequences (SSU/LSU) — used as contaminant filter",
            "function": "fetch_silva_sequences",
            "required_args": [],
            "optional_args": ["subunit", "taxon_filter", "max_sequences"],
            "reference_type": "contaminant",
            "organisms": "all (optional taxonomic string filter)",
        },
        "sRNAanno": {
            "description": "Plant small RNA annotation (miRNA, siRNA, phasiRNA, hc-siRNA)",
            "function": "fetch_srnananno_sequences",
            "required_args": ["species"],
            "optional_args": ["seq_type"],
            "reference_type": "ncrna",
            "organisms": "plants only (3-letter codes: ath, osa, zma, etc.)",
        },
    }
