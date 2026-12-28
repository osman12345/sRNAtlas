"""Demo data: MCF-7 cells after 48 h of hypoxia, compared with the published result.

Reads: GEO GSE47602, downloaded from the European Nucleotide Archive.
Published values: Tables 1 and 2 of Camps et al. 2014, Molecular Cancer 13:28 (CC BY).
"""

import gzip
import hashlib
import io
import itertools
import os
import tempfile
import time
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
from typing import Callable, Dict, Iterable, Optional

import numpy as np
import pandas as pd
import requests

DATA = Path(__file__).parent.parent / "data" / "demo"
ADAPTER = "ATCTCGTATGCCGTCTTCTGCTTG"  # Illumina small RNA v1.5
ADAPTER_PRESET = "Illumina Small RNA v1.5"
SPECIES = "hsa"
REFERENCE_LEVEL, TEST_LEVEL = "normoxia", "hypoxia_48h"
PAPER = "Camps et al. 2014, Molecular Cancer 13:28"
PAPER_URL = "https://doi.org/10.1186/1476-4598-13-28"
GEO_URL = "https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE47602"

READS = 1_000_000        # the first reads of each run
PART = 4_000_000         # bytes per request
COMPRESSED = 31_000_000  # bytes that hold these reads in every run
# sample: (run, SHA-256 of the uncompressed first READS reads)
RUNS = {
    "normoxia_1": ("SRR873382", "7b83179e55a8361b9ad91d77a7cbca0df624db0b1768e1c42d9c659d44b47a52"),
    "normoxia_2": ("SRR873383", "583ca591dd5aab66598c61776e4aad917d04c87b02ced2e0214f43f86003c626"),
    "hypoxia_48h_1": ("SRR873388", "b599629f77cdb479fba2af2209fadfe366d9af6ae1a48899d7186e560b773e93"),
    "hypoxia_48h_2": ("SRR873389", "81dc0ca4fe4984dcf0fcdb70b3ba43d22ecb44109839fde60adbea1bdea8ca57"),
}


def demo_metadata() -> pd.DataFrame:
    return pd.DataFrame({"sample": list(RUNS), "condition": [s.rsplit("_", 1)[0] for s in RUNS]})


def demo_counts() -> pd.DataFrame:
    """Counts made from the demo reads with sRNAtlas."""
    return pd.read_csv(DATA / "counts.csv", index_col=0)


def is_demo(samples: Iterable) -> bool:
    return {str(s) for s in samples} == set(RUNS)


def _fetch(url: str, start: int, end: int, attempts: int = 4) -> bytes:
    """Bytes start..end of a file. A stalled transfer is started again."""
    for attempt in range(1, attempts + 1):
        began, content = time.monotonic(), bytearray()
        try:
            with requests.get(url, headers={"Range": f"bytes={start}-{end}"},
                              stream=True, timeout=(20, 30)) as response:
                response.raise_for_status()
                if response.status_code != 206:
                    raise OSError("the server does not send parts of files")
                for block in response.iter_content(1 << 16):
                    content += block
                    if time.monotonic() - began > 60 * attempt:
                        raise OSError("the transfer is too slow")
            if len(content) != end - start + 1:
                raise OSError("the transfer was cut off")
            return bytes(content)
        except (requests.RequestException, OSError) as error:
            if attempt == attempts:
                raise RuntimeError(f"Download failed: {url} ({error})") from error
            time.sleep(attempt)
    raise AssertionError


def _first_reads(compressed: bytes) -> bytes:
    with gzip.GzipFile(fileobj=io.BytesIO(compressed)) as reads:
        return b"".join(itertools.islice(reads, 4 * READS))


def download_demo(directory: Path, progress: Optional[Callable[[float, str], None]] = None) -> Dict[str, Path]:
    """FASTQ files of the demo samples in ``directory``. Files already there are kept."""
    directory = Path(directory)
    directory.mkdir(parents=True, exist_ok=True)
    paths = {sample: directory / f"{sample}.fastq.gz" for sample in RUNS}
    parts = [(i, min(i + PART, COMPRESSED) - 1) for i in range(0, COMPRESSED, PART)]
    with ThreadPoolExecutor(8) as pool:
        for number, (sample, (run, sha256)) in enumerate(RUNS.items()):
            if progress:
                progress(number / len(RUNS), f"Downloading {sample} ({number + 1} of {len(RUNS)})")
            if paths[sample].is_file():
                continue
            url = f"https://ftp.sra.ebi.ac.uk/vol1/fastq/{run[:6]}/{run}/{run}.fastq.gz"
            reads = _first_reads(b"".join(pool.map(lambda part: _fetch(url, *part), parts)))
            if hashlib.sha256(reads).hexdigest() != sha256:
                raise RuntimeError(f"{run} differs from the expected demo data")
            # Written aside and moved, so other users never see half a file.
            handle, temporary = tempfile.mkstemp(dir=directory, suffix=".part")
            try:
                with os.fdopen(handle, "wb") as out:
                    out.write(gzip.compress(reads, 1))
                os.chmod(temporary, 0o644)
                os.replace(temporary, paths[sample])
            finally:
                Path(temporary).unlink(missing_ok=True)
    if progress:
        progress(1.0, "Demo data ready")
    return paths


def write_demo_project(directory: Path, reference: Path) -> Path:
    """Download the demo and write ``samples.csv`` and ``config.yaml`` for ``srnatlas run``."""
    directory = Path(directory)
    config = directory / "config.yaml"
    if config.exists():
        raise ValueError(f"{config} already exists. Choose another directory.")
    paths = download_demo(directory / "reads")
    table = demo_metadata()
    table.insert(1, "fastq", [f"reads/{paths[s].name}" for s in table["sample"]])
    table.to_csv(directory / "samples.csv", index=False)
    config.write_text(
        f"# {PAPER}, {PAPER_URL}\nsamples: samples.csv\noutdir: results\n"
        f"reference:\n  set: {Path(reference).resolve()}\n"
        f"trimming:\n  adapter: {ADAPTER}\n"
        f"de:\n  condition: condition\n  reference: {REFERENCE_LEVEL}\n  test: {TEST_LEVEL}\n")
    return config


def compare_with_paper(result: pd.DataFrame, counts: pd.DataFrame) -> pd.DataFrame:
    """Published fold changes at 48 h next to those in ``result``.

    One row for every miRNA the paper reports as significant. ``log2FoldChange``
    is missing when the miRNA was not tested, mostly because of too few reads.
    """
    table = pd.read_csv(DATA / "published_48h.csv", keep_default_na=False)
    feature = {name: row for row in counts.index for name in str(row).split("/")}
    rows = table["mirna"].map(feature)
    totals = counts.select_dtypes("number").sum(axis=1)
    table["reads"] = rows.map(totals).fillna(0)
    table["paper_log2"] = np.log2(table.pop("fold_change"))
    for column in ("log2FoldChange", "padj"):
        table[column] = rows.map(result[column])
    table["same_direction"] = (np.sign(table["paper_log2"]) == np.sign(table["log2FoldChange"])).where(
        table["log2FoldChange"].notna())
    return table
