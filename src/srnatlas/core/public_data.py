"""Raw reads from public repositories.

GEO, SRA, ENA, DDBJ and ArrayExpress accessions are looked up in the European
Nucleotide Archive (ENA), which has the reads of all of them as FASTQ files.
"""

import csv
import gzip
import hashlib
import io
import itertools
import os
import re
import tempfile
import threading
import time
from collections import deque
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
from typing import Callable, Dict, Iterator, List, Optional

import pandas as pd
import requests

ENA = "https://www.ebi.ac.uk/ena/portal/api"
GEO_SUMMARY = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esummary.fcgi"
BIOSAMPLES = "https://www.ebi.ac.uk/biosamples/samples"
READS_HOST = "ftp.sra.ebi.ac.uk/"
FIELDS = ("run_accession,experiment_accession,sample_accession,sample_alias,sample_title,scientific_name,library_strategy,"
          "library_layout,instrument_platform,read_count,base_count,fastq_ftp,fastq_bytes,fastq_md5,"
          "study_accession,study_title")

ARCHIVE = re.compile(r"PRJ[A-Z]{2}\d+|[EDS]R[APRSX]\d{6,}|SAM(EA?|[ND])\d+")
SERIES, GEO_SAMPLE, ARRAYEXPRESS = (re.compile(p) for p in (r"GSE\d+", r"GSM\d+", r"E-[A-Z]{4}-\d+"))
MAX_ACCESSIONS = 100
SMALL_RNA = ("miRNA-Seq", "ncRNA-Seq")  # submitters also use RNA-Seq and OTHER for small RNA
PART = 4_000_000  # bytes per request
CONNECTIONS = 4  # the archive refuses connections when there are many
_local = threading.local()


def _get(url: str, params: Optional[Dict] = None, attempts: int = 3) -> requests.Response:
    for attempt in range(1, attempts + 1):
        try:
            response = requests.get(url, params=params, timeout=(20, 60))
            if response.status_code < 500 and response.status_code != 429:
                return response
            problem = f"status {response.status_code}"
        except requests.RequestException as error:
            problem = type(error).__name__
        if attempt < attempts:
            time.sleep(2 * attempt)
    raise RuntimeError(f"{url.split('/')[2]} does not answer ({problem}). Try again later.")


def _runs(endpoint: str, **query) -> List[Dict]:
    response = _get(f"{ENA}/{endpoint}", {"result": "read_run", "format": "tsv", "limit": 0, "fields": FIELDS, **query})
    if response.status_code == 204:
        return []
    if response.status_code != 200:
        raise RuntimeError(f"The European Nucleotide Archive refused the search: {response.text[:200]}")
    return list(csv.DictReader(io.StringIO(response.text), delimiter="\t"))


def _geo_runs(accession: str) -> List[Dict]:
    """Runs of a series or sample that the archive does not list under its GEO name."""
    uid = str((200_000_000 if accession.startswith("GSE") else 300_000_000) + int(accession[3:]))
    response = _get(GEO_SUMMARY, {"db": "gds", "id": uid, "retmode": "json"})
    entry = response.json().get("result", {}).get(uid, {}) if response.status_code == 200 else {}
    if entry.get("accession") != accession:
        return []
    linked = [r["targetobject"] for r in entry.get("extrelations", []) if r.get("relationtype") == "SRA"]
    linked = [a for a in linked + [entry.get("bioproject", "")] if ARCHIVE.fullmatch(a)]
    if not linked:
        return []
    runs = _runs("filereport", accession=linked[0])
    # The project can hold more than this series.
    samples = {s["accession"] for s in entry.get("samples", [])}
    return [r for r in runs if r["sample_alias"] in samples] if samples else runs


def _find(accession: str) -> List[Dict]:
    if ARCHIVE.fullmatch(accession):
        return _runs("filereport", accession=accession)
    if ARRAYEXPRESS.fullmatch(accession):
        return _runs("search", query=f'study_alias="{accession}"')
    if SERIES.fullmatch(accession):
        return _runs("search", query=f'study_alias="{accession}"') or _geo_runs(accession)
    return (_runs("search", query=f'sample_alias="{accession}" OR experiment_alias="{accession}"')
            or _geo_runs(accession))


def parse_accessions(text: str) -> List[str]:
    """Accessions in ``text``, separated by spaces, commas or lines."""
    found = list(dict.fromkeys(a.upper() for a in re.split(r"[\s,;]+", text) if a))
    if not found:
        raise ValueError("Enter an accession.")
    unknown = [a for a in found if not any(p.fullmatch(a) for p in (ARCHIVE, SERIES, GEO_SAMPLE, ARRAYEXPRESS))]
    if unknown:
        raise ValueError(f"Not an accession of a study, sample or run: {', '.join(unknown[:5])}")
    if len(found) > MAX_ACCESSIONS:
        raise ValueError(f"Enter at most {MAX_ACCESSIONS} accessions. A study accession finds all its samples.")
    return found


def clean_name(name: str) -> str:
    """Name that is safe as a file name."""
    return re.sub(r"[^A-Za-z0-9-]+", "_", str(name)).strip("_-")[:80]


def _first_mate(run: Dict) -> Optional[Dict]:
    """The file to use. Read 1 of a pair holds the small RNA from its 5' end."""
    files = [dict(zip(("url", "bytes", "md5"), f)) for f in zip(
        *(run[k].split(";") for k in ("fastq_ftp", "fastq_bytes", "fastq_md5"))) if f[0].startswith(READS_HOST)]
    if not files:
        return None
    chosen = next((f for f in files if f["url"].endswith("_1.fastq.gz")), files[0])
    return {"run": run["run_accession"], "url": "https://" + chosen["url"], "bytes": int(chosen["bytes"]),
            "md5": chosen["md5"], "reads": int(run["read_count"] or 0)}


def _attributes(sample: str) -> Optional[Dict[str, str]]:
    """What the submitter recorded about a sample, for example its treatment. None if it cannot be read."""
    try:
        response = _get(f"{BIOSAMPLES}/{sample}.json", attempts=2)
        if response.status_code != 200:
            return None
        return {name: values[0]["text"] for name, values in response.json()["characteristics"].items()
                if values and "text" in values[0]}
    except (RuntimeError, ValueError, KeyError):
        return None


def find_samples(text: str) -> pd.DataFrame:
    """One row for every sequenced library of the accessions in ``text``.

    ``files`` lists the FASTQ files of a library, one for each run. It is empty
    when the archive has no public FASTQ files for it. ``attributes`` holds the
    metadata of the sample, or None when they could not be read.
    """
    accessions = parse_accessions(text)
    with ThreadPoolExecutor(3) as pool:
        found = dict(zip(accessions, pool.map(_find, accessions)))
    missing = [a for a, runs in found.items() if not runs]
    if missing:
        raise LookupError(f"No public sequencing reads found for {', '.join(missing)}. "
                          "The data may be private, under controlled access, or not from sequencing.")
    libraries: Dict[str, Dict[str, Dict]] = {}
    for run in itertools.chain.from_iterable(found.values()):
        libraries.setdefault(run["experiment_accession"], {})[run["run_accession"]] = run

    rows = []
    for experiment, runs in libraries.items():
        runs = [runs[r] for r in sorted(runs)]
        first = runs[0]
        title = re.sub(r"\s*\(SAM\w+\)$", "", first["sample_title"])
        if not title or re.search(r"\bsample from ", title):  # "Human sample from Homo sapiens"
            title = first["sample_alias"] or experiment
        reads, bases = (sum(int(r[k] or 0) for r in runs) for k in ("read_count", "base_count"))
        mates = 2 if first["library_layout"] == "PAIRED" and "_2.fastq" in first["fastq_ftp"] else 1
        rows.append({
            "sample": clean_name(title) or experiment, "title": title, "experiment": experiment,
            "biosample": first["sample_accession"],
            "organism": first["scientific_name"], "strategy": first["library_strategy"],
            "paired": mates == 2, "platform": first["instrument_platform"],
            "reads": reads, "read_length": round(bases / reads / mates) if reads else 0,
            "files": [f for f in map(_first_mate, runs) if f],
            "study": first["study_accession"], "study_title": first["study_title"],
        })
    table = pd.DataFrame(rows).sort_values(["study", "sample", "experiment"], ignore_index=True)
    table["bytes"] = [sum(f["bytes"] for f in files) for files in table["files"]]
    samples = list(dict.fromkeys(table["biosample"]))
    with ThreadPoolExecutor(8) as pool:
        table["attributes"] = table["biosample"].map(dict(zip(samples, pool.map(_attributes, samples))))
    repeated = table["sample"].str.lower().duplicated(keep=False)
    table.loc[repeated, "sample"] += "_" + table["experiment"]
    return table


def download_size(files: List[Dict], reads: Optional[int] = None) -> int:
    """Bytes to download for the first ``reads`` reads, or for all of them."""
    size, left = 0, reads
    for file in files:
        if reads is None or not file["reads"]:
            size += file["bytes"]
            continue
        size += int(file["bytes"] * min(1, left / file["reads"]))
        left = max(0, left - file["reads"])
    return size


def fetch_part(url: str, start: int, end: int, attempts: int = 10) -> bytes:
    """Bytes start..end of a file. A stalled or refused transfer is started again."""
    if not hasattr(_local, "session"):
        _local.session = requests.Session()  # keeps its connection open
    for attempt in range(1, attempts + 1):
        began, content = time.monotonic(), bytearray()
        try:
            with _local.session.get(url, headers={"Range": f"bytes={start}-{end}"},
                                    stream=True, timeout=(20, 30)) as response:
                response.raise_for_status()
                if response.status_code != 206:
                    raise OSError("the server does not send parts of files")
                for block in response.iter_content(1 << 16):
                    content += block
                    if time.monotonic() - began > 60 * min(attempt, 3):
                        raise OSError("the transfer is too slow")
            if len(content) != end - start + 1:
                raise OSError("the transfer was cut off")
            return bytes(content)
        except (requests.RequestException, OSError) as error:
            if attempt == attempts:
                reason = type(error).__name__ if isinstance(error, requests.RequestException) else error
                raise RuntimeError(f"Download failed: {url} ({reason}).") from error
            time.sleep(min(2 ** attempt, 30))
    raise AssertionError


def _parts(file: Dict, pool: ThreadPoolExecutor, received: Callable[[int], None], expected: int) -> Iterator[bytes]:
    """The file in order, fetched over several connections, a few parts ahead.

    Parts beyond the ``expected`` bytes are fetched only when they turn out to be needed.
    """
    starts = deque(range(0, file["bytes"], PART))
    waiting: deque = deque()
    try:
        while True:
            while starts and (not waiting or (len(waiting) < CONNECTIONS and starts[0] < expected)):
                start = starts.popleft()
                waiting.append(pool.submit(fetch_part, file["url"], start, min(start + PART, file["bytes"]) - 1))
            if not waiting:
                return
            part = waiting.popleft().result()
            received(len(part))
            yield part
    finally:
        for future in waiting:
            future.cancel()


class _Stream(io.RawIOBase):
    """Reads an iterator of bytes as a file."""

    def __init__(self, parts: Iterator[bytes]):
        self.parts, self.rest = parts, b""

    def readable(self) -> bool:
        return True

    def readinto(self, buffer) -> int:
        if not self.rest:
            self.rest = next(self.parts, b"")
        n = min(len(buffer), len(self.rest))
        buffer[:n], self.rest = self.rest[:n], self.rest[n:]
        return n


def _write_all(files: List[Dict], out, pool, received) -> None:
    for file in files:
        md5 = hashlib.md5()
        for part in _parts(file, pool, received, file["bytes"]):
            md5.update(part)
            out.write(part)  # gzip files can be joined end to end
        if md5.hexdigest() != file["md5"]:
            raise RuntimeError(f"{file['run']} was damaged during the download. Try again.")


def _write_first(files: List[Dict], reads: int, out, pool, received) -> None:
    left = 4 * reads  # lines
    with gzip.GzipFile(fileobj=out, mode="wb", compresslevel=1) as target:
        for file in files:
            parts = _parts(file, pool, received, download_size([file], left // 4))
            try:
                with gzip.GzipFile(fileobj=io.BufferedReader(_Stream(parts), 1 << 20)) as source:
                    for line in itertools.islice(source, left):
                        target.write(line)
                        left -= 1
            except (EOFError, gzip.BadGzipFile) as error:
                raise RuntimeError(f"{file['run']} is not a complete FASTQ file ({error})") from error
            finally:
                parts.close()
            if not left:
                break


def sample_directory(directory: Path, files: List[Dict], reads: Optional[int] = None) -> Path:
    """Where ``download_sample`` puts these files: the same for the same runs and number of reads."""
    runs = hashlib.sha1(" ".join(f["run"] for f in files).encode()).hexdigest()[:8]
    return Path(directory) / f"{files[0]['run']}_{runs}_{reads or 'all'}"


def download_sample(files: List[Dict], sample: str, directory: Path, reads: Optional[int] = None,
                    received: Callable[[int], None] = lambda n: None) -> Path:
    """Runs of one library as one FASTQ file named after the sample.

    Only the first ``reads`` reads are fetched when given. A file that is there
    already is kept, and renamed if the sample has another name now.
    ``received`` is called with the size of every part that arrives.
    """
    folder = sample_directory(directory, files, reads)
    folder.mkdir(parents=True, exist_ok=True)
    path = folder / f"{clean_name(sample)}.fastq.gz"
    there = next(folder.glob("*.fastq.gz"), None)
    if there:
        return there.replace(path)
    handle, temporary = tempfile.mkstemp(dir=folder, suffix=".part")
    try:
        with os.fdopen(handle, "wb") as out, ThreadPoolExecutor(CONNECTIONS) as pool:
            if reads:
                _write_first(files, reads, out, pool, received)
            else:
                _write_all(files, out, pool, received)
        os.chmod(temporary, 0o644)
        os.replace(temporary, path)
    finally:
        Path(temporary).unlink(missing_ok=True)
    return path
