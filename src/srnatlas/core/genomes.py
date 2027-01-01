"""Genomes, which are only needed to look for new miRNAs.

One directory per genome:

    genome.fa       sequences in capitals, every other letter than ACGT as N
    genome.*.ebwt   Bowtie index
    genome.json     assembly, address, date and checksum

A genome takes several GB and is shared by all analyses, so it is made once. A
download that was cut off goes on where it stopped.
"""

import gzip
import hashlib
import json
import logging
import re
import shutil
import tempfile
import time
from datetime import date
from pathlib import Path
from typing import Callable, Dict, List, NamedTuple, Optional

import requests

from .alignment import build_bowtie_index
from .reference_sets import only_one, supported_species

logger = logging.getLogger(__name__)

CHUNK = 1 << 20
#: Space for the sequence, its index and the files in between, per byte of the compressed download
SPACE = 12
INDEX_TIMEOUT = 12 * 3600
LETTERS = bytes.maketrans(bytes(range(256)), bytes(
    b"ACGTT"["ACGTU".index(chr(i).upper())] if chr(i).upper() in "ACGTU" else ord("N") for i in range(256)))


class Genome(NamedTuple):
    path: Path
    info: Dict

    @property
    def fasta(self) -> Path:
        return self.path / "genome.fa"

    @property
    def index(self) -> Path:
        return self.path / "genome"

    @property
    def label(self) -> str:
        return f"{self.info['name']} ({self.info['assembly']})"


def load_genome(path: Path) -> Genome:
    path = Path(path)
    try:
        return Genome(path, json.loads((path / "genome.json").read_text()))
    except (OSError, ValueError) as error:
        raise ValueError(f"{path} is not a genome made by 'srnatlas genome'") from error


def list_genomes(root: Path) -> List[Genome]:
    return [load_genome(p.parent) for p in sorted(Path(root).glob("*/genome.json"))]


def can_be_downloaded(code: str) -> bool:
    return bool(supported_species().get(code, {}).get("genome"))


def _fetch(url: str, target: Path, progress: Callable[[str], None], attempts: int = 10) -> None:
    """Download to ``target``, and go on from its end when the connection breaks."""
    reported = -1
    failures = 0
    while True:
        have = target.stat().st_size if target.exists() else 0
        try:
            with requests.get(url, headers={"Range": f"bytes={have}-"} if have else {}, stream=True,
                              timeout=(20, 120)) as response:
                if have and response.status_code == 416:  # nothing is left
                    return
                response.raise_for_status()
                if have and response.status_code != 206:  # the server starts again
                    have = 0
                total = have + int(response.headers.get("Content-Length", 0))
                free = shutil.disk_usage(target.parent).free
                if total * SPACE - have > free:
                    raise ValueError(f"The genome needs about {total * SPACE / 1e9:.0f} GB of free disk space while it is "
                                     f"prepared. {target.parent} has {free / 1e9:.0f} GB")
                with open(target, "ab" if have else "wb") as out:
                    for chunk in response.iter_content(CHUNK):
                        out.write(chunk)
                        have += len(chunk)
                        percent = 5 * (20 * have // total) if total else 0
                        if percent != reported:
                            progress(f"Downloaded {percent}% of {total / 1e6:.0f} MB")
                            reported = percent
                            failures = 0
            if have >= total:
                return
        except (requests.ConnectionError, requests.Timeout, requests.exceptions.ChunkedEncodingError):
            pass
        failures += 1
        if failures == attempts:
            raise RuntimeError(f"The download of {url} stopped several times. Start again to go on from here.")
        time.sleep(min(60, 3 * failures))


def _normalise(source: Path, target: Path) -> Dict[str, int]:
    """Short names, capitals and only ACGTN, which miRDeep2 needs."""
    with open(source, "rb") as handle:
        compressed = handle.read(2) == b"\x1f\x8b"
    names = set()
    bases = 0
    with (gzip.open if compressed else open)(source, "rb") as handle, open(target, "wb") as out:
        for line in handle:
            if line.startswith(b">"):
                name = re.sub(rb"[^A-Za-z0-9._-]", b"_", (line[1:].split() or [b""])[0])
                if not name or name in names:
                    raise ValueError(f"The genome has a sequence without a name of its own: '{name.decode()}'")
                names.add(name)
                out.write(b">" + name + b"\n")
            elif names:
                sequence = line.strip()
                bases += len(sequence)
                out.write(sequence.translate(LETTERS) + b"\n")
            elif line.strip():
                raise ValueError("The genome is not a FASTA file")
    if not bases:
        raise ValueError("The genome has no sequences")
    return {"sequences": len(names), "bases": bases}


def _sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with open(path, "rb") as handle:
        while chunk := handle.read(CHUNK):
            digest.update(chunk)
    return digest.hexdigest()


def remove_unfinished(code: str, root: Path) -> None:
    """Delete what a program that was killed left behind, which can be many GB. Only for who has the lock.

    A download that was cut off is kept.
    """
    for folder in Path(root).iterdir():
        if re.fullmatch(rf"\.new-{re.escape(code)}-[a-z0-9_]{{8}}", folder.name):
            shutil.rmtree(folder, ignore_errors=True)


def prepare_genome(code: str, root: Path, fasta: Optional[Path] = None, threads: int = 4,
                   progress: Callable[[str], None] = logger.info) -> Genome:
    """The genome ``code`` in ``root``. It is made when it is not there.

    fasta: your own genome. Without it, the Ensembl genome of a supported species.
    """
    if not re.fullmatch(r"[A-Za-z0-9_-]+", code):
        raise ValueError("Use only letters, digits, '_' and '-' in the name of a genome")
    final = Path(root) / code
    species = supported_species().get(code, {})
    if fasta is None and not (final / "genome.json").is_file() and not species.get("genome"):
        raise ValueError(f"There is no genome to download for '{code}'. Give your own with --fasta")
    Path(root).mkdir(parents=True, exist_ok=True)
    with only_one(Path(root) / f".{code}.lock"):
        if (final / "genome.json").is_file():
            if fasta is not None:
                raise ValueError(f"{final} exists. Use another name, or delete it first")
            return load_genome(final)
        if final.exists():
            raise ValueError(f"{final} exists, but is not a genome made by sRNAtlas")
        remove_unfinished(code, root)
        download = None
        if fasta is None:
            source = address = species["genome"]
            download = Path(root) / f".{code}-download"
            progress(f"Downloading the {species['common_name']} genome")
            _fetch(address, download, progress)
            if _sha256(download) != species["genome_sha256"]:
                download.unlink()
                raise ValueError(f"The genome from {address} is damaged. Start again")
            fasta = download
        else:
            source, address = str(fasta), Path(fasta).name
        with tempfile.TemporaryDirectory(dir=root, prefix=f".new-{code}-") as temporary:
            folder = Path(temporary) / "genome"
            folder.mkdir()
            progress("Preparing the sequences")
            try:
                size = _normalise(Path(fasta), folder / "genome.fa")
            except (EOFError, gzip.BadGzipFile) as error:
                if download:
                    download.unlink()
                raise ValueError(f"{source} is damaged. Start again") from error
            progress("Building the index. This can take an hour")
            result = build_bowtie_index(folder / "genome.fa", folder / "genome", threads, timeout=INDEX_TIMEOUT)
            if result["status"] != "success":
                raise RuntimeError(f"The index could not be built: {result['error'][-500:]}")
            (folder / "genome.json").write_text(json.dumps({
                "code": code, "name": species.get("name", code) if download else code,
                "assembly": species["assembly"] if download else address, "address": address,
                "retrieved": date.today().isoformat(), "sha256": _sha256(Path(fasta)), **size}, indent=2) + "\n")
            folder.rename(final)
        if download:
            download.unlink()
    progress("The genome is ready")
    return load_genome(final)
