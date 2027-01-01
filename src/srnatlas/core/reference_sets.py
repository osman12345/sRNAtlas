"""Versioned reference sets: one directory per species.

    hairpin.fa      miRBase hairpins, the alignment target for miRNA reads
    mature.fa       miRBase mature miRNAs, which name the reads on the hairpins
    other_rna.fa    rRNA, tRNA, snoRNA ... named ``type|sequence`` (optional)
    pirna.fa        piRNAs, named ``piRNA|sequence`` (optional)
    reference.json  releases, addresses, dates and checksums
    *.ebwt          Bowtie indexes of the alignment targets

The sequences of the supported species come with the package as one reference
release with fixed versions of miRBase, Ensembl, NCBI and GtRNAdb, so everyone gets
the same set. ``reference_release`` makes a new release. Only piRNAs are downloaded.
"""

import fcntl
import gzip
import hashlib
import json
import logging
import re
import tempfile
import time
from contextlib import contextmanager
from datetime import date
from functools import lru_cache
from io import StringIO
from pathlib import Path
from typing import Callable, Dict, Iterable, List, NamedTuple, Optional, Tuple, Union

import requests
import yaml
from Bio import SeqIO

from .alignment import build_bowtie_index, prepare_reference
from .isomirs import OTHER_RNA_SEPARATOR, locate_matures
from .pirnas import FRAGMENT_OVERLAP, PIRNA_LENGTHS

logger = logging.getLogger(__name__)

DATA = Path(__file__).resolve().parent.parent / "data"
MIRBASE = "https://mirbase.org/download"
#: The piRNAs that piRBase gives to RNAcentral. piRBase has many more, most of them seen once.
PIRNA = "https://ftp.ebi.ac.uk/pub/databases/RNAcentral/releases/28.0/sequences/by-database/pirbase.fasta.gz"
PIRNA_SHA256 = "4fb96341633cba242b9d9f1240102205fd3ec410ed5702f5c383d8fc033ef86a"

class ReferenceSet(NamedTuple):
    path: Path
    info: Dict

    @property
    def hairpin(self) -> Path:
        return self.path / "hairpin.fa"

    @property
    def mature(self) -> Path:
        return self.path / "mature.fa"

    @property
    def other(self) -> Optional[Path]:
        other = self.path / "other_rna.fa"
        return other if other.is_file() else None

    @property
    def pirna(self) -> Optional[Path]:
        pirna = self.path / "pirna.fa"
        return pirna if pirna.is_file() else None

    @property
    def label(self) -> str:
        release = self.info.get("release")
        return f"{self.info['name']} ({f'sRNAtlas reference {release}' if release else self.info['mirna_source']})"


def supported_species() -> Dict[str, Dict]:
    """Species that can be built without giving any files, by miRBase code."""
    return yaml.safe_load((DATA / "species.yaml").read_text())


@lru_cache(maxsize=1)
def release() -> Dict:
    """The reference release in the package: name, and counts and sources of every species."""
    return json.loads((DATA / "release.json").read_text())


def _released_other(code: str) -> bytes:
    content = gzip.decompress((DATA / "other_rna" / f"{code}.fa.gz").read_bytes())
    if hashlib.sha256(content).hexdigest() != release()["species"][code]["sha256"]:
        raise ValueError(f"The {code} sequences in sRNAtlas are damaged. Install it again.")
    return content


@contextmanager
def only_one(path: Path):
    """Wait until no other process is in the block with the same ``path``."""
    with open(path, "a") as handle:
        fcntl.flock(handle, fcntl.LOCK_EX)
        yield


def related_matures(code: Optional[str]) -> List[Path]:
    """Mature miRNAs of the other species in the package, which support miRDeep2 with conserved seeds."""
    return [p for p in sorted((DATA / "mirbase").glob("*_mature.fa.gz")) if p.name != f"{code}_mature.fa.gz"]


def load_reference_set(path: Path) -> ReferenceSet:
    path = Path(path)
    try:
        info = json.loads((path / "reference.json").read_text())
    except (OSError, ValueError) as error:
        raise ValueError(f"{path} is not a reference set made by 'srnatlas reference'") from error
    reference = ReferenceSet(path, info)
    if "release" not in info and _from_package(reference):
        # Made before releases had a name. The sequences tell whether it is the same.
        content = reference.other.read_bytes()
        if hashlib.sha256(content).hexdigest() == release()["species"][info["code"]]["sha256"]:
            info["release"] = release()["release"]
    return reference


def list_reference_sets(root: Path) -> List[ReferenceSet]:
    return [load_reference_set(p.parent) for p in sorted(Path(root).glob("*/reference.json"))]


def _from_package(reference: ReferenceSet) -> bool:
    """Whether it is the set of a supported species, without files of the user."""
    info = reference.info
    return bool(info.get("taxid") and reference.other and info["code"] in supported_species()
                and not any(s["name"] == "own other RNA file" for s in info["sources"]))


def outdated(reference: ReferenceSet) -> bool:
    """Whether ``update_reference_set`` would give a better set."""
    return _from_package(reference) and reference.info.get("release") != release()["release"]


def _download(url: str, sha256: Optional[str] = None, attempts: int = 3, **params) -> bytes:
    """A FASTA file, uncompressed. ``sha256`` is the checksum that it must have."""
    for attempt in range(1, attempts + 1):
        # The checksum makes an unencrypted download safe, for a server that refuses HTTPS
        plain = sha256 and attempt == attempts
        try:
            response = requests.get(url.replace("https://", "http://", 1) if plain else url, params=params or None,
                                    timeout=(20, 120))
            response.raise_for_status()
            break
        except (requests.ConnectionError, requests.Timeout, requests.exceptions.ChunkedEncodingError):
            if attempt == attempts:
                raise
            time.sleep(3 * attempt)
    content = response.content
    if content[:2] == b"\x1f\x8b":
        content = gzip.decompress(content)
    if not content.lstrip().startswith(b">"):
        raise ValueError(f"{url} did not return FASTA sequences")
    if sha256 and hashlib.sha256(content).hexdigest() != sha256:
        raise ValueError(f"The file at {url} is not the expected one. Try again later.")
    return content


def _source(name: str, address: str, content: bytes) -> Dict:
    return {
        "name": name, "address": address, "retrieved": date.today().isoformat(),
        "sha256": hashlib.sha256(content).hexdigest(),
    }


def _records(content: bytes) -> Iterable:
    return SeqIO.parse(StringIO(content.decode()), "fasta")


def _mirbase(code: str) -> Tuple[Dict[str, bytes], List[Dict], str]:
    """Hairpin and mature FASTA of a species, from the package or from miRBase."""
    bundled = {t: DATA / "mirbase" / f"{code}_{t}.fa.gz" for t in ("hairpin", "mature")}
    if all(p.is_file() for p in bundled.values()):
        release = json.loads((DATA / "mirbase" / "release.json").read_text())["release"]
        files = {t: gzip.decompress(p.read_bytes()) for t, p in bundled.items()}
        return files, [_source(f"miRBase {release} {t}", "included in srnatlas", c) for t, c in files.items()], release

    readme = requests.get(f"{MIRBASE}/README/", timeout=(20, 60))
    readme.raise_for_status()
    release = readme.text.split("-- Release", 1)[-1].split("(", 1)[0].strip()
    if not release.replace(".", "").isdigit():
        raise ValueError("The current miRBase release could not be read")
    files, sources = {}, []
    for t in ("hairpin", "mature"):
        everything = _download(f"{MIRBASE}/{t}.fa").decode()
        entries = [f">{e}" for e in everything.split(">")[1:] if e.startswith(f"{code}-")]
        if not entries:
            raise ValueError(f"miRBase {release} has no species '{code}'. Use its miRBase code, for example rno for rat.")
        files[t] = "".join(entries).encode()
        sources.append(_source(f"miRBase {release} {t}", f"{MIRBASE}/{t}.fa", files[t]))
    return files, sources, release


def _typed_other(fasta: Path, output: Path) -> None:
    """Copy a user's FASTA, giving names without a type the type 'other'."""
    prepare_reference(fasta, output)
    lines = [
        f">other{OTHER_RNA_SEPARATOR}{line[1:]}" if line.startswith(">") and OTHER_RNA_SEPARATOR not in line else line
        for line in output.read_text().splitlines()
    ]
    output.write_text("\n".join(lines) + "\n")


def _without_fragments(pirnas: Dict[str, str], other_rnas: Iterable[Path], k: int = FRAGMENT_OVERLAP) -> Dict[str, str]:
    """Leave out piRNAs that share ``k`` nt with another RNA.

    The collections contain many fragments of rRNA and tRNA (Tosar et al. 2018,
    doi:10.1038/s42003-017-0001-7).
    """
    parts = {str(r.seq)[i:i + k] for fasta in other_rnas for r in SeqIO.parse(fasta, "fasta")
             for i in range(len(r.seq) - k + 1)}
    return {name: seq for name, seq in pirnas.items()
            if not any(seq[i:i + k] in parts for i in range(len(seq) - k + 1))}


def add_pirnas(path: Path, fasta: Optional[Path] = None, threads: int = 4,
               progress: Callable[[str], None] = logger.info) -> ReferenceSet:
    """Add piRNAs to a reference set: those of its species in piRBase, or your own ``fasta``."""
    reference = load_reference_set(path)
    if reference.pirna:
        raise ValueError(f"{reference.path} already has piRNAs")
    if fasta:
        content = Path(fasta).read_bytes()
        source = _source("own piRNA file", Path(fasta).name, content)
    elif supported_species().get(reference.info["code"], {}).get("pirna"):
        progress("Downloading piRNAs")
        content = _download(PIRNA, PIRNA_SHA256)
        source = _source("RNAcentral 28 piRBase piRNA", PIRNA, content)
    else:
        raise ValueError(f"There is no piRNA collection for '{reference.info['code']}'. Give your own piRNA FASTA file.")

    with tempfile.TemporaryDirectory(dir=reference.path, prefix=".pirna-") as temporary:
        work = Path(temporary)
        pirnas = work / "pirna.fa"
        if fasta:
            prepare_reference(fasta, pirnas)
            sequences = {r.id.replace(OTHER_RNA_SEPARATOR, "_"): str(r.seq) for r in SeqIO.parse(pirnas, "fasta")}
        else:
            sequences = {}
            for r in _records(content):
                if r.id.endswith(f"_{reference.info['taxid']}"):
                    name = re.search(r"piR-\S+$", r.description)
                    sequences[f"{name[0]}_{r.id}" if name else r.id] = str(r.seq).upper().replace("U", "T")
        sequences = {name: seq for name, seq in sequences.items() if len(seq) >= PIRNA_LENGTHS[0]}
        found = len(sequences)
        sequences = _without_fragments(sequences, [f for f in (reference.hairpin, reference.other) if f])
        if not sequences:
            raise ValueError(f"No piRNA of at least {PIRNA_LENGTHS[0]} nt was found")
        pirnas.write_text("".join(f">piRNA{OTHER_RNA_SEPARATOR}{name}\n{seq}\n" for name, seq in sequences.items()))
        progress("Building the piRNA index")
        result = build_bowtie_index(pirnas, pirnas.with_suffix(""), threads)
        if result["status"] != "success":
            raise RuntimeError(f"Index failed: {result['error']}")
        info = {**reference.info, "sequences": {**reference.info["sequences"], "piRNA": len(sequences)},
                "pirnas_left_out": found - len(sequences), "sources": [*reference.info["sources"], source]}
        (work / "reference.json").write_text(json.dumps(info, indent=2) + "\n")
        # The FASTA file marks the piRNAs as complete, so it comes after the index
        for file in sorted(work.iterdir(), key=lambda f: (f.suffix == ".json", f.suffix == ".fa")):
            file.replace(reference.path / file.name)
    return load_reference_set(path)


def build_reference_set(
    code: str,
    root: Path,
    hairpin: Optional[Path] = None,
    mature: Optional[Path] = None,
    other: Optional[Path] = None,
    threads: int = 4,
    progress: Callable[[str], None] = logger.info,
    pirna: Union[bool, Path] = False,
) -> ReferenceSet:
    """
    Make ``root/code``.

    ``code`` alone is enough for the supported species. Any other miRBase species
    code gives a set with miRNAs only. With ``hairpin`` and ``mature`` the set is
    made from your own files and ``code`` is just its name. ``other`` replaces the
    other RNAs; name its sequences ``type|name`` to have them reported by type.
    ``pirna`` adds piRNAs, from piRBase or from your own file.
    """
    if not code or not all(c.isalnum() or c in "_-" for c in code):
        raise ValueError("Use only letters, digits, '_' and '-' in the name of a reference set")
    if bool(hairpin) != bool(mature):
        raise ValueError("Give both a hairpin and a mature file, or neither")
    root = Path(root)
    target = root / code
    if target.exists():
        raise ValueError(f"{target} already exists. Remove it first, or choose another directory.")
    species = {} if hairpin else supported_species().get(code, {})
    root.mkdir(parents=True, exist_ok=True)

    # Built aside and moved at the end, so an interrupted download leaves nothing behind.
    with tempfile.TemporaryDirectory(dir=root, prefix=".building-") as temporary:
        work = Path(temporary) / code
        work.mkdir()
        if hairpin:
            sources = []
            for kind, path in (("hairpin", hairpin), ("mature", mature)):
                sources.append(_source(f"own {kind} file", Path(path).name, Path(path).read_bytes()))
                prepare_reference(path, work / f"{kind}.fa")
            mirna_source = "own files"
        else:
            progress("Reading miRNA sequences")
            files, sources, mirbase_release = _mirbase(code)
            for kind, content in files.items():
                raw = Path(temporary) / f"{kind}.raw"
                raw.write_bytes(content)
                prepare_reference(raw, work / f"{kind}.fa")
            mirna_source = f"miRBase {mirbase_release}"
        locate_matures(work / "hairpin.fa", work / "mature.fa")  # fails if the files do not match

        other_fasta = work / "other_rna.fa"
        if other:
            sources.append(_source("own other RNA file", Path(other).name, Path(other).read_bytes()))
            _typed_other(Path(other), other_fasta)
        elif species:
            other_fasta.write_bytes(_released_other(code))
            sources += release()["species"][code]["sources"]

        counts: Dict[str, int] = {}
        for fasta in sorted(work.glob("*.fa")):
            names = [line[1:].strip() for line in fasta.read_text().splitlines() if line.startswith(">")]
            for name in names:
                kind = name.split(OTHER_RNA_SEPARATOR, 1)[0] if fasta == other_fasta else fasta.stem
                counts[kind] = counts.get(kind, 0) + 1
            if fasta.stem != "mature":
                progress(f"Building the {fasta.stem} index")
                result = build_bowtie_index(fasta, fasta.with_suffix(""), threads)
                if result["status"] != "success":
                    raise RuntimeError(f"Index failed: {result['error']}")

        (work / "reference.json").write_text(json.dumps({
            "code": code,
            "release": release()["release"] if species and not other else None,
            "name": species.get("name", code),
            "taxid": species.get("taxid"),
            "mirna_source": mirna_source,
            "created": date.today().isoformat(),
            "sequences": counts,
            "sources": sources,
        }, indent=2) + "\n")
        if pirna:
            add_pirnas(work, None if pirna is True else pirna, threads, progress)
        work.rename(target)
    return load_reference_set(target)


def ensure_reference_set(code: str, root: Path, threads: int = 4,
                         progress: Callable[[str], None] = logger.info) -> ReferenceSet:
    """The set of a supported species. It is made when it is not there."""
    Path(root).mkdir(parents=True, exist_ok=True)
    with only_one(Path(root) / f".{code}.lock"):
        if (Path(root) / code / "reference.json").is_file():
            return load_reference_set(Path(root) / code)
        return build_reference_set(code, root, threads=threads, progress=progress)


def update_reference_set(path: Path, threads: int = 4, progress: Callable[[str], None] = logger.info) -> ReferenceSet:
    """Make the set of a supported species again. The old one stays until the new one is complete."""
    old = load_reference_set(path)
    if old.info["code"] not in supported_species() or not old.info.get("taxid"):
        raise ValueError(f"{old.path} was made from your own files. Make a new set instead.")
    with tempfile.TemporaryDirectory(dir=old.path.parent, prefix=".updating-") as temporary:
        new = build_reference_set(old.info["code"], Path(temporary), threads=threads, progress=progress,
                                  pirna=old.pirna is not None)
        old.path.rename(Path(temporary) / "old")
        new.path.rename(old.path)
    return load_reference_set(path)
