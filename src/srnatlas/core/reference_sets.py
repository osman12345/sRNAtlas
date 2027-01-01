"""Versioned reference sets: one directory per species.

    hairpin.fa      miRBase hairpins, the alignment target for miRNA reads
    mature.fa       miRBase mature miRNAs, which name the reads on the hairpins
    other_rna.fa    rRNA, tRNA, snoRNA ... named ``type|sequence`` (optional)
    pirna.fa        piRNAs, named ``piRNA|sequence`` (optional)
    reference.json  releases, addresses, dates and checksums
    *.ebwt          Bowtie indexes of the alignment targets

miRNA sequences of the supported species come with the package, so a set always
means the same miRBase release. The other RNAs are downloaded from fixed
Ensembl, NCBI and RNAcentral versions.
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
from io import StringIO
from pathlib import Path
from typing import Callable, Dict, Iterable, List, NamedTuple, Optional, Tuple, Union

import requests
import yaml
from Bio import SeqIO

from .alignment import build_bowtie_index, prepare_reference
from .isomirs import OTHER_RNA_SEPARATOR, locate_matures
from .pirnas import FRAGMENT_OVERLAP, PIRNA_LENGTHS
from .trna_fragments import EXTRA_G, parse_trna

logger = logging.getLogger(__name__)

DATA = Path(__file__).resolve().parent.parent / "data"
MIRBASE = "https://mirbase.org/download"
#: GtRNAdb does not allow automated downloads; RNAcentral distributes its tRNAs under CC0.
TRNA = "https://ftp.ebi.ac.uk/pub/databases/RNAcentral/releases/28.0/sequences/by-database/gtrnadb.fasta.gz"
#: The piRNAs that piRBase gives to RNAcentral. piRBase has many more, most of them seen once.
PIRNA = "https://ftp.ebi.ac.uk/pub/databases/RNAcentral/releases/28.0/sequences/by-database/pirbase.fasta.gz"
EFETCH = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi"

#: Ensembl gene biotype -> RNA type. lncRNA and miRNA are left out on purpose.
ENSEMBL_TYPES = {
    "rRNA": "rRNA", "Mt_rRNA": "Mt_rRNA", "Mt_tRNA": "Mt_tRNA", "snRNA": "snRNA",
    "snoRNA": "snoRNA", "scaRNA": "snoRNA", "vault_RNA": "vault_RNA",
    "misc_RNA": "misc_RNA", "scRNA": "misc_RNA", "ribozyme": "misc_RNA", "sRNA": "misc_RNA",
}

#: Mitochondrial tRNAs in the order of their genes, which is the same in human, mouse and zebrafish.
#: Ensembl does not name them in every species.
MT_TRNAS = ("Phe-GAA", "Val-TAC", "Leu-TAA", "Ile-GAT", "Gln-TTG", "Met-CAT", "Trp-TCA", "Ala-TGC", "Asn-GTT",
            "Cys-GCA", "Tyr-GTA", "Ser-TGA", "Asp-GTC", "Lys-TTT", "Gly-TCC", "Arg-TCG", "His-GTG", "Ser-GCT",
            "Leu-TAG", "Glu-TTC", "Thr-TGT", "Pro-TGG")

#: 2: mitochondrial tRNAs are named and end in CCA, and tRNA-His starts with its extra G
FORMAT = 2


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
        return f"{self.info['name']} ({self.info['mirna_source']})"


def supported_species() -> Dict[str, Dict]:
    """Species that can be built without giving any files, by miRBase code."""
    return yaml.safe_load((DATA / "species.yaml").read_text())


def related_matures(code: Optional[str]) -> List[Path]:
    """Mature miRNAs of the other species in the package, which support miRDeep2 with conserved seeds."""
    return [p for p in sorted((DATA / "mirbase").glob("*_mature.fa.gz")) if p.name != f"{code}_mature.fa.gz"]


def load_reference_set(path: Path) -> ReferenceSet:
    path = Path(path)
    try:
        info = json.loads((path / "reference.json").read_text())
    except (OSError, ValueError) as error:
        raise ValueError(f"{path} is not a reference set made by 'srnatlas reference'") from error
    return ReferenceSet(path, info)


def list_reference_sets(root: Path) -> List[ReferenceSet]:
    return [load_reference_set(p.parent) for p in sorted(Path(root).glob("*/reference.json"))]


def outdated(reference: ReferenceSet) -> bool:
    """Whether ``update_reference_set`` would give a better set."""
    return bool(reference.info.get("taxid") and reference.other and reference.info.get("format", 1) < FORMAT
                and reference.info["code"] in supported_species())


def _download(url: str, attempts: int = 3, **params) -> bytes:
    for attempt in range(1, attempts + 1):
        try:
            response = requests.get(url, params=params or None, timeout=(20, 120))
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


def _ensembl_type(description: str) -> Optional[str]:
    biotype = description.split("gene_biotype:", 1)[-1].split(None, 1)[0]
    kind = ENSEMBL_TYPES.get(biotype)
    if kind == "misc_RNA":
        symbol = description.split("gene_symbol:", 1)[-1].split(None, 1)[0].upper()
        if "Y RNA" in description or symbol.startswith(("RNY", "Y_RNA")):
            return "Y_RNA"
        if "signal recognition" in description or symbol.startswith(("RN7SL", "RN7S1", "RN7S2")):
            return "7SL_RNA"
        if "7SK" in description or symbol.startswith("RN7SK"):
            return "7SK_RNA"
    return kind


def _type_unnamed_copies(sequences: Dict[str, str], k: int = 25) -> Dict[str, str]:
    """Give misc_RNA entries the type of a named Y, 7SL or 7SK RNA they share ``k`` nt with.

    Many copies of these genes, above all in mouse, carry no recognisable name.
    """
    kinds: Dict[str, str] = {}
    unnamed = {}
    for name, seq in sequences.items():
        kind = name.split(OTHER_RNA_SEPARATOR, 1)[0]
        if kind == "misc_RNA":
            unnamed[name] = seq
        elif kind in ("Y_RNA", "7SL_RNA", "7SK_RNA"):
            kinds.update((seq[i:i + k], kind) for i in range(len(seq) - k + 1))
    renamed = {}
    for name, seq in unnamed.items():
        found = [kinds[seq[i:i + k]] for i in range(len(seq) - k + 1) if seq[i:i + k] in kinds]
        if found:
            kind = max(sorted(set(found)), key=found.count)
            renamed[name] = kind + name[len("misc_RNA"):]
    return {renamed.get(name, name): seq for name, seq in sequences.items()}


def _mt_trna_names(records: Iterable) -> Dict[str, str]:
    """Ensembl name -> ``mt-Phe-GAA``, or nothing if these are not the 22 usual genes."""
    def start(record) -> int:
        found = re.search(r":MT:(\d+):", record.description)
        return int(found[1]) if found else 0

    records = sorted(records, key=start)
    if len(records) != len(MT_TRNAS) or any(n[-3:] not in r.seq for n, r in zip(MT_TRNAS, records)):
        return {}
    return {r.id: f"mt-{name}" for name, r in zip(MT_TRNAS, records)}


def _other_rna(species: Dict) -> Tuple[Dict[str, str], List[Dict]]:
    """``{type|name: sequence}``, each sequence once."""
    sequences: Dict[str, str] = {}

    def add(kind: str, name: str, seq: str) -> None:
        sequences.setdefault(seq.upper().replace("U", "T"), f"{kind}{OTHER_RNA_SEPARATOR}{name}")

    sources = []
    accessions = ",".join(species["rrna"])
    content = _download(EFETCH, db="nuccore", rettype="fasta", retmode="text", id=accessions)
    found = [r.id for r in _records(content)]
    if sorted(found) != sorted(species["rrna"]):
        raise ValueError(f"NCBI returned {found} instead of {species['rrna']}")
    sources.append(_source("NCBI rRNA", accessions, content))
    for record in _records(content):
        add("rRNA", record.id, str(record.seq))

    content = _download(TRNA)
    sources.append(_source("RNAcentral 28 GtRNAdb tRNA", TRNA, content))
    trnas = [r for r in _records(content) if r.id.endswith(f"_{species['taxid']}")]
    if not trnas:
        raise ValueError(f"No tRNA found for taxid {species['taxid']}")
    for record in trnas:
        # The CCA tail is added after transcription; 3' tRNA fragments carry it. So is a G before tRNA-His.
        name = f"{record.description.rsplit('(', 1)[-1].rstrip(')').replace(' ', '_')}_{record.id}"
        seq = str(record.seq) + ("" if record.seq.endswith("CCA") else "CCA")
        if parse_trna(name).startswith("His"):
            name, seq = name + EXTRA_G, "G" + seq
        add("tRNA", name, seq)

    content = _download(species["ensembl_ncrna"])
    sources.append(_source("Ensembl ncRNA", species["ensembl_ncrna"], content))
    typed = [(_ensembl_type(r.description), r) for r in _records(content)]
    mt_trnas = _mt_trna_names(r for kind, r in typed if kind == "Mt_tRNA")
    for kind, record in typed:
        if record.id in mt_trnas:
            add(kind, f"{mt_trnas[record.id]}_{record.id}", f"{record.seq}CCA")
        elif kind:
            add(kind, record.id, str(record.seq))
    return _type_unnamed_copies({name: seq for seq, name in sequences.items()}), sources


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
        content = _download(PIRNA)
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
            files, sources, release = _mirbase(code)
            for kind, content in files.items():
                raw = Path(temporary) / f"{kind}.raw"
                raw.write_bytes(content)
                prepare_reference(raw, work / f"{kind}.fa")
            mirna_source = f"miRBase {release}"
        locate_matures(work / "hairpin.fa", work / "mature.fa")  # fails if the files do not match

        other_fasta = work / "other_rna.fa"
        if other:
            sources.append(_source("own other RNA file", Path(other).name, Path(other).read_bytes()))
            _typed_other(Path(other), other_fasta)
        elif species:
            progress("Downloading rRNA, tRNA and other small RNAs")
            sequences, downloaded = _other_rna(species)
            sources += downloaded
            other_fasta.write_text("".join(f">{name}\n{seq}\n" for name, seq in sequences.items()))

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
            "format": FORMAT,
            "name": species.get("name", code),
            "taxid": species.get("taxid"),
            "mirna_source": mirna_source,
            "created": date.today().isoformat(),
            "sequences": counts,
            "sources": sources,
        }, indent=2) + "\n")
        if pirna:
            add_pirnas(work, None if pirna is True else pirna, threads, progress)
        shutil.move(str(work), str(target))
    return load_reference_set(target)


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
