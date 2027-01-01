"""Makes the reference release that comes with sRNAtlas. Only needed for a new release:

    python -m srnatlas.core.reference_release 2027.1

It downloads the RNAs other than miRNAs of the supported species from the addresses
in data/species.yaml and here, and writes data/other_rna/ and data/release.json.
Commit these files. Users get them with sRNAtlas and need no download.

miRNAs are in data/mirbase/.
"""

import argparse
import gzip
import hashlib
import json
import re
from datetime import date
from pathlib import Path
from typing import Dict, Iterable, List, Optional, Tuple

from .isomirs import OTHER_RNA_SEPARATOR
from .reference_sets import DATA, _download, _mirbase, _records, _source, supported_species
from .trna_fragments import EXTRA_G, parse_trna

#: GtRNAdb does not allow automated downloads; RNAcentral distributes its tRNAs under CC0.
TRNA = "https://ftp.ebi.ac.uk/pub/databases/RNAcentral/releases/28.0/sequences/by-database/gtrnadb.fasta.gz"
TRNA_SHA256 = "5b40b56bb5dd27c4930c4b1424bd1277a0083c53751c37faffb7048f3fc14096"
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

    content = _download(TRNA, TRNA_SHA256)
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


def make_release(name: str, data: Path = DATA) -> Dict:
    """Download all sources and write the release into ``data``."""
    folder = Path(data) / "other_rna"
    folder.mkdir(parents=True, exist_ok=True)
    release: Dict = {"release": name, "created": date.today().isoformat(), "versions": versions(), "species": {}}
    for code, species in supported_species().items():
        sequences, sources = _other_rna(species)
        write_species(release, code, "".join(f">{n}\n{s}\n" for n, s in sequences.items()).encode(), sources, folder)
    (Path(data) / "release.json").write_text(json.dumps(release, indent=2) + "\n")
    return release


def versions() -> Dict[str, str]:
    """Release of each database"""
    ensembl = {re.search(r"/release-(\d+)/", s["ensembl_ncrna"])[1] for s in supported_species().values()}
    if len(ensembl) > 1:
        raise ValueError(f"The species have different Ensembl releases: {ensembl}")
    return {"miRBase": _mirbase(next(iter(supported_species())))[2], "Ensembl": ensembl.pop(),
            "RNAcentral": re.search(r"/releases/(\d+)", TRNA)[1]}


def write_species(release: Dict, code: str, content: bytes, sources: List[Dict], folder: Path) -> None:
    # Without a time in the file, the same sequences give the same file
    (folder / f"{code}.fa.gz").write_bytes(gzip.compress(content, 9, mtime=0))
    counts = {kind: fasta.count(b">") for kind, fasta in _mirbase(code)[0].items()}
    for line in content.decode().splitlines():
        if line.startswith(">"):
            kind = line[1:].split(OTHER_RNA_SEPARATOR, 1)[0]
            counts[kind] = counts.get(kind, 0) + 1
    release["species"][code] = {
        "sequences": counts, "sha256": hashlib.sha256(content).hexdigest(), "sources": sources}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description="Make the reference release that comes with sRNAtlas")
    parser.add_argument("name", help="year and number, for example 2027.1")
    made = make_release(parser.parse_args().name)
    print(json.dumps({code: s["sequences"] for code, s in made["species"].items()}, indent=2))
