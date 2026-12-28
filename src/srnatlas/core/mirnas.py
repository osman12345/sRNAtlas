"""What is known about miRNAs by name: sequence, seed and hairpins."""

import gzip
from collections import Counter, defaultdict
from functools import lru_cache
from pathlib import Path
from typing import Dict, Iterable, Optional

import pandas as pd

from .isomirs import NAME_SEPARATOR
from .reference_sets import DATA, supported_species
from .targets import read_fasta_text, seed_of


@lru_cache(maxsize=16)
def _read(path: Path) -> Dict[str, str]:
    opened = gzip.open(path, "rt") if path.suffix == ".gz" else open(path)
    with opened as handle:
        return {n: s.upper().replace("U", "T") for n, s in read_fasta_text(handle.read()).items()}


def species_code(names: Iterable[str]) -> Optional[str]:
    """miRBase code of a supported species, when most names start with it"""
    names = [str(n) for n in names]
    codes = Counter(n.split("-", 1)[0] for n in names if "-" in n)
    if not codes:
        return None
    code, number = codes.most_common(1)[0]
    return code if code in supported_species() and 2 * number > len(names) else None


def _fasta(kind: str, names: Iterable[str], reference: Optional[Path]) -> Dict[str, str]:
    """Sequences of a reference set directory, or else of the miRBase files in the package"""
    if reference is not None and (Path(reference) / f"{kind}.fa").is_file():
        return _read(Path(reference) / f"{kind}.fa")
    code = species_code(names)
    return _read(DATA / "mirbase" / f"{code}_{kind}.fa.gz") if code else {}


def mature_sequences(names: Iterable[str], reference: Optional[Path] = None) -> Dict[str, str]:
    """Sequences of the miRNAs that are known. ``a/b`` stands for identical miRNAs."""
    names = [str(n) for n in names]
    known = _fasta("mature", names, reference)
    found = {}
    for name in names:
        sequence = next((known[n] for n in name.split(NAME_SEPARATOR) if n in known), None)
        if sequence:
            found[name] = sequence
    return found


def annotate_mirnas(names: Iterable[str], reference: Optional[Path] = None) -> pd.DataFrame:
    """One row per known miRNA: sequence, length, seed and the hairpins it comes from"""
    names = [str(n) for n in names]
    sequences = mature_sequences(names, reference)
    wanted, hairpins = set(sequences.values()), defaultdict(list)
    lengths = {len(s) for s in wanted}
    for hairpin, whole in _fasta("hairpin", names, reference).items():
        inside = {whole[i:i + n] for n in lengths for i in range(len(whole) - n + 1)}
        for sequence in inside & wanted:
            hairpins[sequence].append(hairpin)
    return pd.DataFrame([
        {"full_id": name, "RNA_category": "miRNA", "sequence": s, "length": len(s),
         "seed": seed_of(s), "hairpins": ", ".join(hairpins[s])}
        for name, s in sequences.items()
    ], columns=["full_id", "RNA_category", "sequence", "length", "seed", "hairpins"])
