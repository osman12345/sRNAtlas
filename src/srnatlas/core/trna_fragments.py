"""Counts of tRNA fragments.

Follows MINTmap (Loher et al. 2017, doi:10.1038/srep41184): only reads of at least
16 nt that match a mature tRNA without mismatches are counted, every sequence is a
fragment of its own, and fragments that also occur in other RNAs are marked. Unlike
MINTmap, these other RNAs are those of the reference set, not the whole genome.

Types, with the anticodon at positions 34-36
    ``5'-half``  starts at the 5' end and ends at positions 32-35
    ``5'-tRF``   starts at the 5' end and ends elsewhere
    ``3'-half``  starts at positions 33-36 and ends in the CCA tail
    ``3'-tRF``   starts elsewhere and ends in the CCA tail
    ``i-tRF``    touches neither end
"""

import re
from collections import Counter, defaultdict
from pathlib import Path
from typing import Dict, Iterator, List, NamedTuple, Optional, Tuple

import pandas as pd

from .alignments import iter_alignments
from .isomirs import NAME_SEPARATOR, OTHER_RNA_SEPARATOR, _read_fasta

MIN_LENGTH = 16
TYPES = ("5'-half", "5'-tRF", "i-tRF", "3'-tRF", "3'-half")
KINDS = ("tRNA", "Mt_tRNA")
FRAGMENT_KEYS = ["trna", "type", "sequence", "start", "end", "also_in"]
#: End of the name of a tRNA-His whose sequence starts with the G that is added after transcription
EXTRA_G = "_G-1"

_AMINO_ACIDS = dict(zip("ARNDCEQGHILKMFPUSTWYVX", (
    "Ala Arg Asn Asp Cys Glu Gln Gly His Ile Leu Lys Met Phe Pro SeC Ser Thr Trp Tyr Val iMet").split()))


class TRNA(NamedTuple):
    label: str      # Gly-GCC
    sequence: str
    first: int      # index of position 1
    anticodon: int  # index of its first base


def parse_trna(name: str) -> str:
    """``Gly-GCC`` from a GtRNAdb or HGNC name. Empty when the anticodon is not known."""
    found = re.match(r"(mt-)?(?:tRNA-)?([A-Z][a-z]{2}|iMet|SeC)-([ACGT]{3})(?![A-Za-z])", name)
    if found:
        return f"{found[1] or ''}{found[2]}-{found[3]}"
    found = re.match(r"TR([A-Z])-([ACGT]{3})\d", name)
    return f"{_AMINO_ACIDS[found[1]]}-{found[2]}" if found and found[1] in _AMINO_ACIDS else ""


def _anticodon(sequence: str, triplet: str, first: int, mitochondrial: bool) -> Optional[int]:
    """Index of the anticodon: near position 34 and, in nearly all tRNAs, between T and A or G."""
    # One mitochondrial tRNA-Ser lacks the D arm: its anticodon is at position 20
    nearest, furthest = (18, 42) if mitochondrial else (30, 41)
    places = [i for i in range(first + nearest, first + furthest) if sequence[i:i + 3] == triplet]
    return min(places, key=lambda i: (sequence[i - 1] != "T", sequence[i + 3] not in "AG", abs(i - first - 33)), default=None)


class TRNASpace:
    """All tRNAs of a reference, and where a sequence occurs in them."""

    def __init__(self, other_fasta: Path):
        self.trnas: List[TRNA] = []
        self._places: Dict[str, List[Tuple[int, int]]] = defaultdict(list)
        rest = {}
        for name, sequence in _read_fasta(Path(other_fasta)).items():
            kind, _, name = name.partition(OTHER_RNA_SEPARATOR)
            if kind not in KINDS:
                rest[f"{kind}{OTHER_RNA_SEPARATOR}{name}"] = sequence
                continue
            label = parse_trna(name)
            first = int(name.endswith(EXTRA_G))
            anticodon = _anticodon(sequence, label[-3:], first, kind == "Mt_tRNA") if label else None
            if anticodon is None:
                continue
            for i in range(len(sequence) - MIN_LENGTH + 1):
                self._places[sequence[i:i + MIN_LENGTH]].append((len(self.trnas), i))
            self.trnas.append(TRNA(label, sequence, first, anticodon))
        # Only the parts that other RNAs share with a tRNA
        self._elsewhere: Dict[str, List[Tuple[str, str, int]]] = defaultdict(list)
        for name, sequence in rest.items():
            for i in range(len(sequence) - MIN_LENGTH + 1):
                if sequence[i:i + MIN_LENGTH] in self._places:
                    self._elsewhere[sequence[i:i + MIN_LENGTH]].append(
                        (name.partition(OTHER_RNA_SEPARATOR)[0], sequence, i))

    def find(self, sequence: str) -> Iterator[Tuple[TRNA, int]]:
        for number, i in self._places.get(sequence[:MIN_LENGTH], ()):
            if self.trnas[number].sequence.startswith(sequence, i):
                yield self.trnas[number], i

    def describe(self, sequence: str) -> Optional[Tuple]:
        """Values of ``FRAGMENT_KEYS``, or None when this is no tRNA fragment.

        A sequence can lie at different places of different tRNAs. Then the most
        common type and place are given, and the names of all tRNAs.
        """
        if len(sequence) < MIN_LENGTH:
            return None
        labels, places = set(), Counter()
        for trna, start in self.find(sequence):
            end = start + len(sequence)
            labels.add(trna.label)
            position = start - trna.first + 1
            places[(_type(trna, start, end), position if position > 0 else position - 1, end - trna.first)] += 1
        if not labels:
            return None
        kind, start, end = min(places, key=lambda p: (-places[p], TYPES.index(p[0]), p[1]))
        also = {k for k, seq, i in self._elsewhere.get(sequence[:MIN_LENGTH], ()) if seq.startswith(sequence, i)}
        return NAME_SEPARATOR.join(sorted(labels)), kind, sequence, start, end, NAME_SEPARATOR.join(sorted(also))


def _type(trna: TRNA, start: int, end: int) -> str:
    """Type of the fragment ``trna.sequence[start:end]``."""
    if start <= trna.first:
        return "5'-half" if trna.anticodon - 1 <= end <= trna.anticodon + 2 else "5'-tRF"
    if end > len(trna.sequence) - 3 and trna.sequence.endswith("CCA"):
        return "3'-half" if trna.anticodon - 1 <= start <= trna.anticodon + 2 else "3'-tRF"
    return "i-tRF"


def fragment_matrix(bam_files: Dict[str, Path], other_fasta: Path) -> pd.DataFrame:
    """Fragment x sample read counts for ``{sample: bam}`` of ``align_by_priority``.

    A read counts once, for its sequence. Reads that were assigned to a miRNA
    hairpin are not counted here.
    """
    space = TRNASpace(other_fasta)
    known: Dict[str, Optional[Tuple]] = {}
    columns = {}
    for sample, bam in bam_files.items():
        reads: Counter = Counter()
        for read, _, primary in iter_alignments(bam):
            if primary and not read.is_reverse and OTHER_RNA_SEPARATOR in read.reference_name:
                reads[read.query_sequence] += 1
        for sequence in reads.keys() - known.keys():
            known[sequence] = space.describe(sequence)
        columns[sample] = {known[s]: float(n) for s, n in reads.items() if known[s]}
    rows = sorted({key for column in columns.values() for key in column})
    matrix = pd.DataFrame(
        {sample: [column.get(row, 0.0) for row in rows] for sample, column in columns.items()},
        index=pd.MultiIndex.from_tuples(rows, names=FRAGMENT_KEYS) if rows
        else pd.MultiIndex.from_arrays([[]] * len(FRAGMENT_KEYS), names=FRAGMENT_KEYS))
    return matrix.loc[matrix.sum(axis=1).sort_values(ascending=False, kind="stable").index]


def group_matrix(fragments: pd.DataFrame) -> pd.DataFrame:
    """Counts per tRNA and type, such as ``Gly-GCC 5'-half``."""
    names = [f"{trna} {kind}" for trna, kind in zip(
        fragments.index.get_level_values("trna"), fragments.index.get_level_values("type"))]
    groups = fragments.groupby(pd.Index(names, name="feature", dtype=object)).sum()
    return groups.loc[groups.sum(axis=1).sort_values(ascending=False, kind="stable").index]


def single_matrix(fragments: pd.DataFrame) -> pd.DataFrame:
    """Counts per sequence, with names such as ``Gly-GCC 5'-half GCATTGG...``."""
    names = [f"{trna} {kind} {sequence}" for trna, kind, sequence, *_ in fragments.index]
    return fragments.set_axis(pd.Index(names, name="feature", dtype=object))
