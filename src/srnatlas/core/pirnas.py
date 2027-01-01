"""Counts of piRNAs, and a check whether a sample has any.

Most reads outside the gonads that match an annotated piRNA are fragments of
rRNA, tRNA and other RNAs (Tosar et al. 2018, doi:10.1038/s42003-017-0001-7). So
piRNAs are matched last, without mismatches, and the reads that are left are
checked for the sign of real piRNAs: most of them start with U.
"""

from collections import Counter, defaultdict
from pathlib import Path
from typing import Dict

import pandas as pd

from .alignments import iter_alignments
from .isomirs import OTHER_RNA_SEPARATOR

PIRNA = "piRNA"
#: Lengths of reads that are compared with piRNAs
PIRNA_LENGTHS = (24, 32)
#: Annotated piRNAs that share this many bases with another RNA are left out of the reference
FRAGMENT_OVERLAP = 18
#: Lengths of the sequences that are checked. Shorter ones include variants of miRNAs, which also start with U.
CHECKED_LENGTHS = (26, 31)
#: Least percentage of sequences that start with U. Without piRNAs, it is near 25.
MIN_FIRST_U = 50
MIN_SEQUENCES = 300
LIKELY, UNLIKELY, UNCLEAR = "piRNAs present", "no sign of piRNAs", "too few reads to tell"


def has_pirnas(bam_file: Path) -> bool:
    """Whether the reads of this BAM were compared with piRNAs."""
    import pysam

    with pysam.AlignmentFile(str(bam_file), "rb") as handle:
        return any(name.startswith(PIRNA + OTHER_RNA_SEPARATOR) for name in handle.references)


def pirna_matrix(bam_files: Dict[str, Path]) -> pd.DataFrame:
    """piRNA x sample read counts for ``{sample: bam}`` of ``align_by_priority``.

    Annotated piRNAs overlap. A read belongs to the one with the same 5' end and
    the most similar length. If several fit equally well, it is divided among them.
    """
    columns = {}
    for sample, bam in bam_files.items():
        reads: Counter = Counter()
        fits: Dict[str, Dict] = defaultdict(dict)
        for read, _, primary in iter_alignments(bam):
            name = read.reference_name
            if name.startswith(PIRNA + OTHER_RNA_SEPARATOR):
                sequence = read.query_sequence
                reads[sequence] += primary
                longer = read.header.get_reference_length(name) - len(sequence)
                fits[sequence][name.partition(OTHER_RNA_SEPARATOR)[2]] = (read.reference_start != 0, longer)
        counts: Dict[str, float] = defaultdict(float)
        for sequence, n in reads.items():
            best = min(fits[sequence].values())
            chosen = [name for name, fit in fits[sequence].items() if fit == best]
            for name in chosen:
                counts[name] += n / len(chosen)
        columns[sample] = counts
    names = sorted({name for column in columns.values() for name in column})
    matrix = pd.DataFrame({s: [c.get(n, 0.0) for n in names] for s, c in columns.items()},
                          index=pd.Index(names, name="feature", dtype=object))
    return matrix.loc[matrix.sum(axis=1).sort_values(ascending=False, kind="stable").index]


def pirna_check(bam_files: Dict[str, Path]) -> pd.DataFrame:
    """One row per sample: do the reads that no other RNA explains look like piRNAs?

    Every sequence counts once, because a few frequent fragments would otherwise
    decide. Sequences without a match are included: the annotated piRNAs alone
    start with U because they were chosen so.
    """
    import pysam

    rows = []
    for sample, bam in bam_files.items():
        shortest, longest = PIRNA_LENGTHS
        sequences = set()
        total = reads = annotated = 0
        with pysam.AlignmentFile(str(bam), "rb") as handle:
            for read in handle:
                if read.is_secondary:
                    continue
                total += 1
                matched = not read.is_unmapped
                if matched and not read.reference_name.startswith(PIRNA + OTHER_RNA_SEPARATOR):
                    continue
                if shortest <= read.query_length <= longest:
                    reads += 1
                    annotated += matched
                    if CHECKED_LENGTHS[0] <= read.query_length <= CHECKED_LENGTHS[1]:
                        sequences.add(read.query_sequence)
        share = 100 * sum(s[0] == "T" for s in sequences) / len(sequences) if sequences else 0.0
        rows.append({
            "sample": sample, "reads": total, "unexplained_reads": reads, "annotated_pirna_reads": annotated,
            "sequences_checked": len(sequences), "starts_with_u_percent": round(share, 1),
            "result": UNCLEAR if len(sequences) < MIN_SEQUENCES else LIKELY if share >= MIN_FIRST_U else UNLIKELY,
        })
    return pd.DataFrame(rows).set_index("sample")
