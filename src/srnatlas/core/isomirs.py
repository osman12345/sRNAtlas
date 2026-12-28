"""isomiR detection, miRNA quantification and usage statistics.

Reads are aligned to miRNA hairpins (precursors), not to mature sequences: an
end-to-end aligner cannot place a read that is longer than the mature miRNA, so
3'-extended isomiRs would be lost. Every read is then described relative to the
annotated mature miRNA found at that position in the hairpin.

Variant labels
    ``iso_5p:+N`` / ``iso_5p:-N``  read starts N nt right / left of the annotation
    ``iso_3p:+N`` / ``iso_3p:-N``  read ends N nt right / left of the annotation
    ``iso_add3p:N``                N 3'-terminal nt that do not match the hairpin
    ``iso_snv``                    internal mismatch
"""

import logging
import re
from collections import defaultdict
from pathlib import Path
from typing import Dict, List, NamedTuple, Optional, Tuple

import pandas as pd
from Bio import SeqIO

from .alignments import iter_alignments
from .stats import bh_adjust, compare_proportions

logger = logging.getLogger(__name__)

#: Joins the names of mature miRNAs whose sequences are identical. No read can
#: tell them apart, so they are quantified as one feature.
NAME_SEPARATOR = "/"

#: Names of non-miRNA references are ``type|name``.
OTHER_RNA_SEPARATOR = "|"

ISOMIR_KEYS = ["mirna", "variant", "sequence"]


class Mature(NamedTuple):
    name: str
    start: int
    end: int


class IsomirCall(NamedTuple):
    mirna: str
    variant: str
    sequence: str


def _read_fasta(path: Path) -> Dict[str, str]:
    return {
        r.id: str(r.seq).upper().replace("U", "T") for r in SeqIO.parse(str(path), "fasta")
    }


def locate_matures(hairpin_fasta: Path, mature_fasta: Path) -> Dict[str, List[Mature]]:
    """Map each hairpin to the annotated mature miRNAs it contains."""
    names = defaultdict(list)
    for name, seq in _read_fasta(mature_fasta).items():
        names[seq].append(name)

    placed = set()
    loci: Dict[str, List[Mature]] = {}
    for hairpin, hairpin_seq in _read_fasta(hairpin_fasta).items():
        found = []
        for seq, members in names.items():
            start = hairpin_seq.find(seq)
            while start != -1:
                found.append(Mature(NAME_SEPARATOR.join(members), start, start + len(seq)))
                placed.add(seq)
                start = hairpin_seq.find(seq, start + 1)
        loci[hairpin] = found

    if not placed:
        raise ValueError("No mature miRNA was found in any hairpin. Do both files cover the same species?")
    if len(placed) < len(names):
        logger.warning("%d mature sequences are in no hairpin and cannot be counted", len(names) - len(placed))
    return loci


def _mismatch_positions(md: str) -> List[int]:
    """0-based read positions of mismatches (Bowtie 1 never reports gaps)."""
    positions, pos = [], 0
    for token in re.findall(r"\d+|[A-Z]", md):
        if token.isdigit():
            pos += int(token)
        else:
            positions.append(pos)
            pos += 1
    return positions


def _describe(
    start: int, length: int, mismatches: List[int], mature: Mature, max_5p: int, max_3p: int
) -> Optional[Tuple[int, str]]:
    """Distance from the annotation and variant label, or None if too far away."""
    added = 0
    mismatches = list(mismatches)
    while mismatches and mismatches[-1] == length - 1 - added:
        mismatches.pop()
        added += 1

    d5 = start - mature.start
    d3 = start + length - added - mature.end
    if abs(d5) > max_5p or abs(d3) > max_3p:
        return None
    parts = []
    if d5:
        parts.append(f"iso_5p:{d5:+d}")
    if d3:
        parts.append(f"iso_3p:{d3:+d}")
    if added:
        parts.append(f"iso_add3p:{added}")
    if mismatches:
        parts.append("iso_snv")
    return abs(d5) + abs(d3), ",".join(parts) or "canonical"


def count_isomirs(
    bam_file: Path, loci: Dict[str, List[Mature]], max_5p: int = 2, max_3p: int = 4
) -> pd.Series:
    """Count isomiRs in one BAM of reads aligned to hairpins.

    Each read counts once in total. A read that fits several different mature
    miRNAs equally well is split evenly between them.

    Returns a Series indexed by ``(mirna, variant, sequence)``.
    """
    reads: Dict[str, int] = defaultdict(int)
    hits: Dict[str, set] = defaultdict(set)
    for read, _, is_primary in iter_alignments(bam_file):
        if read.is_reverse or OTHER_RNA_SEPARATOR in read.reference_name:
            continue
        if read.reference_name not in loci:
            raise ValueError(f"{bam_file} was not aligned to these hairpins ({read.reference_name} is unknown)")
        # Secondary records may omit the sequence, but Bowtie 1 always writes it.
        seq = read.query_sequence
        reads[seq] += is_primary
        hits[seq].add((read.reference_name, read.reference_start, read.get_tag("MD")))

    counts: Dict[IsomirCall, float] = defaultdict(float)
    outside = 0
    for seq, n in reads.items():
        best: Dict[str, Tuple[int, str]] = {}
        for hairpin, start, md in hits[seq]:
            mismatches = _mismatch_positions(md)
            for mature in loci[hairpin]:
                call = _describe(start, len(seq), mismatches, mature, max_5p, max_3p)
                if call and (mature.name not in best or call < best[mature.name]):
                    best[mature.name] = call
        if not best:
            outside += n
            continue
        closest = min(distance for distance, _ in best.values())
        winners = [(name, label) for name, (distance, label) in best.items() if distance == closest]
        for name, label in winners:
            counts[IsomirCall(name, label, seq)] += n / len(winners)

    logger.info("%s: %d reads on hairpins, %d outside annotated matures", bam_file, sum(reads.values()), outside)
    index = pd.MultiIndex.from_tuples(list(counts), names=ISOMIR_KEYS)
    return pd.Series(list(counts.values()), index=index, dtype=float)


def isomir_matrix(
    bam_files: Dict[str, Path], hairpin_fasta: Path, mature_fasta: Path, **limits
) -> pd.DataFrame:
    """isomiR x sample counts for ``{sample: bam}``."""
    loci = locate_matures(hairpin_fasta, mature_fasta)
    columns = {sample: count_isomirs(Path(bam), loci, **limits) for sample, bam in bam_files.items()}
    matrix = pd.concat(columns, axis=1).fillna(0.0)
    matrix.index.names = ISOMIR_KEYS
    return matrix.loc[matrix.sum(axis=1).sort_values(ascending=False, kind="stable").index]


def mirna_matrix(isomirs: pd.DataFrame) -> pd.DataFrame:
    """miRNA x sample counts: all isomiRs of a miRNA summed."""
    return isomirs.groupby(level="mirna").sum()


def _group_samples(
    columns, metadata: pd.DataFrame, condition_col: str, reference: str, test: str
) -> Tuple[List[str], List[str]]:
    """Samples of both groups. ``metadata`` is indexed by sample name."""
    if condition_col not in metadata.columns:
        raise ValueError(f"Column '{condition_col}' not found in metadata")
    labels = metadata[condition_col].astype(str)
    groups = []
    for level in (reference, test):
        samples = [s for s in columns if s in labels.index and labels[s] == str(level)]
        if len(samples) < 2:
            raise ValueError(f"'{level}' has {len(samples)} sample(s); at least 2 replicates are needed")
        groups.append(samples)
    return groups[0], groups[1]


def differential_isomir_usage(
    isomirs: pd.DataFrame,
    metadata: pd.DataFrame,
    condition_col: str,
    reference: str,
    test: str,
    min_mirna_count: float = 10,
) -> pd.DataFrame:
    """Test whether an isomiR's share of its miRNA differs between two groups.

    Only miRNAs with at least ``min_mirna_count`` reads in every sample and more
    than one isomiR are tested.
    """
    ref, alt = _group_samples(isomirs.columns, metadata, condition_col, reference, test)
    counts = isomirs[ref + alt]
    totals = counts.groupby(level="mirna").transform("sum")
    n_forms = (counts.sum(axis=1) > 0).groupby(level="mirna").transform("sum")
    keep = (totals >= min_mirna_count).all(axis=1) & (n_forms > 1) & (counts.sum(axis=1) > 0)

    rows = []
    for key, k in counts[keep].iterrows():
        n = totals.loc[key]
        p_ref, p_alt, pvalue = compare_proportions(k[ref], n[ref], k[alt], n[alt])
        rows.append((*key, p_ref, p_alt, p_alt - p_ref, pvalue))
    result = pd.DataFrame(
        rows, columns=[*ISOMIR_KEYS, "usage_reference", "usage_test", "usage_change", "pvalue"]
    )
    result["fdr"] = bh_adjust(result["pvalue"])
    return result.sort_values("pvalue", ignore_index=True)


def detect_arm_pairs(mirna_names: List[str]) -> Dict[str, Dict[str, str]]:
    """Find 5p/3p partners by name.

    Returns ``{'hsa-miR-1': {'5p': feature, '3p': feature}}``. Features that join
    several identical miRNAs are matched through each of their member names, and
    a pair of features is reported once.
    """
    arms: Dict[str, Dict[str, str]] = defaultdict(dict)
    for feature in mirna_names:
        for name in feature.split(NAME_SEPARATOR):
            match = re.fullmatch(r"(.+?)[-_]?([53]p)", name, re.IGNORECASE)
            if match:
                arms[match.group(1)][match.group(2).lower()] = feature
    pairs, seen = {}, set()
    for base, pair in arms.items():
        if len(pair) == 2 and (pair["5p"], pair["3p"]) not in seen:
            seen.add((pair["5p"], pair["3p"]))
            pairs[base] = pair
    return pairs


def analyze_arm_switching(
    counts: pd.DataFrame,
    metadata: pd.DataFrame,
    condition_col: str,
    reference: str,
    test: str,
    min_count: float = 10,
) -> pd.DataFrame:
    """Test whether the 5p share of 5p + 3p reads differs between two groups.

    ``switched`` is True when the dominant arm changes; read it with ``fdr``.
    """
    ref, alt = _group_samples(counts.columns, metadata, condition_col, reference, test)
    rows = []
    for base, pair in detect_arm_pairs(list(counts.index)).items():
        k = counts.loc[pair["5p"]]
        n = k + counts.loc[pair["3p"]]
        if (n[ref + alt] < min_count).any():
            continue
        p_ref, p_alt, pvalue = compare_proportions(k[ref], n[ref], k[alt], n[alt])
        rows.append((base, pair["5p"], pair["3p"], p_ref, p_alt, (p_ref > 0.5) != (p_alt > 0.5), pvalue))
    result = pd.DataFrame(rows, columns=[
        "pre_mirna", "mirna_5p", "mirna_3p", "share_5p_reference", "share_5p_test", "switched", "pvalue",
    ])
    result["fdr"] = bh_adjust(result["pvalue"])
    return result.sort_values("pvalue", ignore_index=True)
