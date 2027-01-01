"""Unique molecular identifiers (UMIs): one read for every RNA molecule.

Cutadapt moves the UMI from the read into its name (see ``trimming``). Here, reads
with the same UMI and the same insert are reduced to one. Both must be identical.
Merging UMIs that differ by one base would remove a few more PCR copies with
sequencing errors, but it also merges real molecules of abundant miRNAs.
"""

import math
from collections import Counter
from pathlib import Path
from typing import Dict, List, Optional

import numpy as np
import pandas as pd

# Where the UMI is in the read
AFTER_ADAPTER, START, BEFORE_ADAPTER = "after_adapter", "start", "before_adapter"
POSITIONS = {
    AFTER_ADAPTER: "after the 3' adapter",
    START: "at the start of the read",
    BEFORE_ADAPTER: "between the RNA and the 3' adapter",
}
MIN_LENGTH, MAX_LENGTH = 4, 20
EXAMINED = 200_000   # molecules whose UMIs are examined
SAME_BASE = 0.8      # no base is this frequent at a position of a real UMI
LOST = 0.05          # accepted share of molecules that got a UMI already in use
FEW_READS = 50       # percent of reads in which a UMI should be found


def check(position: Optional[str], length: int, adapter_5: Optional[str] = None, clip_3p: int = 0) -> Optional[str]:
    """Why these settings cannot be used, or None."""
    if not position:
        return None
    if position not in POSITIONS:
        return f"umi must be one of: {', '.join(POSITIONS)}"
    if not MIN_LENGTH <= length <= MAX_LENGTH:
        return f"The UMI length must be {MIN_LENGTH} to {MAX_LENGTH} nt"
    if adapter_5:
        return "UMIs cannot be combined with a 5' adapter"
    if position == BEFORE_ADAPTER and clip_3p:
        return "A UMI before the 3' adapter cannot be combined with random bases at the 3' end"
    return None


def lost_molecules(seen: int, length: int) -> float:
    """Expected share of the molecules of one insert that are missed.

    ``seen`` of the 4**length possible UMIs were found with it. Two molecules with
    the same UMI count as one, so the real number of molecules is higher.
    """
    possible = 4 ** length
    if seen >= possible:
        return 1.0
    return 1 - seen / (-possible * math.log1p(-seen / possible)) if seen else 0.0


def deduplicate(fastq: Path, output: Path, length: int, threads: int = 1) -> Dict:
    """Keep the first read of every combination of UMI and insert.

    The UMI is the last ``length`` letters of the read name. Reads with an
    unreadable base (N) in the UMI are removed.
    """
    import dnaio  # comes with cutadapt

    # One 64-bit number per read instead of its sequence, so that deep libraries fit into memory.
    with dnaio.open(fastq) as reads:
        names = ((read.name[-length:], read.sequence) for read in reads)
        keys = np.fromiter((0 if "N" in umi else hash((umi, insert)) or 1 for umi, insert in names), dtype=np.int64)
    keep = np.zeros(len(keys), dtype=bool)
    keep[np.unique(keys, return_index=True)[1]] = True
    keep &= keys != 0

    molecules: Counter = Counter()  # of every insert
    examined: List[str] = []
    with dnaio.open(fastq) as reads, dnaio.open(output, mode="w", fileformat="fastq", open_threads=threads) as out:
        for read, kept in zip(reads, keep.tolist()):
            if kept:
                out.write(read)
                molecules[read.sequence] += 1
                if len(examined) < EXAMINED:
                    examined.append(read.name[-length:])

    insert, most = molecules.most_common(1)[0] if molecules else ("", 0)
    kept, unreadable = int(keep.sum()), int((keys == 0).sum())
    return {
        "umi_reads": len(keys), "umi_molecules": kept, "umi_unreadable": unreadable,
        "duplicate_rate": 100 * (len(keys) - unreadable - kept) / max(1, len(keys) - unreadable),
        "umi_lost": 100 * lost_molecules(most, length),
        "umi_warning": " ".join(warnings_for(examined, insert, most, length)),
    }


def warnings_for(umis: List[str], insert: str, most: int, length: int) -> List[str]:
    """Signs that the settings are wrong or the UMIs too short."""
    found = []
    if len(umis) >= 1000:
        fixed = [i + 1 for i, column in enumerate(zip(*umis)) if max(Counter(column).values()) > SAME_BASE * len(umis)]
        if fixed:
            found.append(f"Position {', '.join(map(str, fixed))} of the UMI has nearly always the same base, so it is not "
                         "random. Check the position and length of the UMI.")
    lost = lost_molecules(most, length)
    if lost > LOST:
        found.append(f"The UMIs of {length} nt are too few for the most frequent RNA ({insert}): about {100 * lost:.0f}% of "
                     "its molecules are missing. Frequent RNAs are counted too low, so compare the result with an "
                     "analysis without UMIs.")
    return found


def totals(stats: pd.DataFrame, position: Optional[str], length: int) -> Dict:
    """What the Methods section says about the UMIs of all samples."""
    if not position:
        return {}
    return {"umi": position, "umi_length": length, "umi_reads": int(stats["umi_reads"].sum()),
            "umi_molecules": int(stats["umi_molecules"].sum())}
