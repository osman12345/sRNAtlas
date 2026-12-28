"""Read-level bookkeeping shared by alignment, counting and QC.

Bowtie 1 writes neither the ``NH`` tag (number of reported hits) nor the
secondary-alignment flag, so nothing downstream can recognise a multi-mapped
read. ``annotate_sam`` adds both while the SAM is streamed to samtools.
``iter_alignments`` reads BAMs and recovers the hit count itself when a BAM
from another tool has no ``NH`` tag.
"""

from __future__ import annotations

from collections import Counter
from itertools import groupby
from pathlib import Path
from typing import TYPE_CHECKING, BinaryIO, Iterable, Iterator, Tuple

if TYPE_CHECKING:
    import pysam

SECONDARY = 0x100
UNMAPPED = 0x4


def annotate_sam(lines: Iterable[bytes], out: BinaryIO) -> None:
    """Copy SAM ``lines`` to ``out``, adding NH tags and secondary flags.

    Bowtie writes all hits of a read consecutively, best first; the first is
    kept as the primary alignment.
    """
    def key(line: bytes) -> bytes:
        return line[:1] if line.startswith(b"@") else line.split(b"\t", 1)[0]

    for name, group in groupby(lines, key):
        if name == b"@":
            out.writelines(group)
            continue
        records = list(group)
        for i, line in enumerate(records):
            fields = line.rstrip(b"\r\n").split(b"\t")
            flag = int(fields[1])
            if not flag & UNMAPPED:
                if i:
                    fields[1] = str(flag | SECONDARY).encode()
                fields.append(b"NH:i:%d" % len(records))
            out.write(b"\t".join(fields) + b"\n")


def iter_alignments(bam_file: Path) -> Iterator[Tuple[pysam.AlignedSegment, int, bool]]:
    """Yield ``(alignment, n_hits, is_primary)`` for every mapped alignment."""
    import pysam  # here so that the app still starts where pysam is not installed

    with pysam.AlignmentFile(str(bam_file), "rb") as bam:
        first = next((r for r in bam if not r.is_unmapped), None)
    if first is None:
        return
    tagged = first.has_tag("NH")

    hits: Counter = Counter()
    if not tagged:
        with pysam.AlignmentFile(str(bam_file), "rb") as bam:
            hits.update(r.query_name for r in bam if not r.is_unmapped)

    seen = set()
    with pysam.AlignmentFile(str(bam_file), "rb") as bam:
        for read in bam:
            if read.is_unmapped:
                continue
            flagged = read.is_secondary or read.is_supplementary
            if tagged:
                yield read, (read.get_tag("NH") if read.has_tag("NH") else 1), not flagged
                continue
            n = hits[read.query_name]
            primary = not flagged
            if primary and n > 1:
                primary = read.query_name not in seen
                seen.add(read.query_name)
            yield read, n, primary
