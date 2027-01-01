"""Assign every read to miRNA or another RNA type.

Order of preference: exact match to a miRNA hairpin, exact match to another RNA,
then the same two with one mismatch, and so on. An exact tRNA fragment is
therefore never reported as a miRNA with a mismatch, and an exact miRNA is never
lost to the snoRNA or tRNA gene it overlaps.

piRNAs are optional and come last, without mismatches: many annotated piRNAs are
fragments of other RNAs.
"""

import subprocess
import tempfile
from pathlib import Path
from typing import Dict, Optional

import pandas as pd

from .alignment import run_alignment, sample_name_from_fastq
from .alignments import iter_alignments
from .isomirs import OTHER_RNA_SEPARATOR
from .pirnas import PIRNA_LENGTHS

HAIRPIN_REST = "miRNA hairpin, outside mature"
UNASSIGNED = "unassigned"


def _samtools(*arguments) -> None:
    done = subprocess.run(["samtools", *map(str, arguments)], capture_output=True, text=True, errors="replace")
    if done.returncode:
        raise RuntimeError(f"samtools {arguments[0]} failed: {done.stderr.strip()}")


def align_by_priority(
    fastq: Path, hairpin_index: Path, other_index: Path, output_dir: Path,
    threads: int = 4, mismatches: int = 1, max_alignments: int = 50,
    pirna_index: Optional[Path] = None,
) -> Dict:
    """Align one sample to the indexes; same result layout as ``run_alignment``.

    The BAM holds every read once (plus its secondary hits), aligned or not.
    """
    fastq, output_dir = Path(fastq), Path(output_dir)
    output_dir.mkdir(parents=True, exist_ok=True)
    sample = sample_name_from_fastq(fastq)
    bam = output_dir / f"{sample}_sorted.bam"
    unaligned = output_dir / f"{sample}_unaligned.fq"
    result = {"sample": sample, "status": "error", "bam_file": None, "unaligned_file": None,
              "stats": None, "bam_read_count": 0, "error": None}
    try:
        with tempfile.TemporaryDirectory(dir=output_dir, prefix=f".{sample}-") as temporary:
            parts, reads, total, log = [], fastq, None, []
            passes = [(m, i) for m in range(mismatches + 1) for i in (hairpin_index, other_index)]
            for number, (allowed, index) in enumerate(passes):
                step = run_alignment(
                    reads, index, Path(temporary) / str(number), threads=threads,
                    mismatches=allowed, max_alignments=max_alignments)
                if step["status"] != "success":
                    return {**result, "error": step["error"]}
                if total is None:
                    total = step["stats"]["total_reads"]
                log.append((Path(temporary) / str(number) / f"{step['sample']}_alignment.log").read_text())
                part = Path(temporary) / f"{number}.bam"
                _samtools("view", "-b", "-F", 4, "-o", part, step["bam_file"])
                parts.append(part)
                left = step["unaligned_file"]
                if not left or not Path(left).stat().st_size:
                    left = None
                    break
                reads = Path(left)
            unaligned.unlink(missing_ok=True)
            missed = step["stats"]["not_aligned"] if left else 0
            rest = Path(temporary) / "rest.bam"
            if left and pirna_index:
                shortest, longest = PIRNA_LENGTHS
                candidates, others = (Path(temporary) / f"{name}.bam" for name in ("candidates", "others"))
                _samtools("view", "-b", "-f", 4, "-e", f"length(seq)>={shortest} && length(seq)<={longest}",
                          "-o", candidates, "-U", others, step["bam_file"])
                reads = Path(temporary) / "candidates.fq"
                _samtools("fastq", "-0", reads, candidates)
                if reads.stat().st_size:
                    step = run_alignment(reads, pirna_index, Path(temporary) / "pirna", threads=threads,
                                         mismatches=0, max_alignments=max_alignments)
                    if step["status"] != "success":
                        return {**result, "error": step["error"]}
                    log.append((Path(temporary) / "pirna" / "candidates_alignment.log").read_text())
                    parts.append(Path(step["bam_file"]))
                    missed -= step["stats"]["total_reads"] - step["stats"]["not_aligned"]
                _samtools("view", "-b", "-f", 4, "-o", rest, others)
                parts.append(rest)
            elif left:
                _samtools("view", "-b", "-f", 4, "-o", rest, step["bam_file"])
                parts.append(rest)
                reads.replace(unaligned)
            _samtools("merge", "-f", "-@", threads, "-o", bam, *parts)
            _samtools("index", bam)
            if missed and not unaligned.exists():
                _samtools("fastq", "-f", 4, "-0", unaligned, bam)
            (output_dir / f"{sample}_alignment.log").write_text("\n".join(log))
    except (RuntimeError, OSError) as error:
        return {**result, "error": str(error)}

    stats = {
        "total_reads": total, "aligned_reads": total - missed, "not_aligned": missed, "suppressed": 0,
        "alignment_rate": 100 * (total - missed) / total if total else 0.0,
    }
    return {**result, "status": "success", "bam_file": str(bam), "stats": stats,
            "unaligned_file": str(unaligned) if missed else None, "bam_read_count": total - missed}


def rna_composition(bam_files: Dict[str, Path], mirna_counts: pd.DataFrame) -> pd.DataFrame:
    """RNA type x sample read counts; each column sums to the reads of the sample.

    ``mirna_counts`` is the miRNA matrix of the same BAMs.
    """
    import pysam

    columns = {}
    for sample, bam in bam_files.items():
        counts = {UNASSIGNED: 0.0}
        on_hairpins = 0
        with pysam.AlignmentFile(str(bam), "rb") as handle:
            counts[UNASSIGNED] += sum(r.is_unmapped for r in handle)
        for read, hits, primary in iter_alignments(bam):
            kind, separator, _ = read.reference_name.partition(OTHER_RNA_SEPARATOR)
            if separator:
                counts[kind] = counts.get(kind, 0.0) + 1 / hits
            elif primary:
                on_hairpins += 1
        counts["miRNA"] = mirna_counts[sample].sum()
        counts[HAIRPIN_REST] = on_hairpins - counts["miRNA"]
        columns[sample] = counts
    table = pd.DataFrame(columns).fillna(0.0).round(2)
    table.index.name = "rna_type"
    others = table.index.difference([UNASSIGNED, "miRNA", HAIRPIN_REST])
    others = table.loc[others].sum(axis=1).sort_values(ascending=False).index
    return table.loc[["miRNA", HAIRPIN_REST, *others, UNASSIGNED]]
