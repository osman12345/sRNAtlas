"""Candidates for new miRNAs: miRDeep2, then the annotation criteria of miRBase and MirGeneDB.

miRDeep2 alone reports many hairpins that are no miRNAs. Its authors ask for a score
cutoff with a signal-to-noise ratio above 10, and for a check of every candidate
against the traces that Drosha and Dicer leave (Fromm et al. 2022, RNA 28:781).
Both are done here, with the reads on every hairpin that miRDeep2 writes down.

A candidate must meet the limits of the high confidence set of miRBase (Kozomara and
Griffiths-Jones 2014, NAR 42:D68). Well-known miRNAs often miss the stricter values that
are typical for MirGeneDB, so these only tell whether the evidence is strong.

Reads that belong to another known RNA, such as a tRNA, are not given to miRDeep2.
"""

import gzip
import os
import re
import shutil
import subprocess
import tempfile
from collections import Counter, defaultdict
from pathlib import Path
from typing import Callable, Dict, Iterable, Iterator, List, NamedTuple, Optional, Tuple

import pandas as pd
from Bio import SeqIO

from .genomes import Genome
from .isomirs import OTHER_RNA_SEPARATOR
from .pirnas import PIRNA

PROGRAMS = ("mapper.pl", "miRDeep2.pl", "bowtie", "RNAfold", "randfold")
VARIABLE = "SRNATLAS_MIRDEEP2"
INSTALL = "conda create -n mirdeep2 -c conda-forge -c bioconda mirdeep2"

MIN_LENGTH = 18             # of a read, for miRDeep2
SIGNAL_TO_NOISE = 10
# miRBase, high confidence
OVERHANG = (0, 4)           # nt at the 3' end of each arm. 2 is typical
MIN_SAME_START = 50         # % of the mature reads
MIN_PAIRED = 60             # % of the bases of the mature sequence
# MirGeneDB
MIN_ON_ARMS = 90            # % of the reads on the hairpin
MIN_LOOP = 8                # nt between the two arms
STRONG = {"same_start_percent": 90, "star_reads": 10, "base_pairs": 16}
FLANK = 10                  # nt around the hairpin that count for the precision
ENDS = (2, 4)               # nt a read of an arm may start or end from it, as for known miRNAs

CHECKS = {
    "score": f"miRDeep2 score with a signal-to-noise ratio of at least {SIGNAL_TO_NOISE}",
    "reads": "enough reads of the mature sequence",
    "both_arms": "reads from both arms of the hairpin",
    "overhang": f"3' ends {OVERHANG[0]} to {OVERHANG[1]} nt longer than the other arm, as Drosha and Dicer cut",
    "same_start": f"at least {MIN_SAME_START}% of the mature reads start at the same position",
    "precise": f"at least {MIN_ON_ARMS}% of the reads on the hairpin belong to one of the two arms",
    "pairs": f"at least {MIN_PAIRED}% of the mature sequence paired, and a loop of at least {MIN_LOOP} nt",
    "not_known": "not part of a known miRNA hairpin, and no rRNA or tRNA",
}


class Hairpin(NamedTuple):
    """One precursor of miRDeep2 with its reads. Positions start at 0 and ends are exclusive."""
    name: str
    sequence: str
    structure: str
    mature: Tuple[int, int]
    star: Tuple[int, int]
    reads: List[Tuple[str, int, int, int]]  # sample prefix, number, start, end
    text: str


def mirdeep_folder() -> Optional[Path]:
    """Folder with the miRDeep2 programs, or None when it is not installed.

    It is best installed in an environment of its own, so its folder can be given
    in ``SRNATLAS_MIRDEEP2``.
    """
    given = os.environ.get(VARIABLE)
    if given:
        folders = [Path(given).expanduser(), Path(given).expanduser() / "bin"]
    else:
        found = shutil.which("miRDeep2.pl")
        folders = [Path(found).parent] if found else []
        conda = os.environ.get("CONDA_PREFIX")
        if conda:  # next to this environment, or below the base environment
            folders += [Path(conda).parent / "mirdeep2" / "bin", Path(conda) / "envs" / "mirdeep2" / "bin"]
    for folder in folders:
        if all(shutil.which(p, path=f"{folder}{os.pathsep}{os.environ.get('PATH', '')}") for p in PROGRAMS) \
                and (folder / "miRDeep2.pl").is_file():
            return folder
    return None


def require_mirdeep() -> Path:
    folder = mirdeep_folder()
    if folder is None:
        raise RuntimeError(f"Looking for new miRNAs needs miRDeep2, which was not found. Install it with '{INSTALL}'. "
                           f"If it is still not found, set {VARIABLE} to the folder of this environment")
    return folder


def mirdeep_version(folder: Path) -> str:
    found = re.search(r"version\s*=\s*\"([\d.]+)\"", (folder / "miRDeep2.pl").read_text(errors="replace"))
    return found[1] if found else "unknown"


#: Shuffle number n always has the seed n
SEEDED_SHUFFLE = """#!/usr/bin/env perl
my $counter = "$ENV{SRNATLAS_WORK}/shuffles";
my $n = 1 + (-s $counter || 0);
open(my $out, ">>", $counter) or die $!;
print $out ".";
close $out;
srand($n);
my $program = "$ENV{SRNATLAS_PROGRAMS}/permute_structure.pl";
do $program;
die $@ if $@;
"""


def _make_repeatable(work: Path) -> None:
    """miRDeep2 estimates the noise with random shuffles. The same data must give the same result."""
    (work / "first").mkdir()
    shuffle = work / "first" / "permute_structure.pl"
    shuffle.write_text(SEEDED_SHUFFLE)
    shuffle.chmod(0o755)


def _run(folder: Path, work: Path, *command: str) -> str:
    """Run a program of miRDeep2, which starts others by name and writes into the current folder."""
    path = os.pathsep.join((str(work / "first"), str(folder), os.environ.get("PATH", "")))
    environment = {**os.environ, "PATH": path, "LC_ALL": "C", "PERL_HASH_SEED": "0", "PERL_PERTURB_KEYS": "0",
                   "SRNATLAS_WORK": str(work), "SRNATLAS_PROGRAMS": str(folder)}
    environment.pop("PERL_RAND_SEED", None)  # would make all shuffles the same
    done = subprocess.run(command, cwd=work, env=environment, capture_output=True, text=True, errors="replace")
    if done.returncode:
        end = "\n".join((done.stderr.strip() or done.stdout.strip()).splitlines()[-8:])
        raise RuntimeError(f"{command[0]} failed: {end}")
    return done.stdout


# Reads

def sample_prefixes(samples: Iterable[str]) -> Dict[str, str]:
    """Three letters for every sample, which miRDeep2 needs."""
    letters = "abcdefghijklmnopqrstuvwxyz"
    return {s: letters[i // 676 % 26] + letters[i // 26 % 26] + letters[i % 26] for i, s in enumerate(samples)}


def collect_reads(bams: Dict[str, Path]) -> Tuple[Dict[str, Counter], Dict[str, Counter]]:
    """Number of every sequence by sample: reads for miRDeep2, and reads that no known RNA explains."""
    import pysam

    usable, unexplained = {}, {}
    for sample, bam in bams.items():
        usable[sample], unexplained[sample] = Counter(), Counter()
        with pysam.AlignmentFile(str(bam), "rb") as handle:
            for read in handle:
                if read.is_secondary or read.is_supplementary:
                    continue
                sequence = read.get_forward_sequence()
                if read.is_unmapped:
                    unexplained[sample][sequence] += 1
                else:
                    kind, separator, _ = read.reference_name.partition(OTHER_RNA_SEPARATOR)
                    if separator and kind != PIRNA:
                        continue
                if len(sequence) >= MIN_LENGTH and not set(sequence) - set("ACGT"):
                    usable[sample][sequence] += 1
    return usable, unexplained


def _write_fasta(path: Path, sequences: Iterable[Tuple[str, str]]) -> int:
    n = 0
    with open(path, "w") as out:
        for name, sequence in sequences:
            out.write(f">{name}\n{sequence}\n")
            n += 1
    return n


def _mirbase(source: Path, target: Path) -> None:
    """Names without spaces, in the alphabet of the genome."""
    opener = gzip.open if Path(source).suffix == ".gz" else open
    with opener(source, "rt") as handle:
        _write_fasta(target, ((re.sub(r"[^A-Za-z0-9*._-]", "_", r.id), re.sub(r"[^ACGT]", "N", str(r.seq).upper().replace("U", "T")))
                              for r in SeqIO.parse(handle, "fasta")))


def genome_check(folder: Path, work: Path, unexplained: Dict[str, Counter], threads: int) -> pd.DataFrame:
    """One row per sample: how many of the unexplained reads are in the genome at all?"""
    sequences = sorted({s for reads in unexplained.values() for s in reads})
    found = set()
    if sequences:
        _write_fasta(work / "unexplained.fa", ((str(i), s) for i, s in enumerate(sequences)))
        _run(folder, work, "bowtie", "-p", str(threads), "-f", "-v", "1", "-k", "1", "--suppress", "2,3,4,5,6,7,8",
             "genome", "unexplained.fa", "in_genome.txt")
        found = {sequences[int(i)] for i in (work / "in_genome.txt").read_text().split()}
    rows = []
    for sample, reads in unexplained.items():
        total, inside = sum(reads.values()), sum(n for s, n in reads.items() if s in found)
        rows.append({"sample": sample, "unexplained_reads": total, "in_genome": inside, "not_in_genome": total - inside,
                     "in_genome_percent": round(100 * inside / total, 1) if total else 0.0})
    return pd.DataFrame(rows).set_index("sample")


# Output of miRDeep2

def read_results(path: Path) -> Tuple[pd.DataFrame, pd.DataFrame, pd.DataFrame]:
    """Survey of the score cutoffs, new hairpins and known miRNAs of a ``result_*.csv``."""
    tables: Dict[str, List[List[str]]] = {"survey": [], "novel": [], "known": []}
    current = None
    for line in Path(path).read_text().splitlines():
        cells = line.split("\t")
        if line.startswith("miRDeep2 score\t"):
            current = "survey"
        elif line.startswith("novel miRNAs predicted"):
            current = "novel"
            continue
        elif line.startswith("mature miRBase miRNAs detected"):
            current = "known"
            continue
        elif line.startswith("#miRBase miRNAs not detected"):
            break
        if current and len(cells) > 1:
            tables[current].append(cells)

    def frame(rows: List[List[str]]) -> pd.DataFrame:
        if not rows:
            return pd.DataFrame()
        width = len(rows[0])
        return pd.DataFrame([(r + [""] * width)[:width] for r in rows[1:]], columns=rows[0])

    survey, novel, known = (frame(tables[t]) for t in ("survey", "novel", "known"))
    if len(survey):
        survey = survey[["miRDeep2 score", "novel miRNAs reported by miRDeep2", "estimated signal-to-noise"]]
        survey.columns = ["score", "candidates", "signal_to_noise"]
        survey = survey.apply(pd.to_numeric, errors="coerce")
    return survey, novel, known


def score_cutoff(survey: pd.DataFrame) -> Optional[float]:
    """The lowest score from which the signal-to-noise ratio is high enough, if there is one."""
    if survey.empty:
        return None
    cutoff = None
    for row in survey.sort_values("score", ascending=False).itertuples():
        if not row.signal_to_noise >= SIGNAL_TO_NOISE:
            break
        cutoff = float(row.score)
    return cutoff


def _region(line: str, letter: str) -> Tuple[int, int]:
    first = line.find(letter)
    return (first, line.rfind(letter) + 1) if first >= 0 else (0, 0)


def read_hairpins(path: Path) -> Iterator[Hairpin]:
    """The hairpins of an ``output.mrd``."""
    def parse(lines: List[str]) -> Hairpin:
        fields: Dict[str, str] = {}
        reads = []
        for line in lines[1:]:
            cells = line.split()
            if len(cells) >= 2 and cells[0] in ("exp", "pri_seq", "pri_struct"):
                fields[cells[0]] = cells[1]
            read = re.match(r"([a-z]{3})_\d+_x(\d+)\s+(\.*)([A-Za-z]+)\.*\s+\d+\s*$", line)
            if read:
                start = len(read[3])
                reads.append((read[1], int(read[2]), start, start + len(read[4])))
        return Hairpin(lines[0][1:].strip(), fields["pri_seq"].upper().replace("U", "T"), fields["pri_struct"],
                       _region(fields["exp"], "M"), _region(fields["exp"], "S"), reads, "\n".join(lines).rstrip() + "\n")

    block: List[str] = []
    with open(path) as handle:
        for line in handle:
            if line.startswith(">"):
                if block:
                    yield parse(block)
                block = []
            if block or line.startswith(">"):
                block.append(line.rstrip("\n"))
    if block:
        yield parse(block)


# Criteria

def _partners(structure: str) -> Dict[int, int]:
    pairs, opened = {}, []
    for i, symbol in enumerate(structure):
        if symbol == "(":
            opened.append(i)
        elif symbol == ")":
            j = opened.pop()
            pairs[i], pairs[j] = j, i
    return pairs


def _partner(pairs: Dict[int, int], position: int, inwards: int) -> Optional[int]:
    """Where a position lies on the other strand, also when it is unpaired itself."""
    for step in range(5):
        found = pairs.get(position + step * inwards)
        if found is not None:
            return found + step * inwards
    return None


def _most_common(values: Counter) -> int:
    return min(values, key=lambda v: (-values[v], v))


def measure(hairpin: Hairpin) -> Dict:
    """The traces of Drosha and Dicer in the reads on a hairpin."""
    mature, star = hairpin.mature, hairpin.star
    pairs = _partners(hairpin.structure)

    def reads_of(arm: Tuple[int, int]) -> List[Tuple[str, int, int, int]]:
        """Reads that lie on an arm with most of their length"""
        return [r for r in hairpin.reads if 2 * (min(r[3], arm[1]) - max(r[2], arm[0])) > r[3] - r[2]]

    def ends(reads) -> Tuple[int, int]:
        starts, stops = Counter(), Counter()
        for _, n, start, end in reads:
            starts[start] += n
            stops[end] += n
        return _most_common(starts), _most_common(stops)

    on_mature, on_star = reads_of(mature), reads_of(star)
    if on_mature:
        mature = ends(on_mature)
    if on_star:
        star = ends(on_star)
    five, three = sorted((mature, star))

    def belongs(read, arm) -> bool:
        return abs(read[2] - arm[0]) <= ENDS[0] and abs(read[3] - arm[1]) <= ENDS[1]

    near = [r for r in hairpin.reads if r[3] > five[0] - FLANK and r[2] < three[1] + FLANK]
    total = sum(r[1] for r in near)
    precise = sum(r[1] for r in near if belongs(r, mature) or belongs(r, star))
    n_mature = sum(r[1] for r in on_mature)
    same = sum(r[1] for r in on_mature if r[2] == mature[0])

    # The last base of each arm, and the base opposite of the first base of the other arm
    dicer = _partner(pairs, three[0], 1)
    drosha = _partner(pairs, five[0], 1)
    return {
        "mature_sequence": hairpin.sequence[slice(*mature)], "star_sequence": hairpin.sequence[slice(*star)],
        "hairpin_sequence": hairpin.sequence[five[0]:three[1]],
        "structure": hairpin.structure[five[0]:three[1]],
        "mature_arm": "5p" if mature == five else "3p",
        "mature_reads": n_mature, "star_reads": sum(r[1] for r in on_star),
        "samples": len({r[0] for r in on_mature}),
        "same_start_percent": round(100 * same / n_mature, 1) if n_mature else 0.0,
        "on_arms_percent": round(100 * precise / total, 1) if total else 0.0,
        "overhang_loop": None if dicer is None else five[1] - 1 - dicer,
        "overhang_end": None if drosha is None else three[1] - 1 - drosha,
        "paired_percent": round(100 * sum(i in pairs for i in range(*mature)) / (mature[1] - mature[0]), 1),
        "base_pairs": sum(five[0] <= i < five[1] and three[0] <= j < three[1] for i, j in pairs.items()),
        "loop_length": three[0] - five[1],
    }


def failed_checks(row: Dict, cutoff: Optional[float], min_reads: int) -> List[str]:
    passed = {
        "score": cutoff is not None and row["score"] >= cutoff,
        "reads": row["mature_reads"] >= min_reads,
        "both_arms": row["star_reads"] > 0,
        "overhang": all(row[k] is not None and OVERHANG[0] <= row[k] <= OVERHANG[1] for k in ("overhang_loop", "overhang_end")),
        "same_start": row["same_start_percent"] >= MIN_SAME_START,
        "precise": row["on_arms_percent"] >= MIN_ON_ARMS,
        "pairs": row["paired_percent"] >= MIN_PAIRED and row["loop_length"] >= MIN_LOOP,
        "not_known": not row["known_hairpin"] and not row["rfam"],
    }
    return [name for name in CHECKS if not passed[name]]


def is_strong(row: Dict) -> bool:
    """Whether the reads are as clear as those of most miRNAs in MirGeneDB."""
    return all(row[key] >= least for key, least in STRONG.items())


def evaluate(results_csv: Path, output_mrd: Path, hairpin_fasta: Path, samples: Dict[str, str],
             min_reads: int) -> Tuple[pd.DataFrame, pd.DataFrame, pd.DataFrame, Dict, str]:
    """Candidates, their reads per sample, the survey, a summary, and the drawings of the hairpins."""
    survey, novel, known = read_results(results_csv)
    cutoff = score_cutoff(survey)
    references = {r.id: str(r.seq).upper().replace("U", "T") for r in SeqIO.parse(hairpin_fasta, "fasta")}
    wanted = {row[t.columns[0]]: (kind, row) for kind, t in (("novel", novel), ("known", known)) for _, row in t.iterrows()}

    rows, counts, drawings = [], {}, {}
    known_checks: Dict[str, bool] = {}
    for hairpin in read_hairpins(output_mrd):
        if hairpin.name not in wanted:
            continue
        kind, entry = wanted[hairpin.name]
        values = measure(hairpin)
        rfam = entry["rfam alert"].strip()
        row = {
            "score": float(entry["miRDeep2 score"]), "location": entry["precursor coordinate"],
            "same_seed_as": entry["example miRBase miRNA with the same seed"].strip("- "),
            "rfam": "" if rfam == "-" else rfam, **values,
            "known_hairpin": "/".join(sorted(n for n, s in references.items() if values["mature_sequence"] in s)),
        }
        if kind == "known":
            # Known by definition, and the score is no question of the biology
            failed = [f for f in failed_checks(row, cutoff, min_reads) if f not in ("not_known", "score")]
            if "reads" not in failed:
                # miRDeep2 may list a known miRNA on several hairpins, of which one is right
                name = entry["mature miRBase miRNA"]
                known_checks[name] = known_checks.get(name, False) or not failed
            continue
        failed = failed_checks(row, cutoff, min_reads)
        by_sample: Counter = Counter()
        for prefix, n, start, end in hairpin.reads:
            if 2 * (min(end, hairpin.mature[1]) - max(start, hairpin.mature[0])) > end - start:
                by_sample[prefix] += n
        rows.append({**row, "passed": not failed, "strong": not failed and is_strong(row), "failed": ", ".join(failed), "id": hairpin.name})
        counts[hairpin.name] = [by_sample.get(samples[s], 0) for s in samples]
        drawings[hairpin.name] = hairpin.text

    columns = ["candidate", "passed", "strong", "failed", "score", "mature_sequence", "star_sequence", "mature_arm", "mature_reads",
               "star_reads", "samples", "same_start_percent", "on_arms_percent", "overhang_loop", "overhang_end", "paired_percent", "base_pairs",
               "loop_length", "same_seed_as", "known_hairpin", "rfam", "location", "hairpin_sequence", "structure"]
    rows.sort(key=lambda r: (not r["passed"], not r["strong"], r["failed"].count(","), -r["score"]))
    names = {r["id"]: f"candidate-{i}" for i, r in enumerate(rows, 1)}
    table = pd.DataFrame([{**r, "candidate": names[r["id"]]} for r in rows], columns=columns).set_index("candidate")
    for column in ("overhang_loop", "overhang_end"):
        table[column] = table[column].astype("Int64")
    matrix = pd.DataFrame([counts[r["id"]] for r in rows], columns=list(samples),
                          index=pd.Index([names[r["id"]] for r in rows], name="feature", dtype=object))
    summary = {
        "score_cutoff": cutoff, "hairpins": len(table), "passed": int(table["passed"].sum()), "strong": int(table["strong"].sum()),
        "known_checked": len(known_checks), "known_passed": sum(known_checks.values()),
        "min_reads": min_reads, "signal_to_noise": SIGNAL_TO_NOISE,
    }
    text = "\n".join(f"{names[r['id']]}\n{drawings[r['id']]}" for r in rows)
    return table, matrix, survey, summary, text


# The whole analysis

def find_new_mirnas(bams: Dict[str, Path], genome: Genome, hairpin: Path, mature: Path, outdir: Path,
                    related: Iterable[Path] = (), threads: int = 4, min_reads: int = 10,
                    progress: Callable[[str], None] = print) -> Dict:
    """Run miRDeep2 on all samples together and write the tables to ``outdir``.

    related: mature miRNAs of other species. A seed they share supports a candidate.
    """
    folder = require_mirdeep()
    outdir = Path(outdir).resolve()  # the programs run in another folder
    outdir.mkdir(parents=True, exist_ok=True)
    prefixes = sample_prefixes(bams)
    usable, unexplained = collect_reads(bams)
    with tempfile.TemporaryDirectory(dir=outdir, prefix=".mirdeep2-") as temporary:
        work = Path(temporary)
        # Names without spaces: the programs are Perl scripts that start each other through the shell
        for file in genome.path.glob("genome.*"):
            (work / file.name).symlink_to(file.resolve())
        _mirbase(hairpin, work / "hairpin.fa")
        _mirbase(mature, work / "mature.fa")
        others = list(related)
        if others:
            for i, path in enumerate(others):
                _mirbase(path, work / f"related_{i}.fa")
            (work / "related.fa").write_text("".join((work / f"related_{i}.fa").read_text() for i in range(len(others))))

        progress("Comparing the unexplained reads with the genome")
        check = genome_check(folder, work, unexplained, threads)
        check.to_csv(outdir / "genome_check.csv")

        number = 0
        given: Dict[str, int] = defaultdict(int)
        with open(work / "reads.fa", "w") as out:
            for sample, reads in usable.items():
                for sequence, n in reads.most_common():
                    out.write(f">{prefixes[sample]}_{number}_x{n}\n{sequence}\n")
                    number += 1
                    given[sample] += n
        if not number:
            raise ValueError("No read can be used to look for new miRNAs")
        progress("Aligning the reads to the genome")
        _run(folder, work, "mapper.pl", "reads.fa", "-c", "-p", "genome", "-t", "reads.arf", "-o", str(threads))
        if not (work / "reads.arf").stat().st_size:
            raise ValueError("No read aligns to the genome. Is it the right species?")
        progress("Running miRDeep2")
        _make_repeatable(work)
        _run(folder, work, "miRDeep2.pl", "reads.fa", "genome.fa", "reads.arf", "mature.fa",
             "related.fa" if others else "none", "hairpin.fa", "-d", "-P", "-v")
        if not (work / "shuffles").exists():
            raise RuntimeError("The noise was not estimated. This version of miRDeep2 may not fit sRNAtlas")
        results = sorted(work.glob("result_*.csv"))
        hairpins = sorted(work.glob("mirdeep_runs/*/output.mrd"))
        if not results or not hairpins:
            raise RuntimeError("miRDeep2 gave no results")
        progress("Checking the candidates")
        table, matrix, survey, summary, text = evaluate(results[-1], hairpins[-1], hairpin, prefixes, min_reads)
    table.to_csv(outdir / "candidates.csv")
    matrix.to_csv(outdir / "candidate_counts.csv")
    survey.to_csv(outdir / "score_cutoffs.csv", index=False)
    (outdir / "hairpins.txt").write_text(text)
    return {**summary, "reads_used": sum(given.values()), "mirdeep2": mirdeep_version(folder), "genome": genome.info}
