"""Genomes and the search for new miRNAs."""

import gzip
import hashlib
import json
import os
import random
import shutil
import signal
import time

import pandas as pd
import pytest
import yaml
from Bio import SeqIO

from srnatlas import genome_jobs
from srnatlas.cli import main
from srnatlas.config import ConfigError, load_config
from srnatlas.core import genomes, new_mirnas
from srnatlas.core.genomes import list_genomes, load_genome, prepare_genome
from srnatlas.core.methods import methods_markdown, write_methods
from srnatlas.core.new_mirnas import CHECKS, evaluate, measure, read_hairpins, read_results, sample_prefixes, score_cutoff
from srnatlas.core.reference_sets import DATA, build_reference_set, only_one
from srnatlas.results import load_results, methods_log
from tests.package.test_known_answers import ADAPTER, rna, write_fasta, write_fastq

needs_bowtie = pytest.mark.skipif(not shutil.which("bowtie-build"), reason="needs bowtie")
needs_mirdeep = pytest.mark.skipif(
    not new_mirnas.mirdeep_folder() or not shutil.which("samtools"), reason="needs miRDeep2")

# cel-mir-35, as miRDeep2 shows it in its tutorial, with 31 and 18 nt around the hairpin
SEQUENCE = ("caacuauuauucucggaucagaucgagccauugcugguuucuuccacagugguacuuuccauuagaacuaucaccggguggaaacuagcaguggcucgaucuuuuccacu")
STRUCTURE = "..............(((..(((((((((((((((((((((((.((.(.((((((.(((......))).)))))).))).)))))))))))))))))))))))..)))..."
MATURE, STAR = (70, 92), (31, 54)
GOOD = [(300, *MATURE), (15, 70, 91), (20, *STAR)]


def block(name, reads, mature=MATURE, star=STAR, structure=STRUCTURE):
    exp = "".join("M" if mature[0] <= i < mature[1] else "S" if star[0] <= i < star[1] else "f" for i in range(len(SEQUENCE)))
    lines = [f">{name}", "score total\t\t  10", f"exp                            {exp}", f"pri_seq                        {SEQUENCE}",
             f"pri_struct                     {structure}\t#MM"]
    for i, (n, start, end, *sample) in enumerate(reads):
        shown = "." * start + SEQUENCE[start:end] + "." * (len(SEQUENCE) - end)
        lines.append(f"{(sample or ['aaa'])[0]}_{i}_x{n}".ljust(31) + f"{shown}\t0")
    return "\n".join(lines) + "\n\n\n"


def hairpin(tmp_path, reads, **options):
    (tmp_path / "one.mrd").write_text(block("h", reads, **options))
    (found,) = read_hairpins(tmp_path / "one.mrd")
    return measure(found)


def test_a_real_mirna_has_the_traces_of_drosha_and_dicer(tmp_path):
    found = hairpin(tmp_path, GOOD)
    assert found["mature_sequence"] == "TCACCGGGTGGAAACTAGCAGT" and found["star_sequence"] == "TGCTGGTTTCTTCCACAGTGGTA"
    assert (found["mature_arm"], found["mature_reads"], found["star_reads"]) == ("3p", 315, 20)
    assert (found["overhang_loop"], found["overhang_end"]) == (2, 2)
    assert (found["base_pairs"], found["loop_length"]) == (18, 16)
    assert found["same_start_percent"] == found["on_arms_percent"] == 100
    assert hairpin(tmp_path, [*GOOD, (35, 64, 90)])["same_start_percent"] == 90
    assert hairpin(tmp_path, [*GOOD, (335, 50, 68)])["on_arms_percent"] == 50
    assert hairpin(tmp_path, [*GOOD, (500, 0, 18)])["on_arms_percent"] == 100  # far from the hairpin


RESULTS = """miRDeep2 score\tnovel miRNAs reported by miRDeep2\tother\testimated signal-to-noise\texcision gearing
10\t1\t-\t{high}\t1
5\t4\t-\t11.2\t1
4\t8\t-\t8\t1
0\t9\t-\t12\t1



novel miRNAs predicted by miRDeep2
provisional id\tmiRDeep2 score\trfam alert\texample miRBase miRNA with the same seed\tprecursor coordinate
{novel}


mature miRBase miRNAs detected by miRDeep2
tag id\tmiRDeep2 score\trfam alert\tmature miRBase miRNA\texample miRBase miRNA with the same seed\tprecursor coordinate
{known}

#miRBase miRNAs not detected by miRDeep2
x\t1
"""

CASES = {  # name: (reads, score, rfam, checks that fail)
    "good": (GOOD, 50, "-", ""),
    "low": (GOOD, 4.9, "-", "score"),
    "few": ([(4, *MATURE), (4, *STAR)], 50, "-", "reads"),
    "one_arm": (GOOD[:2], 50, "-", "both_arms"),
    "short": ([(300, 70, 89), (20, 31, 54)], 50, "-", "overhang"),
    "smear": ([(90, *MATURE), (60, 66, 88), (60, 73, 95), (20, *STAR)], 50, "-", "same_start, precise"),
    "weaker": ([(60, *MATURE), (40, 71, 92), (20, 31, 52)], 50, "-", ""),
    "ribosomal": (GOOD, 50, "rRNA", "not_known"),
}


def written(tmp_path, high="20", known_sequence="ACGT"):
    row = "{}\t{}\t{}\t-\tchr1:1..9:+"
    (tmp_path / "r.csv").write_text(RESULTS.format(
        high=high, novel="\n".join(row.format(n, c[1], c[2]) for n, c in CASES.items()), known=row.replace("\t-", "\tmiR-x\t-", 1).format("k", 2, "-")))
    (tmp_path / "o.mrd").write_text("".join(block(n, c[0]) for n, c in CASES.items()) + block("k", GOOD) + block("unlisted", GOOD))
    return tmp_path / "r.csv", tmp_path / "o.mrd", write_fasta(tmp_path / "h.fa", {"mir-x": known_sequence})


def test_every_criterion_rejects_candidates(tmp_path):
    table, counts, _, summary, text = evaluate(*written(tmp_path), {"s1": "aaa", "s2": "aab"}, 10)
    assert sorted(table["failed"]) == sorted(c[3] for c in CASES.values())
    assert table["passed"].tolist() == [True] * 2 + [False] * 6 and table["strong"].tolist() == [True] + [False] * 7
    assert {f for c in CASES.values() for f in c[3].split(", ") if f} | {"pairs"} == set(CHECKS)
    assert counts.loc["candidate-1"].to_dict() == {"s1": 315, "s2": 0}
    assert summary["score_cutoff"] == 5 and (summary["known_checked"], summary["known_passed"]) == (1, 1)
    assert text.startswith("candidate-1\n>good\n") and "unlisted" not in text

    table, *_ = evaluate(*written(tmp_path, known_sequence="AA" + "UCACCGGGUGGAAACUAGCAGU" + "AA"), {"s1": "aaa"}, 10)
    assert not table["passed"].any() and set(table["known_hairpin"]) == {"mir-x"}


def test_weak_pairs_are_rejected(tmp_path):
    found = hairpin(tmp_path, GOOD, structure="." * 31 + "(((((((((" + "." * 43 + ")))))))))" + "." * 18)
    assert found["base_pairs"] == 9 and found["paired_percent"] == 40.9
    row = {"score": 9, "rfam": "", "known_hairpin": "", **found}
    assert "pairs" in new_mirnas.failed_checks(row, 5, 10)


def test_no_score_is_good_enough(tmp_path):
    table, _, survey, summary, _ = evaluate(*written(tmp_path, high="9.9"), {"s1": "aaa"}, 10)
    assert summary["score_cutoff"] is None and not table["passed"].any()
    assert score_cutoff(survey.iloc[:0]) is None
    assert all("score" in f for f in table["failed"])


def test_nothing_was_found(tmp_path):
    (tmp_path / "r.csv").write_text(RESULTS.format(high="-", novel="", known=""))
    (tmp_path / "o.mrd").write_text("")
    table, counts, _, summary, text = evaluate(
        tmp_path / "r.csv", tmp_path / "o.mrd", write_fasta(tmp_path / "h.fa", {"x": "ACGT"}), {"s1": "aaa"}, 10)
    assert table.empty and counts.empty and text == "" and summary["hairpins"] == 0
    assert all(t.empty for t in read_results(tmp_path / "r.csv")[1:])


def test_prefixes_are_unique():
    prefixes = list(sample_prefixes(f"s{i}" for i in range(2000)).values())
    assert len(set(prefixes)) == 2000 and {len(p) for p in prefixes} == {3}


# Genomes

@needs_bowtie
def test_own_genome(tmp_path, capsys):
    sequence = rna(random.Random(1), 3000)
    (tmp_path / "g.fa").write_text(f">chr 1|x some text\n{sequence[:1000].lower()}RYK\n{sequence[1000:]}\n>chr2\nACGU\n")
    assert main(["genome", "mine", "--fasta", str(tmp_path / "g.fa"), "--outdir", str(tmp_path / "genomes")]) == 0
    genome = load_genome(tmp_path / "genomes/mine")
    assert str(genome.path) in capsys.readouterr().out
    records = {r.id: str(r.seq) for r in SeqIO.parse(genome.fasta, "fasta")}
    assert records == {"chr": sequence[:1000] + "NNN" + sequence[1000:], "chr2": "ACGT"}
    assert genome.info["bases"] == 3007 and genome.label == "mine (g.fa)" and list_genomes(tmp_path / "genomes") == [genome]
    assert prepare_genome("mine", tmp_path / "genomes") == genome  # is used again
    with pytest.raises(ValueError, match="exists"):
        prepare_genome("mine", tmp_path / "genomes", tmp_path / "g.fa")
    with pytest.raises(ValueError, match="no genome to download"):
        prepare_genome("rno", tmp_path / "genomes")
    for text in ("ACGT\n", ">a\nACGT\n>a\nACGT\n", ">a\n"):
        (tmp_path / "bad.fa").write_text(text)
        with pytest.raises(ValueError):
            prepare_genome("bad", tmp_path / "genomes", tmp_path / "bad.fa")
    assert sorted(p.name for p in (tmp_path / "genomes").iterdir() if p.is_dir()) == ["mine"]


@needs_bowtie
def test_download_goes_on_after_an_interruption(tmp_path, monkeypatch):
    content = gzip.compress(f">1\n{rna(random.Random(2), 200_000)}\n".encode())
    asked = []

    class Response:
        def __init__(self, start):
            self.start, self.status_code = start, 206 if start else 200
            self.headers = {"Content-Length": str(len(content) - start)}

        __enter__ = lambda self: self
        __exit__ = lambda self, *_: None
        raise_for_status = lambda self: None

        def iter_content(self, size):
            part = content[self.start:]
            if len(asked) < 3:
                yield part[:20_000]
                raise genomes.requests.ConnectionError("cut off")
            yield part

    def get(url, headers, **_):
        asked.append(int(headers.get("Range", "bytes=0-")[6:-1]))
        return Response(asked[-1])

    monkeypatch.setattr(genomes.requests, "get", get)
    monkeypatch.setattr(genomes.time, "sleep", lambda s: None)
    with pytest.raises(ValueError, match="damaged"):  # not the genome of Ensembl
        prepare_genome("dre", tmp_path)
    assert not [p for p in tmp_path.iterdir() if p.name != ".dre.lock"]
    asked.clear()
    species = genomes.supported_species()
    dre = {**species["dre"], "genome_sha256": hashlib.sha256(content).hexdigest()}
    monkeypatch.setattr(genomes, "supported_species", lambda: {**species, "dre": dre})
    genome = prepare_genome("dre", tmp_path)
    assert asked == [0, 20_000, 40_000] and genome.info["bases"] == 200_000
    assert genome.info["assembly"].startswith("GRCz11") and genome.info["address"].endswith("primary_assembly.fa.gz")
    assert not [p for p in tmp_path.iterdir() if "download" in p.name]

    monkeypatch.setattr(genomes.shutil, "disk_usage", lambda p: type("Usage", (), {"free": 1000})())
    with pytest.raises(ValueError, match="free disk space"):
        prepare_genome("hsa", tmp_path)


def wait_for(condition):
    end = time.time() + 30
    while not condition():
        assert time.time() < end, "waited too long"
        time.sleep(0.05)


@needs_bowtie
def test_genome_in_the_background(tmp_path):
    root, fasta = tmp_path / "genomes", tmp_path / "g.fa"

    def state():
        return genome_jobs.genome_state("toy", root)

    assert state().state == genome_jobs.MISSING
    fasta.write_text("no fasta")
    assert genome_jobs.start_genome("toy", root, 1, fasta)
    wait_for(lambda: state().state != genome_jobs.RUNNING)
    assert state() == (genome_jobs.FAILED, "The genome is not a FASTA file", 0, 0)

    fasta.write_text(f">1\n{rna(random.Random(1), 3000)}\n")
    assert genome_jobs.start_genome("toy", root, 1, fasta)
    assert state().state in (genome_jobs.RUNNING, genome_jobs.READY)
    wait_for(lambda: state().state == genome_jobs.READY)
    assert load_genome(root / "toy").info["bases"] == 3000
    for file in (root / "toy").iterdir():
        file.unlink()
    (root / "toy").rmdir()
    wait_for(lambda: state().state == genome_jobs.MISSING)  # deleted, not interrupted


@needs_bowtie
def test_stop_a_genome(tmp_path):
    """The program waits for a pipe that nobody writes to"""
    root = tmp_path / "genomes"
    os.mkfifo(tmp_path / "pipe")
    unfinished = lambda: [p for p in root.iterdir() if p.name.startswith(".new-")]  # noqa: E731

    assert genome_jobs.start_genome("toy", root, 1, tmp_path / "pipe")
    assert not genome_jobs.start_genome("toy", root, 1, tmp_path / "pipe")  # only one
    wait_for(unfinished)
    (root / ".toy-download").write_text("half")
    (root / ".new-toy-more-abcdefgh").mkdir()  # of another genome
    genome_jobs.stop_genome("toy", root)
    assert genome_jobs.genome_state("toy", root).state == genome_jobs.MISSING
    assert [p.name for p in unfinished()] == [".new-toy-more-abcdefgh"] and (root / ".toy-download").exists()
    genome_jobs.stop_genome("toy", root)  # nothing to stop

    # Killed from outside, for example by a restart
    assert genome_jobs.start_genome("toy", root, 1, tmp_path / "pipe")
    wait_for(lambda: len(unfinished()) == 2)
    os.killpg(int((root / ".toy.run").read_text()), signal.SIGKILL)
    wait_for(lambda: genome_jobs.genome_state("toy", root).state == genome_jobs.INTERRUPTED)
    (tmp_path / "g.fa").write_text(f">1\n{rna(random.Random(1), 3000)}\n")
    prepare_genome("toy", root, tmp_path / "g.fa")
    assert len(unfinished()) == 1

    with only_one(root / ".other.lock"):  # a batch job makes it
        assert genome_jobs.genome_state("other", root).state == genome_jobs.BY_A_JOB
        assert not genome_jobs.start_genome("other", root)


# The whole analysis

HIDDEN = "hsa-mir-126"


@pytest.fixture
def study(tmp_path):
    """A small genome with real human hairpins, of which the reference lacks one, and two samples."""
    rng = random.Random(5)
    folder = tmp_path / "a study"  # programs in Perl and the shell must cope with the space
    folder.mkdir()
    bundled = {t: {r.id: str(r.seq).replace("U", "T") for r in SeqIO.parse(
        gzip.open(DATA / "mirbase" / f"hsa_{t}.fa.gz", "rt"), "fasta")} for t in ("hairpin", "mature")}
    names = [HIDDEN, *(f"hsa-mir-{n}" for n in ("21", "155", "145", "143", "223", "10a", "140", "150", "22", "27a", "31"))]
    arms = {n: [m for name, m in bundled["mature"].items() if name in (n.replace("mir", "miR") + a for a in ("-5p", "-3p"))]
            for n in names}
    assert all(len(a) == 2 for a in arms.values())
    genome = rna(rng, 2000) + "".join(bundled["hairpin"][n] + rna(rng, 2000) for n in names)
    write_fasta(folder / "genome.fa", {"1": genome, "2": rna(rng, 20_000)})
    trna = rna(rng, 33) + "GCC" + rna(rng, 37) + "CCA"
    write_fasta(folder / "h.fa", {n: bundled["hairpin"][n] for n in names[1:]})
    write_fasta(folder / "m.fa", {f"{n.replace('mir', 'miR')}-{i}": m for n in names[1:] for i, m in enumerate(arms[n])})
    write_fasta(folder / "o.fa", {"tRNA|tRNA-Gly-GCC-1-1": trna})
    sheet = ["sample,fastq"]
    for sample in ("a", "b"):
        reads = [(m[:len(m) - cut] + ADAPTER, n) for n_ in names for m, depth in zip(arms[n_], (300, 90))
                 for cut, n in ((0, depth), (1, depth // 10))]
        reads += [(trna[:30] + ADAPTER, 50), (rna(rng, 24) + ADAPTER, 40), (genome[500:524] + ADAPTER, 10)]
        write_fastq(folder / f"{sample}.fastq", reads)
        sheet.append(f"{sample},{sample}.fastq")
    (folder / "samples.csv").write_text("\n".join(sheet) + "\n")
    build_reference_set("toy", folder, hairpin=folder / "h.fa", mature=folder / "m.fa", other=folder / "o.fa", threads=1)
    return folder


@needs_mirdeep
def test_a_mirna_that_the_reference_lacks_is_found(study):
    prepare_genome("toy", study / "genomes", study / "genome.fa", threads=2)
    config = study / "config.yaml"
    config.write_text(yaml.safe_dump({"samples": "samples.csv", "outdir": "out", "reference": {"set": "toy"},
                                      "novel": {"genome": "genomes/toy"}}))
    assert main(["run", str(config), "--cores", "4"]) == 0
    results = load_results(study / "out", study / "samples.csv")
    novel = results.novel
    (found,) = novel["candidates"].to_dict("records")
    assert found["mature_sequence"] in ("CATTATTACTTTTGGTACGCG", "TCGTACCGTGAGTAATAATGCG")
    assert found["failed"] in ("", "score")  # too few miRNAs here for a good estimate of the noise
    assert (found["overhang_loop"], found["overhang_end"], found["samples"]) == (1, 2, 2)
    assert novel["counts"].loc["candidate-1"].tolist() == [330, 330]
    assert novel["hairpins"]["candidate-1"].count("pri_struct") == 1
    assert novel["genome_check"][["in_genome", "not_in_genome"]].values.tolist() == [[439, 40], [439, 40]]
    assert novel["summary"]["known_checked"] == 11 and novel["summary"]["known_passed"] >= 9
    assert not [p for p in (study / "out/novel").iterdir() if p.name.startswith(".")]  # temporary files are gone
    assert sorted(p.name for p in (study / "genomes/toy").iterdir())[:2] == ["genome.1.ebwt", "genome.2.ebwt"]
    text = methods_markdown(write_methods(methods_log(results)))
    for part in ("## New miRNAs", "gkr688", "rna.079098", "gkaf1049", "of 11 known miRNAs", "| mirdeep2 | 2."):
        assert part in text, part


def test_configuration(study, monkeypatch, capsys):
    config = study / "config.yaml"

    def write(**changes):
        config.write_text(yaml.safe_dump({"samples": "samples.csv", "outdir": "out", "reference": {"set": "toy"}, **changes}))

    write(novel={"genome": "genomes/hsa"})  # will be downloaded
    assert load_config(config)["novel"] == {"genome": str(study / "genomes/hsa"), "min_reads": 10}
    for novel, message in (({"genome": "genomes/toy"}, "srnatlas genome"), ({"min_reads": 5}, "needs genome"),
                           ({"genome": "genomes/hsa", "min_reads": 0}, "whole number")):
        write(novel=novel)
        with pytest.raises(ConfigError, match=message):
            load_config(config)
    write(novel={"genome": "genomes/hsa"}, reference={"fasta": "h.fa"})
    with pytest.raises(ConfigError, match="miRNA reference"):
        load_config(config)

    write(novel={"genome": "genomes/hsa"})
    monkeypatch.setenv(new_mirnas.VARIABLE, str(study))
    assert main(["run", str(config)]) == 1
    assert "needs miRDeep2" in capsys.readouterr().err and not (study / "genomes").exists()


def test_mirdeep_is_found(tmp_path, monkeypatch):
    """In the environment that was given, or in one called mirdeep2 next to this one."""
    programs = tmp_path / "envs/mirdeep2/bin"
    programs.mkdir(parents=True)
    for name in new_mirnas.PROGRAMS:
        (programs / name).write_text('#!/bin/sh\nmy $version="2.0.9";\n')
        (programs / name).chmod(0o755)
    monkeypatch.setenv("PATH", "/nowhere")
    monkeypatch.delenv(new_mirnas.VARIABLE, raising=False)
    monkeypatch.delenv("CONDA_PREFIX", raising=False)
    assert new_mirnas.mirdeep_folder() is None
    for prefix in (tmp_path, tmp_path / "envs/srnatlas"):
        monkeypatch.setenv("CONDA_PREFIX", str(prefix))
        assert new_mirnas.mirdeep_folder() == programs
    monkeypatch.setenv(new_mirnas.VARIABLE, str(tmp_path))
    assert new_mirnas.mirdeep_folder() is None  # a wrong folder is not replaced by another
    for folder in (programs, programs.parent):
        monkeypatch.setenv(new_mirnas.VARIABLE, str(folder))
        assert new_mirnas.mirdeep_folder() == programs
    assert new_mirnas.mirdeep_version(programs) == "2.0.9"
    (programs / "randfold").unlink()
    with pytest.raises(RuntimeError, match="conda create -n mirdeep2"):
        new_mirnas.require_mirdeep()
