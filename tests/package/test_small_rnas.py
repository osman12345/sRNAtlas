"""Counts of tRNA fragments and piRNAs."""

import hashlib
import json
import random
import shutil

import pandas as pd
import pytest
import yaml

from srnatlas.cli import main
from srnatlas.config import ConfigError, load_config
from srnatlas.core import reference_sets
from srnatlas.core.composition import UNASSIGNED, align_by_priority, rna_composition
from srnatlas.core.isomirs import isomir_matrix, mirna_matrix
from srnatlas.core.methods import methods_markdown, write_methods
from srnatlas.core.pirnas import LIKELY, UNCLEAR, UNLIKELY, has_pirnas, pirna_check, pirna_matrix
from srnatlas.core.reference_release import MT_TRNAS, _mt_trna_names
from srnatlas.core.reference_sets import (
    add_pirnas, build_reference_set, load_reference_set, outdated, update_reference_set,
)
from srnatlas.core.trna_fragments import TRNASpace, fragment_matrix, group_matrix, parse_trna, single_matrix
from srnatlas.results import load_results, methods_log
from tests.package.test_known_answers import ADAPTER, rna, write_fasta, write_fastq

needs_tools = pytest.mark.skipif(
    not all(shutil.which(t) for t in ("bowtie", "bowtie-build", "samtools")), reason="needs bowtie and samtools")

# Human tRNAs as in GtRNAdb, with CCA. The anticodon of Gly-GCC is at index 32.
GLY = "GCATTGGTGGTTCAGTGGTAGAATTCTCGCCTGCCACGCGGGAGGCCCGGGTTCGATTCCCGGCCAATGCACCA"
HIS = "GGCCGTGATCGTATAGTGGTTAGTACTCTGCGTTGTGGCCGCAGCAACCTCGGTTCGAATCCGAGTCACGGCACCA"  # with G-1


@pytest.fixture
def space(tmp_path):
    return TRNASpace(write_fasta(tmp_path / "o.fa", {
        "tRNA|tRNA-Gly-GCC-1-1_URS1_9606": GLY, "tRNA|TRH-GTG1-1_URS2_9606_G-1": HIS,
        "tRNA|TRG-CCC1-1_URS3_9606": GLY[:32] + "CCC" + GLY[35:],
        "snoRNA|S": "ACGT" * 5 + GLY[40:62] + "TTTT", "tRNA|tRX-Ala-NNN-1-1_URS4_9606": "ACGTTGCA" * 9}))


@pytest.mark.parametrize("name, label", [
    ("tRNA-Gly-GCC-2-1,_tRNA-Gly-GCC-2-2_URS1_9606", "Gly-GCC"), ("TRX-CAT1-1_URS1_9606", "iMet-CAT"),
    ("tRNA-iMet-CAT-1-1", "iMet-CAT"), ("TRU-TCA1-1", "SeC-TCA"), ("mt-Phe-GAA_ENST1", "mt-Phe-GAA"), ("Ala-AGC-1", "Ala-AGC"),
    ("tRX-Ala-NNN-1-1", ""), ("tRNA-Und-NNN-1-1", ""), ("ENST00000387314.1", ""), ("TRAF6", ""),
])
def test_trna_names(name, label):
    assert parse_trna(name) == label


@pytest.mark.parametrize("trna, start, end, expected", [
    (GLY, 0, 32, ("5'-half", 1, 32)), (GLY, 0, 31, ("5'-half", 1, 31)), (GLY, 0, 30, ("5'-tRF", 1, 30)),
    (GLY, 0, 34, ("5'-half", 1, 34)), (GLY, 0, 35, ("5'-tRF", 1, 35)), (GLY, 1, 32, ("i-tRF", 2, 32)),
    (GLY, 34, 74, ("3'-half", 35, 74)), (GLY, 31, 72, ("3'-half", 32, 72)), (GLY, 35, 74, ("3'-tRF", 36, 74)),
    (GLY, 55, 74, ("3'-tRF", 56, 74)), (GLY, 50, 71, ("i-tRF", 51, 71)),
    (HIS, 0, 34, ("5'-half", -1, 33)), (HIS, 1, 34, ("5'-half", 1, 33)), (HIS, 2, 34, ("i-tRF", 2, 33)),
])
def test_types_follow_mintmap(space, trna, start, end, expected):
    _, kind, _, first, last, _ = space.describe(trna[start:end])
    assert (kind, first, last) == expected


def test_shared_and_foreign_sequences(space):
    assert space.describe(GLY[:32])[0] == "Gly-CCC/Gly-GCC" and space.describe(GLY[:34])[0] == "Gly-GCC"
    assert space.describe(GLY[41:60])[-1] == "snoRNA" and space.describe(GLY[:25])[-1] == ""
    for other in (GLY[:15], GLY[:20] + "A" + GLY[21:30], "ACGTTGCA" * 3, GLY[60:] + "A"):
        assert space.describe(other) is None


def test_every_part_of_many_trnas_is_found(tmp_path):
    """The index gives the same as a plain search."""
    rng = random.Random(1)
    trnas = {}
    for i in range(40):
        seq = GLY[:10] + rna(rng, 22) + "T" + GLY[33:45] + rna(rng, 20) + "CCA"
        trnas[f"tRNA-Gly-{seq[33:36]}-{i}-1"] = seq
    space = TRNASpace(write_fasta(tmp_path / "o.fa", {f"tRNA|{n}": s for n, s in trnas.items()}))
    for _ in range(500):
        seq = rng.choice(list(trnas.values()))
        start, n = rng.randrange(40), rng.randrange(16, 28)
        part = seq[start:start + n] if rng.random() < .8 else rna(rng, n)
        found = sorted(t.sequence for t, _ in space.find(part))
        assert found == sorted(s for s in trnas.values() if part in s)


def test_mitochondrial_serine_trna_without_d_arm(tmp_path):
    """Its anticodon is far from position 34"""
    ser = "GAGAAAGCTCACAAGAACTGCTAACTCATGCCCCCATGTCTAACAACATGGCTTTCTCACCA"
    space = TRNASpace(write_fasta(tmp_path / "o.fa", {"Mt_tRNA|mt-Ser-GCT_E1": ser}))
    label, kind, _, start, end, _ = space.describe(ser[:20])
    assert (label, kind, start, end) == ("mt-Ser-GCT", "5'-half", 1, 20)


def test_mitochondrial_trnas_are_named_by_their_order():
    from Bio.Seq import Seq
    from Bio.SeqRecord import SeqRecord

    records = [SeqRecord(Seq("A" * 30 + name[-3:] + "A" * 30), f"E{i}", description=f"E{i} chromosome:X:MT:{100 * i + 1}:9:1")
               for i, name in enumerate(MT_TRNAS)]
    names = _mt_trna_names(reversed(records))
    assert names["E0"] == "mt-Phe-GAA" and names["E21"] == "mt-Pro-TGG"
    assert _mt_trna_names(records[1:]) == {}
    records[3], records[4] = (SeqRecord(r.seq, r.id, description=o.description) for r, o in zip(records[3:5], records[4:2:-1]))
    assert _mt_trna_names(records) == {}  # another order


@pytest.fixture
def world(tmp_path):
    rng = random.Random(21)
    mirna = rna(rng, 22)
    rrna = rna(rng, 300)
    long_, overlapping, other = "T" + rna(rng, 29), None, "T" + rna(rng, 27)
    overlapping = long_[:27]
    files = {
        "hairpin": write_fasta(tmp_path / "h.fa", {"mir-1": rna(rng, 20) + mirna + rna(rng, 30)}),
        "mature": write_fasta(tmp_path / "m.fa", {"miR-1": mirna}),
        "other": write_fasta(tmp_path / "o.fa", {"tRNA|tRNA-Gly-GCC-1-1": GLY, "rRNA|R": rrna}),
        "pirna": write_fasta(tmp_path / "p.fa", {
            "piR-long": long_, "piR-short": overlapping, "piR-2": other, "gb|piR-rRNA": rrna[50:80],
            "piR-tRNA": "A" + GLY[1:30], "tiny": rna(rng, 20)}),
    }
    reads = [
        (mirna, 50), (rrna[50:80], 40), (GLY[:32], 30), (GLY[:28] + "A" + GLY[29:32], 6),  # one mismatch: still a tRNA
        (long_, 12), (long_[:28], 7), (long_[:27], 5), (long_[1:28], 3), (other, 9),
        (other[:10] + ("A" if other[10] != "A" else "C") + other[11:], 4),  # mismatch: no piRNA
        (other[:22], 8), ("A" + rna(rng, 34), 2),  # too short and too long
    ]
    return files, reads


@needs_tools
def test_pirnas_come_last(tmp_path, world):
    files, reads = world
    made = build_reference_set("toy", tmp_path / "sets", **files, threads=1)
    assert made.info["sequences"]["piRNA"] == 3 and made.info["pirnas_left_out"] == 2
    fastq = write_fastq(tmp_path / "s.fastq", reads)
    result = align_by_priority(fastq, made.path / "hairpin", made.path / "other_rna", tmp_path / "with", threads=2,
                               pirna_index=made.path / "pirna")
    assert result["status"] == "success", result["error"]
    bams = {"s": result["bam_file"]}
    counts = mirna_matrix(isomir_matrix(bams, made.hairpin, made.mature))
    types = rna_composition(bams, counts)["s"]
    assert types["piRNA"] == 36 and types["tRNA"] == 36 and types["rRNA"] == 40 and types[UNASSIGNED] == 14
    assert types.sum() == result["stats"]["total_reads"] == 176 and result["stats"]["not_aligned"] == 14
    left = (tmp_path / "with" / "s_unaligned.fq").read_text().splitlines()[1::4]
    assert sorted(left) == sorted(s for s, n in reads[9:] for _ in range(n))
    assert pirna_matrix(bams)["s"].to_dict() == {"piR-long": 22, "piR-short": 5, "piR-2": 9}
    assert has_pirnas(bams["s"]) and pirna_check(bams).loc["s", "result"] == UNCLEAR

    plain = align_by_priority(fastq, made.path / "hairpin", made.path / "other_rna", tmp_path / "without")
    assert plain["stats"]["not_aligned"] == 50 and not has_pirnas(plain["bam_file"])
    fragments = fragment_matrix({"s": plain["bam_file"], "t": bams["s"]}, made.other)
    assert fragments.index.tolist() == [("Gly-GCC", "5'-half", GLY[:32], 1, 32, "")]
    assert fragments.iloc[0].tolist() == [30, 30]
    assert group_matrix(fragments).index.tolist() == ["Gly-GCC 5'-half"]
    assert single_matrix(fragments).index.tolist() == [f"Gly-GCC 5'-half {GLY[:32]}"]


@needs_tools
@pytest.mark.parametrize("first, repeated, expected", [("T", 1, LIKELY), ("ACGT", 1, UNLIKELY), ("ACGT", 3000, UNLIKELY)])
def test_signs_of_pirnas(tmp_path, world, first, repeated, expected):
    """One frequent sequence does not make a sample look like testis."""
    files, _ = world
    rng = random.Random(9)
    made = build_reference_set("toy", tmp_path / "sets", **files, threads=1)
    reads = [(rng.choice(first) + rna(rng, rng.randint(25, 30)), 1) for _ in range(600)] + [("T" + rna(rng, 28), repeated)]
    result = align_by_priority(write_fastq(tmp_path / "s.fastq", reads), made.path / "hairpin", made.path / "other_rna",
                               tmp_path, pirna_index=made.path / "pirna")
    check = pirna_check({"s": result["bam_file"]}).loc["s"]
    assert check["result"] == expected and check["sequences_checked"] == 601
    assert check["unexplained_reads"] == 600 + repeated


@needs_tools
def test_no_fragments_and_no_candidates(tmp_path, world):
    files, reads = world
    made = build_reference_set("toy", tmp_path / "sets", **files, threads=1)
    short = [("ACGTACGTTTGACCATGAAC", 3), reads[0]]
    result = align_by_priority(write_fastq(tmp_path / "s.fastq", short), made.path / "hairpin", made.path / "other_rna",
                               tmp_path, pirna_index=made.path / "pirna")
    assert result["status"] == "success" and result["stats"]["not_aligned"] == 3
    bams = {"s": result["bam_file"]}
    fragments = fragment_matrix(bams, made.other)
    assert fragments.empty and group_matrix(fragments).empty and pirna_matrix(bams).empty
    assert pirna_check(bams).loc["s", "result"] == UNCLEAR


@needs_tools
def test_pirnas_are_added_to_a_set(tmp_path, world, monkeypatch, capsys):
    files, _ = world
    plain = {k: v for k, v in files.items() if k != "pirna"}
    made = build_reference_set("toy", tmp_path, **plain, threads=1)
    before = sorted(p.name for p in made.path.iterdir())
    with pytest.raises(ValueError, match="no piRNA collection"):
        add_pirnas(made.path)
    with pytest.raises(ValueError, match="No piRNA of at least"):
        add_pirnas(made.path, write_fasta(tmp_path / "short.fa", {"a": "ACGTACGTACGT"}))
    assert sorted(p.name for p in made.path.iterdir()) == before  # nothing is left behind

    assert main(["reference", "toy", "--outdir", str(tmp_path), "--pirna", str(files["pirna"])]) == 0
    assert "pirna: true" in capsys.readouterr().out
    assert load_reference_set(made.path).info["sequences"]["piRNA"] == 3
    assert main(["reference", "toy", "--outdir", str(tmp_path), "--pirna", str(files["pirna"])]) == 1

    # From piRBase, by species
    info = json.loads((made.path / "reference.json").read_text())
    for file in made.path.glob("pirna*"):
        file.unlink()
    (made.path / "reference.json").write_text(json.dumps({**info, "code": "hsa", "taxid": 9606}))
    downloaded = (">URS1_9606 Homo sapiens piRNA piR-hsa-1\nUGCAUUAGCAUUCGAUUAGCAUUAGG\n"
                  ">URS2_10090 Mus musculus piRNA piR-mmu-1\nUGCAUUAGCAUUCGAUUAGCAUUAGG\n")
    monkeypatch.setattr(reference_sets, "_download", lambda url, sha256: downloaded.encode())
    assert ">piRNA|piR-hsa-1_URS1_9606\nTGCAT" in add_pirnas(made.path).pirna.read_text()


@needs_tools
def test_old_sets_are_updated(tmp_path, world, monkeypatch):
    files, _ = world
    plain = {k: v for k, v in files.items() if k != "pirna"}
    made = build_reference_set("toy", tmp_path, **plain, threads=1)
    assert not outdated(made)
    with pytest.raises(ValueError, match="your own files"):
        update_reference_set(made.path)
    info = {k: v for k, v in made.info.items() if k != "release"}
    (made.path / "reference.json").write_text(json.dumps({**info, "code": "dre", "taxid": 7955, "sources": []}))
    made.path.rename(tmp_path / "dre")
    assert outdated(load_reference_set(tmp_path / "dre"))

    with monkeypatch.context() as broken:
        broken.setattr(reference_sets, "build_bowtie_index", lambda *_: {"status": "error", "error": "no space"})
        with pytest.raises(RuntimeError, match="no space"):
            update_reference_set(tmp_path / "dre")
    assert outdated(load_reference_set(tmp_path / "dre"))  # the old one is still there
    assert not outdated(update_reference_set(tmp_path / "dre", threads=1))
    assert sorted(p.name for p in tmp_path.iterdir() if p.is_dir()) == ["dre"]


def test_interrupted_downloads_are_repeated(monkeypatch):
    import requests

    class Answer:
        content = b">a\nACGT\n"
        raise_for_status = staticmethod(lambda: None)

    answers = [requests.exceptions.ChunkedEncodingError("cut"), requests.ConnectionError("no"), Answer]

    addresses = []

    def get(url, **_):
        addresses.append(url)
        answer = answers.pop(0)
        if isinstance(answer, Exception):
            raise answer
        return answer
    monkeypatch.setattr(requests, "get", get)
    monkeypatch.setattr(reference_sets.time, "sleep", lambda s: None)
    assert reference_sets._download("https://x") == b">a\nACGT\n"
    assert addresses == ["https://x"] * 3

    # With a known checksum, the last attempt is without encryption
    good = hashlib.sha256(Answer.content).hexdigest()
    answers += [requests.ConnectionError("no"), requests.ConnectionError("no"), Answer, Answer]
    assert reference_sets._download("https://x", good) == Answer.content and addresses[3:] == ["https://x"] * 2 + ["http://x"]
    with pytest.raises(ValueError, match="not the expected one"):
        reference_sets._download("https://x", "0" * 64)


@needs_tools
@pytest.mark.skipif(not all(shutil.which(t) for t in ("cutadapt", "snakemake")), reason="needs cutadapt and snakemake")
def test_workflow_and_methods(tmp_path, world):
    files, reads = world
    made = build_reference_set("toy", tmp_path, **files, threads=1)
    write_fastq(tmp_path / "a.fastq", [(seq + ADAPTER, n) for seq, n in reads])
    (tmp_path / "samples.csv").write_text("sample,fastq\na,a.fastq\n")
    config = tmp_path / "config.yaml"
    settings = {"samples": "samples.csv", "outdir": "out", "reference": {"set": "toy", "pirna": True}}
    config.write_text(yaml.safe_dump(settings))
    assert main(["run", str(config), "--cores", "4"]) == 0
    results = load_results(tmp_path / "out", tmp_path / "samples.csv")
    assert results.trna_fragments.index.tolist() == [("Gly-GCC", "5'-half", GLY[:32], 1, 32, "")]
    assert results.pirnas["a"].to_dict() == {"piR-long": 22, "piR-short": 5, "piR-2": 9}
    assert results.pirna_check.loc["a", "result"] == UNCLEAR
    assert pd.read_csv(tmp_path / "out/counts/trna_groups.csv", index_col=0)["a"].to_dict() == {"Gly-GCC 5'-half": 30}
    text = methods_markdown(write_methods(methods_log(results)))
    for part in ("compared with 3 piRNAs", "2 annotated piRNAs were left out", "1 fragment, 30 reads", "3 piRNAs, 36 reads",
                 "MINTmap", "srep41184", "s42003-017-0001-7", "0 of 1 sample"):
        assert part in text, part

    config.write_text(yaml.safe_dump({**settings, "reference": {"set": "toy"}, "outdir": "plain"}))
    assert "pirna" not in load_config(config)["reference"]
    for file in made.path.glob("pirna*"):
        file.unlink()
    for reference, message in (({"set": "toy", "pirna": True}, "has no piRNAs. Add them"), ({"set": "toy", "pirna": "p.fa"}, "true or false"),
                               ({"hairpin": "h.fa", "mature": "m.fa", "pirna": "p.fa"}, "pirna after other")):
        config.write_text(yaml.safe_dump({**settings, "reference": reference}))
        with pytest.raises(ConfigError, match=message):
            load_config(config)
