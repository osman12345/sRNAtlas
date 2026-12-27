"""Reference sets and the assignment of reads to RNA types."""

import json
import random
import shutil

import pandas as pd
import pytest
import yaml

from srnatlas.cli import main
from srnatlas.core import reference_sets
from srnatlas.core.composition import HAIRPIN_REST, UNASSIGNED, align_by_priority, rna_composition
from srnatlas.core.isomirs import isomir_matrix, locate_matures, mirna_matrix
from srnatlas.core.reference_sets import (
    _ensembl_type, _type_unnamed_copies, build_reference_set, supported_species,
)
from tests.package.test_known_answers import ADAPTER, rc, rna, write_fasta, write_fastq

pytestmark = pytest.mark.skipif(
    not all(shutil.which(t) for t in ("bowtie", "bowtie-build", "samtools")), reason="needs bowtie and samtools")


def change(seq, i):
    return seq[:i] + ("A" if seq[i] != "A" else "C") + seq[i + 1:]


@pytest.fixture
def world(tmp_path):
    """miR1 also lies inside a snoRNA; a tRNA differs from miR2 by one base."""
    rng = random.Random(11)
    m1, m2 = rna(rng, 22), rna(rng, 22)
    hairpins = {"mir-1": rna(rng, 20) + m1 + rna(rng, 40), "mir-2": rna(rng, 20) + m2 + rna(rng, 40)}
    other = {
        "snoRNA|S1": rna(rng, 30) + m1 + rna(rng, 30),
        "tRNA|T1": rna(rng, 30) + change(m2, 10) + rna(rng, 24),
        "tRNA|T2": rna(rng, 76), "rRNA|R1": rna(rng, 300),
    }
    reads = {
        "miR1": (m1, 100),                                      # exact in both: miRNA
        "miR2": (m2, 50),
        "miR2 variant": (change(m2, 4), 7),                     # one mismatch: isomiR
        "looks like miR2": (change(m2, 10), 40),                # exact tRNA: not miR2
        "tRNA variant": (change(other["tRNA|T2"][:30], 9), 5),
        "rRNA": (other["rRNA|R1"][100:125], 200),
        "loop": (hairpins["mir-1"][45:65], 9),
        "foreign": (rna(rng, 25), 30),
        "antisense": (rc(m2), 3),
    }
    files = {
        "hairpin": write_fasta(tmp_path / "h.fa", hairpins),
        "mature": write_fasta(tmp_path / "m.fa", {"miR-1": m1, "miR-2": m2}),
        "other": write_fasta(tmp_path / "o.fa", other),
    }
    return files, list(reads.values())


EXPECTED = {"miRNA": 157, HAIRPIN_REST: 9, "rRNA": 200, "tRNA": 45, UNASSIGNED: 33}


def test_every_read_gets_one_type(tmp_path, world):
    files, reads = world
    made = build_reference_set("toy", tmp_path / "sets", **files, threads=1)
    result = align_by_priority(
        write_fastq(tmp_path / "s.fastq", reads), made.path / "hairpin", made.path / "other_rna", tmp_path, threads=2)
    assert result["status"] == "success", result["error"]
    assert (result["stats"]["total_reads"], result["stats"]["not_aligned"]) == (444, 33)
    bams = {"s": result["bam_file"]}
    counts = mirna_matrix(isomir_matrix(bams, made.hairpin, made.mature))
    assert counts["s"].to_dict() == {"miR-1": 100, "miR-2": 57}
    assert rna_composition(bams, counts)["s"].to_dict() == EXPECTED
    assert not list(tmp_path.glob(".s-*"))


def test_all_reads_aligned_in_the_first_pass(tmp_path, world):
    files, reads = world
    made = build_reference_set("toy", tmp_path / "sets", **files, threads=1)
    result = align_by_priority(
        write_fastq(tmp_path / "s.fastq", reads[:2]), made.path / "hairpin", made.path / "other_rna", tmp_path)
    assert result["status"] == "success", result["error"]
    assert result["unaligned_file"] is None and result["stats"]["alignment_rate"] == 100


@pytest.mark.skipif(not all(shutil.which(t) for t in ("cutadapt", "snakemake")), reason="needs cutadapt and snakemake")
def test_command_line_and_workflow(tmp_path, world, capsys):
    files, reads = world
    arguments = [a for kind, path in files.items() for a in (f"--{kind}", str(path))]
    assert main(["reference", "toy", "--outdir", str(tmp_path / "sets"), *arguments]) == 0
    assert main(["reference", "toy", "--outdir", str(tmp_path / "sets"), *arguments]) == 1  # never overwritten
    assert "already exists" in capsys.readouterr().err
    write_fastq(tmp_path / "a.fastq", [(seq + ADAPTER, n) for seq, n in reads])
    (tmp_path / "samples.csv").write_text("sample,fastq\na,a.fastq\n")
    config = tmp_path / "config.yaml"
    config.write_text(yaml.safe_dump(
        {"samples": "samples.csv", "outdir": "out", "reference": {"set": "sets/toy"}}))
    assert main(["run", str(config), "--cores", "2"]) == 0
    types = pd.read_csv(tmp_path / "out/counts/rna_types.csv", index_col=0)["a"]
    assert types.to_dict() == EXPECTED
    provenance = json.loads((tmp_path / "out/provenance.json").read_text())
    assert len(provenance["config"]["reference_info"]["sources"]) == 3


@pytest.mark.parametrize("code", list(supported_species()))
def test_bundled_mirbase(tmp_path, code):
    files, _, release = reference_sets._mirbase(code)
    for kind, content in files.items():
        (tmp_path / kind).write_bytes(content)
    loci = locate_matures(tmp_path / "hairpin", tmp_path / "mature")
    assert release == "23.1"
    assert all(loci.values())  # every hairpin has at least one mature miRNA
    named = {n for found in loci.values() for m in found for n in m.name.split("/")}
    assert len(named) == files["mature"].count(b">")


def test_failed_download_leaves_nothing(tmp_path, monkeypatch):
    def fail(*_, **__):
        raise ValueError("offline")
    monkeypatch.setattr(reference_sets, "_download", fail)
    with pytest.raises(ValueError, match="offline"):
        build_reference_set("dre", tmp_path)
    assert not list(tmp_path.iterdir())


@pytest.mark.parametrize("description, expected", [
    ("x gene_biotype:snoRNA transcript_biotype:snoRNA", "snoRNA"),
    ("x gene_biotype:misc_RNA gene_symbol:RNY1 description:RNA, Ro60-associated Y1", "Y_RNA"),
    ("x gene_biotype:misc_RNA gene_symbol:Rny3", "Y_RNA"),
    ("x gene_biotype:misc_RNA gene_symbol:RN7SL2", "7SL_RNA"),
    ("x gene_biotype:lncRNA gene_symbol:XIST", None),
    ("x gene_biotype:miRNA gene_symbol:MIR21", None),
])
def test_ensembl_types(description, expected):
    assert _ensembl_type(description) == expected


def test_unnamed_copies_get_the_type_of_the_named_gene():
    rng = random.Random(3)
    named, unrelated = rna(rng, 100), rna(rng, 100)
    typed = _type_unnamed_copies({
        "7SK_RNA|a": named, "misc_RNA|copy": named[20:70] + rna(rng, 20), "misc_RNA|b": unrelated})
    assert list(typed) == ["7SK_RNA|a", "7SK_RNA|copy", "misc_RNA|b"]
