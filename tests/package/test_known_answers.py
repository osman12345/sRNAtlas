"""Runs the real tools on simulated reads whose correct counts are known."""

import json
import random
import shutil
from pathlib import Path

import numpy as np
import pandas as pd
import pysam
import pytest
import yaml

from srnatlas.cli import main
from srnatlas.core.alignment import build_bowtie_index, run_alignment
from srnatlas.core.counting import COUNTING_MODES, count_reads_from_bam
from srnatlas.core.differential import apply_global_fdr, run_pydeseq2_analysis
from srnatlas.core.isomirs import isomir_matrix, mirna_matrix
from srnatlas.core.post_align_qc import analyze_bam_basic
from srnatlas.core.trimming import run_cutadapt

pytestmark = pytest.mark.skipif(
    not all(shutil.which(t) for t in ("bowtie", "bowtie-build", "samtools", "cutadapt")),
    reason="needs bowtie, samtools and cutadapt",
)
ADAPTER = "TGGAATTCTCGGGTGCCAAGG"


def rc(seq):
    return seq[::-1].translate(str.maketrans("ACGT", "TGCA"))


def rna(rng, n):
    return "".join(rng.choice("ACGT") for _ in range(n))


def write_fasta(path, records):
    path.write_text("".join(f">{name}\n{seq}\n" for name, seq in records.items()))
    return path


def write_fastq(path, reads):
    seqs = [seq for seq, n in reads for _ in range(n)]
    path.write_text("".join(f"@r{i}\n{s}\n+\n{'I' * len(s)}\n" for i, s in enumerate(seqs)))
    return path


def align(tmp_path, reference, reads, **options):
    write_fasta(tmp_path / "ref.fa", reference)
    assert build_bowtie_index(tmp_path / "ref.fa", tmp_path / "ref", 1)["status"] == "success"
    result = run_alignment(write_fastq(tmp_path / "s.fastq", reads), tmp_path / "ref", tmp_path, threads=2, **options)
    assert result["status"] == "success", result["error"]
    return result


@pytest.fixture
def family(tmp_path):
    """300 reads shared by three identical loci, 100 unique, 50 antisense only."""
    rng = random.Random(1)
    shared, unique, antisense = (rna(rng, 21) for _ in range(3))
    reference = {"famA": shared, "famB": shared, "famC": shared, "uniq": unique, "anti": antisense}
    return reference, [(shared, 300), (unique, 100), (rc(antisense), 50)]


EXPECTED = {
    "all": {"famA": 300, "famB": 300, "famC": 300, "uniq": 100},
    "fractional": {"famA": 100, "famB": 100, "famC": 100, "uniq": 100},
    "unique_only": {"uniq": 100},
}


@pytest.mark.parametrize("strip_tags", [False, True], ids=["sRNAtlas BAM", "plain Bowtie BAM"])
@pytest.mark.parametrize("mode", list(COUNTING_MODES))
def test_counting_modes(tmp_path, family, mode, strip_tags):
    # The plain BAM is what Bowtie 1 produces by itself: no NH, no secondary flag.
    bam = align(tmp_path, *family, forward_only=not strip_tags)["bam_file"]
    if strip_tags:
        plain = str(tmp_path / "plain.bam")
        with pysam.AlignmentFile(bam) as src, pysam.AlignmentFile(plain, "wb", template=src) as out:
            for read in src:
                read.set_tag("NH", None)
                read.is_secondary = False
                out.write(read)
        bam = plain
    counts = count_reads_from_bam(Path(bam), count_mode=mode).iloc[:, 0]
    if mode == "primary_only":
        assert counts["uniq"] == 100 and counts.sum() == 400
    else:
        assert counts.round(1).to_dict() == EXPECTED[mode]


def test_alignment_stats_count_reads_not_hits(tmp_path, family):
    result = align(tmp_path, *family)
    assert result["bam_read_count"] == 400
    qc = analyze_bam_basic(result["bam_file"])
    assert (qc["total_reads"], qc["mapped_reads"], qc["multi_mapped"], qc["unique_reads"]) == (450, 400, 300, 100)
    assert qc["strand_qc"] == "PASS"


def test_qc_reports_five_prime_base_of_reverse_reads(tmp_path):
    reference = {"x": rna(random.Random(3), 60)}
    read = rc(reference["x"][20:42])
    result = align(tmp_path, reference, [(read, 10)], forward_only=False)
    qc = analyze_bam_basic(result["bam_file"])
    assert dict(qc["five_prime_nt"]) == {read[0]: 10}
    assert qc["strand_qc"].startswith("FAIL")
    assert analyze_bam_basic(result["bam_file"], stranded_reference=False)["strand_qc"].startswith("N/A")


@pytest.fixture
def mirnas():
    """Two hairpins share an identical mature miRNA (named twice), one is unique."""
    rng = random.Random(7)
    m1, m2 = "TGACAGAAGAGAGTGAGCACT", "TCGGACCAGGCTTCATTCCCC"
    hairpins = {
        "MIR1a": rna(rng, 30) + m1 + "GC" + rna(rng, 40),
        "MIR1b": rna(rng, 30) + m1 + "GC" + rna(rng, 40),
        "MIR2": rna(rng, 28) + "GA" + m2 + "GG" + rna(rng, 40),
    }
    return hairpins, {"miR1a": m1, "miR1b": m1, "miR2": m2}


def test_isomirs(tmp_path, mirnas):
    hairpins, matures = mirnas
    m1, m2 = matures["miR1a"], matures["miR2"]
    snv = m2[:10] + ("A" if m2[10] != "A" else "C") + m2[11:]
    expected = {
        ("miR1a/miR1b", "canonical", m1): 100,
        ("miR1a/miR1b", "iso_3p:+1", m1 + "G"): 40,
        ("miR2", "canonical", m2): 50,
        ("miR2", "iso_5p:+1", m2[1:]): 11,
        ("miR2", "iso_5p:-1", "A" + m2): 12,
        ("miR2", "iso_3p:-1", m2[:-1]): 13,
        ("miR2", "iso_3p:+2", m2 + "GG"): 14,
        ("miR2", "iso_add3p:1", m2 + "A"): 15,
        ("miR2", "iso_snv", snv): 16,
    }
    reads = [(key[2], n) for key, n in expected.items()] + [(rc(m2), 30)]
    result = align(tmp_path, hairpins, reads)
    table = isomir_matrix(
        {"s": result["bam_file"]}, tmp_path / "ref.fa", write_fasta(tmp_path / "mature.fa", matures))
    assert table["s"].to_dict() == expected
    assert mirna_matrix(table)["s"].to_dict() == {"miR1a/miR1b": 140, "miR2": 131}


def test_random_base_clipping(tmp_path):
    rng = random.Random(5)
    insert = rna(rng, 22)
    reads = [(rna(rng, 4) + insert + rna(rng, 4) + ADAPTER, 1) for _ in range(50)]
    reads.append((rna(rng, 50), 5))  # no adapter: insert end unknown
    out = tmp_path / "out.fastq"
    result = run_cutadapt(write_fastq(tmp_path / "in.fastq", reads), out, ADAPTER, clip_5p=4, clip_3p=4)
    assert result["status"] == "success"
    assert out.read_text().splitlines()[1::4] == [insert] * 50
    assert sorted(p.name for p in tmp_path.iterdir()) == ["in.fastq", "out.fastq"]


def test_low_quality_bases_do_not_hide_the_adapter(tmp_path):
    """Quality trimming must not leave the first adapter bases on the insert."""
    insert = "TAGCTTATCAGACTGATGTTGAC"
    read = insert + ADAPTER[:14]
    quality = "I" * (len(insert) + 2) + "#" * 12
    source, out = tmp_path / "in.fastq", tmp_path / "out.fastq"
    weak_end = insert[:-2] + "GT"
    source.write_text(f"@a\n{read}\n+\n{quality}\n" * 30
                      + f"@b\n{weak_end + ADAPTER[:14]}\n+\n{'I' * 21 + '#' * 16}\n" * 10
                      + f"@c\n{'ACGTTGCA' * 5}\n+\n{'I' * 20 + '#' * 20}\n" * 5)  # no adapter
    result = run_cutadapt(source, out, ADAPTER, quality_cutoff=20)
    assert out.read_text().splitlines()[1::4] == [insert] * 30 + [insert[:-2]] * 10
    assert (result["total_reads"], result["reads_written"], result["reads_too_long"]) == (45, 40, 5)
    assert sorted(p.name for p in tmp_path.iterdir()) == ["in.fastq", "out.fastq"]


def test_differential_expression_adjusts_for_batch():
    rng = np.random.default_rng(0)
    samples = [f"s{i}" for i in range(8)]
    metadata = pd.DataFrame({"batch": [1, 2] * 4, "condition": ["b"] * 4 + ["a"] * 4}, index=samples)
    mean = rng.uniform(200, 2000, size=(300, 1)).repeat(8, axis=1)
    mean[:20, :4] *= 4             # true effect, b over a
    mean[100:200, 1::2] *= 3       # batch effect only
    counts = pd.DataFrame(rng.negative_binomial(20, 20 / (20 + mean)), columns=samples,
                          index=[f"f{i}" for i in range(300)])
    result = run_pydeseq2_analysis(counts, metadata, "~batch + condition")
    assert result["status"] == "success", result["error"]
    table = apply_global_fdr(result["results"])["b_vs_a"]
    assert (table.padj[:20] < 0.05).all() and table.log2FoldChange[:20].mean() == pytest.approx(2, abs=0.3)
    assert (table.padj[20:] < 0.05).mean() < 0.03
    assert table.global_padj.notna().sum() == table.pvalue.notna().sum()


def test_whole_workflow(tmp_path, mirnas):
    """FASTQ files with adapters in, correct counts and DE table out."""
    pytest.importorskip("snakemake")
    hairpins, matures = mirnas
    rng = random.Random(11)
    for i in range(3, 40):
        matures[f"miR{i}"] = rna(rng, 21)
        hairpins[f"MIR{i}"] = rna(rng, 30) + matures[f"miR{i}"] + rna(rng, 40)
    write_fasta(tmp_path / "hairpin.fa", {k: v.replace("T", "U") for k, v in hairpins.items()})
    write_fasta(tmp_path / "mature.fa", {k: v.replace("T", "U") for k, v in matures.items()})

    truth, rows = {}, ["sample,fastq,group"]
    base = {name: rng.randint(60, 200) for name in matures if name != "miR1b"}
    for sample, group in [("c1", "ctrl"), ("c2", "ctrl"), ("c3", "ctrl"), ("t1", "trt"), ("t2", "trt"), ("t3", "trt")]:
        truth[sample] = {
            name: round(n * rng.uniform(0.9, 1.1) * (5 if group == "trt" and name == "miR2" else 1))
            for name, n in base.items()
        }
        write_fastq(tmp_path / f"{sample}.fastq", [(matures[m] + ADAPTER, n) for m, n in truth[sample].items()])
        rows.append(f"{sample},{sample}.fastq,{group}")
    (tmp_path / "samples.csv").write_text("\n".join(rows) + "\n")
    config = tmp_path / "config.yaml"
    config.write_text(yaml.safe_dump({
        "samples": "samples.csv", "outdir": "my results",
        "reference": {"hairpin": "hairpin.fa", "mature": "mature.fa"},
        "de": {"condition": "group", "reference": "ctrl", "test": "trt"},
    }))

    assert main(["run", str(config), "--cores", "4"]) == 0

    out = tmp_path / "my results"
    counts = pd.read_csv(out / "counts/counts.csv", index_col=0)
    expected = pd.DataFrame(truth).rename(index={"miR1a": "miR1a/miR1b"})
    pd.testing.assert_frame_equal(
        counts.sort_index(), expected.sort_index(), check_dtype=False, check_names=False)
    de = pd.read_csv(out / "de/differential_expression.csv", index_col=0)
    assert list(de.index[de.padj < 0.05]) == ["miR2"] and de.log2FoldChange["miR2"] > 1.5
    assert json.loads((out / "provenance.json").read_text())["versions"]["bowtie"]


def test_config_errors_are_readable(tmp_path, capsys):
    config = tmp_path / "config.yaml"
    config.write_text("samples: s.csv\noutdir: out\nreference: {fasta: missing.fa}\n")
    assert main(["run", str(config)]) == 1
    assert "Reference not found" in capsys.readouterr().err
