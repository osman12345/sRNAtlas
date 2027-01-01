"""UMIs with the real Cutadapt, on reads whose number of molecules is known."""

import random
import shutil

import pandas as pd
import pytest
import yaml

from srnatlas.cli import main
from srnatlas.config import ConfigError, load_config
from srnatlas.core import umis
from srnatlas.core.trimming import run_cutadapt

pytestmark = pytest.mark.skipif(not shutil.which("cutadapt"), reason="needs cutadapt")
ADAPTER = "AACTGTAGGCACCATCAAT"
ILLUMINA = "AGATCGGAAGAGCACACGTC"


def rna(rng, n):
    return "".join(rng.choice("ACGT") for _ in range(n))


def read(insert, umi, position):
    return {umis.AFTER_ADAPTER: insert + ADAPTER + umi + ILLUMINA, umis.START: umi + insert + ADAPTER + ILLUMINA,
            umis.BEFORE_ADAPTER: insert + umi + ADAPTER + ILLUMINA}[position]


def write(path, sequences):
    path.write_text("".join(f"@r{i} 1:N:0\n{s}\n+\n{'I' * len(s)}\n" for i, s in enumerate(sequences)))
    return path


def inserts(path):
    return pd.Series(path.read_text().splitlines()[1::4]).value_counts().to_dict()


@pytest.mark.parametrize("quality", [0, 20])
@pytest.mark.parametrize("position", list(umis.POSITIONS))
def test_molecules_are_counted_once(tmp_path, position, quality):
    rng = random.Random(1)
    a, b = rna(rng, 22), rna(rng, 21)
    pool = list({rna(rng, 12) for _ in range(300)})
    reads = [read(a, u, position) for u in pool[:200] for _ in range(rng.randint(1, 5))]
    reads += [read(a[:-1], u, position) for u in pool[:30]]  # an isomiR with the same UMIs is another molecule
    reads += [read(b, u, position) for u in pool[:50]]
    reads += [read(b, "N" + pool[0][1:], position)] * 3      # unreadable UMI
    rng.shuffle(reads)
    out = tmp_path / "out.fastq"
    result = run_cutadapt(write(tmp_path / "in.fastq", reads), out, ADAPTER, quality_cutoff=quality, umi=position)
    assert result["status"] == "success", result["error"]
    assert inserts(out) == {a: 200, a[:-1]: 30, b: 50}
    assert (result["total_reads"], result["umi_reads"]) == (len(reads), len(reads))
    assert (result["reads_written"], result["umi_unreadable"], result["umi_warning"]) == (280, 3, "")
    assert result["duplicate_rate"] == pytest.approx(100 * (len(reads) - 283) / (len(reads) - 3))
    assert sorted(p.name for p in tmp_path.iterdir()) == ["in.fastq", "out.fastq"]


def test_random_bases_next_to_the_adapters(tmp_path):
    """Random bases that differ between PCR-independent molecules are removed after the UMI is read."""
    rng = random.Random(2)
    insert, umi = rna(rng, 22), rna(rng, 12)
    reads = [read(rna(rng, 4) + insert + rna(rng, 4), u, umis.AFTER_ADAPTER) for u in (umi, umi, rna(rng, 12))]
    out = tmp_path / "out.fastq"
    result = run_cutadapt(write(tmp_path / "in.fastq", reads), out, ADAPTER, umi=umis.AFTER_ADAPTER, clip_5p=4, clip_3p=4)
    assert inserts(out) == {insert: 2} and result["reads_written"] == 2


def test_reads_without_a_whole_umi(tmp_path):
    rng = random.Random(3)
    whole = [read(rna(rng, 22), rna(rng, 12), umis.AFTER_ADAPTER) for _ in range(20)]
    source, out = tmp_path / "in.fastq", tmp_path / "out.fastq"
    short = [s[:50] for s in whole]  # the UMI needs 53 nt
    result = run_cutadapt(write(source, short), out, ADAPTER, umi=umis.AFTER_ADAPTER)
    assert result["status"] == "error" and "long enough" in result["error"]
    result = run_cutadapt(write(source, short + whole[:5]), out, ADAPTER, umi=umis.AFTER_ADAPTER)
    assert result["reads_written"] == 5 and "Only 20% of the reads" in result["umi_warning"]


def test_wrong_length_is_noticed(tmp_path):
    rng = random.Random(4)
    reads = [read(rna(rng, 22), rna(rng, 12), umis.AFTER_ADAPTER) for _ in range(1500)]
    result = run_cutadapt(
        write(tmp_path / "in.fastq", reads), tmp_path / "out.fastq", ADAPTER, umi=umis.AFTER_ADAPTER, umi_length=14)
    assert result["umi_warning"].startswith("Position 13, 14 of the UMI")


def test_expected_loss_with_short_umis(tmp_path):
    """4,000 molecules of one miRNA with 6 nt UMIs: many get a UMI that is already in use."""
    rng = random.Random(5)
    insert = rna(rng, 22)
    reads = [read(insert, rna(rng, 6), umis.START) for _ in range(4000)]
    result = run_cutadapt(
        write(tmp_path / "in.fastq", reads), tmp_path / "out.fastq", ADAPTER, umi=umis.START, umi_length=6)
    lost = 100 * (1 - result["reads_written"] / 4000)
    assert lost > 30 and result["umi_lost"] == pytest.approx(lost, abs=2)
    assert insert in result["umi_warning"]
    assert umis.lost_molecules(0, 6) == 0 and umis.lost_molecules(4 ** 6, 6) == 1
    assert umis.lost_molecules(84_000, 12) < 0.003


@pytest.mark.parametrize("wrong", [
    {"umi": "end"}, {"umi": "start", "umi_length": 2}, {"umi": "before_adapter", "clip_3p": 4}])
def test_impossible_settings(tmp_path, wrong):
    (tmp_path / "samples.csv").write_text("sample,fastq\na,a.fastq\n")
    for name in ("a.fastq", "ref.fa"):
        (tmp_path / name).write_text("")
    (tmp_path / "config.yaml").write_text(yaml.safe_dump(
        {"samples": "samples.csv", "outdir": "out", "reference": {"fasta": "ref.fa"}, "trimming": wrong}))
    with pytest.raises(ConfigError, match="UMI|umi"):
        load_config(tmp_path / "config.yaml")
    assert run_cutadapt(tmp_path / "a.fastq", tmp_path / "o.fastq", ADAPTER, **wrong)["status"] == "error"


@pytest.mark.skipif(not all(shutil.which(t) for t in ("bowtie", "samtools", "snakemake")),
                    reason="needs bowtie, samtools and snakemake")
def test_workflow_counts_molecules(tmp_path):
    rng = random.Random(6)
    first, second = rna(rng, 22), rna(rng, 22)
    (tmp_path / "ref.fa").write_text(f">first\n{first}\n>second\n{second}\n")
    reads = [read(first, u, umis.AFTER_ADAPTER) for u in {rna(rng, 12) for _ in range(40)} for _ in range(9)]
    reads += [read(second, u, umis.AFTER_ADAPTER) for u in {rna(rng, 12) for _ in range(70)}]
    write(tmp_path / "a.fastq", reads)
    (tmp_path / "samples.csv").write_text("sample,fastq\na,a.fastq\n")
    (tmp_path / "config.yaml").write_text(yaml.safe_dump({
        "samples": "samples.csv", "outdir": "out", "reference": {"fasta": "ref.fa"},
        "trimming": {"adapter": ADAPTER, "umi": "after_adapter"}}))
    assert main(["run", str(tmp_path / "config.yaml"), "--cores", "4"]) == 0
    assert pd.read_csv(tmp_path / "out/counts/counts.csv", index_col=0)["a"].to_dict() == {"first": 40, "second": 70}
