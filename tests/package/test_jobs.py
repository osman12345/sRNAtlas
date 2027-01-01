"""Jobs of the Batch page: the real worker and workflow on simulated reads."""

import os
import random
import shutil
import signal
import subprocess
import sys
import time

import pandas as pd
import pytest

from srnatlas import jobs
from srnatlas.config import ConfigError
from srnatlas.core.methods import write_methods
from srnatlas.results import load_results, methods_log

pytest.importorskip("snakemake")
pytestmark = pytest.mark.skipif(
    not all(shutil.which(t) for t in ("bowtie", "bowtie-build", "samtools", "cutadapt")),
    reason="needs bowtie, samtools and cutadapt")
ADAPTER = "TGGAATTCTCGGGTGCCAAGG"
COMPARE = {"condition": "group", "reference": "a", "test": "b", "design": "~group"}


@pytest.fixture
def study(tmp_path):
    """Two groups of two samples. miR-0 is four times higher in b."""
    rng = random.Random(3)
    mirnas = ["".join(rng.choice("ACGT") for _ in range(22)) for _ in range(30)]
    flanks = [["".join(rng.choice("ACGT") for _ in range(25)) for _ in range(2)] for _ in mirnas]
    (tmp_path / "hairpin.fa").write_text("".join(f">mir-{i}\n{a}{m}{b}\n" for i, (m, (a, b)) in enumerate(zip(mirnas, flanks))))
    (tmp_path / "mature.fa").write_text("".join(f">miR-{i}\n{m}\n" for i, m in enumerate(mirnas)))
    (tmp_path / "reads").mkdir()
    rows = []
    for sample, group in (("a1", "a"), ("a2", "a"), ("b1", "b"), ("b2", "b")):
        reads = [m for i, m in enumerate(mirnas) for _ in range(rng.randint(40, 60) * (4 if i == 0 and group == "b" else 1))]
        path = tmp_path / "reads" / f"{sample}.fastq"
        path.write_text("".join(f"@r{i}\n{r}{ADAPTER}\n+\n{'I' * (22 + len(ADAPTER))}\n" for i, r in enumerate(reads)))
        rows.append({"sample": sample, "fastq": path, "group": group})
    settings = {"reference": {"hairpin": str(tmp_path / "hairpin.fa"), "mature": str(tmp_path / "mature.fa")}}
    return tmp_path / "jobs", pd.DataFrame(rows), settings


def wait(condition, seconds=90):
    end = time.time() + seconds
    while not condition():
        assert time.time() < end, "waited too long"
        time.sleep(0.05)


def state(job):
    return jobs.Job(job.path).state


def test_job_runs_in_the_background(study):
    root, samples, settings = study
    job = jobs.create_job(root, "My *study*: 1", samples, {**settings, "de": COMPARE}, 4, keep_reads=True, kit="TruSeq")
    shutil.rmtree(samples.fastq[0].parent)  # the job has its own reads
    assert state(job) == jobs.QUEUED
    assert jobs.start_worker(root)
    wait(lambda: state(job) not in jobs.ACTIVE)
    job = jobs.Job(job.path)
    assert job.state == jobs.COMPLETED, job.log()
    done, total, _ = job.progress()
    assert done == total > 10
    wait(lambda: not jobs.is_locked(root / "worker.lock"))  # the worker ends when nothing is left
    assert not jobs.start_worker(root)

    results = load_results(job.results, job.path / "samples.csv", job.finished)
    assert list(results.counts) == list(samples["sample"])
    assert results.comparison == "b_vs_a" and results.de["padj"].idxmin() == "miR-0"
    log = methods_log(results, job.info["kit"])
    methods = write_methods(log)
    assert [s.title for s in methods.sections] == [
        "Sequencing data", "Adapter and quality trimming", "Alignment", "Counting of miRNAs", "Filter for low counts",
        "Differential expression"]
    assert not methods.notes and "unknown" not in str(methods.software)
    job.delete()
    assert jobs.list_jobs(root) == [] and not job.path.exists()


def test_wrong_settings_are_refused(study):
    root, samples, settings = study
    with pytest.raises(ConfigError, match="at least 2"):
        jobs.create_job(root, "x", samples[:3], {**settings, "de": COMPARE})
    assert list(root.iterdir()) == []


def test_failed_job_tells_why_and_can_be_continued(study):
    root, samples, settings = study
    good = samples.fastq[3].read_text()
    samples.fastq[3].write_text("not reads\n")
    job = jobs.create_job(root, "x", samples, settings, 4)
    jobs.work(root)
    failed = jobs.Job(job.path)
    assert failed.state == jobs.FAILED and failed.error.startswith("Trimming failed"), failed.error
    samples.fastq[3].write_text(good)
    failed.retry()
    assert state(job) == jobs.QUEUED
    jobs.work(root)
    assert state(job) == jobs.COMPLETED


def test_stop_waiting_and_running_jobs(study):
    root, samples, settings = study
    first, second = (jobs.create_job(root, n, samples, settings, 1) for n in "12")
    jobs.start_worker(root)
    wait(lambda: jobs.Job(first.path).progress().step)
    assert state(second) == jobs.QUEUED  # one at a time
    with pytest.raises(ValueError, match="Stop the job"):
        jobs.Job(first.path).delete()
    second.cancel()
    assert state(second) == jobs.CANCELLED
    first.cancel()
    wait(lambda: state(first) == jobs.CANCELLED)
    assert str(first.path) not in subprocess.run(["ps", "axww"], capture_output=True, text=True).stdout
    wait(lambda: not jobs.is_locked(root / "worker.lock"))
    assert state(second) == jobs.CANCELLED


@pytest.mark.parametrize("number", [signal.SIGTERM, signal.SIGKILL])
def test_interrupted_job_is_recognised(study, number):
    root, samples, settings = study
    job = jobs.create_job(root, "x", samples, settings, 2)
    worker = subprocess.Popen([sys.executable, "-m", "srnatlas", "worker", str(root)], env=jobs.package_environment())
    wait(lambda: jobs.Job(job.path).progress().step)
    os.kill(worker.pid, number)
    worker.wait()
    # After SIGKILL the workflow goes on by itself, and nobody records its end.
    wait(lambda: state(job) == jobs.INTERRUPTED)
    jobs.Job(job.path).retry()
    jobs.work(root)
    assert state(job) == jobs.COMPLETED
