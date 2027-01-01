"""Workflow runs that wait in a queue and continue when the browser is closed.

Every job is a folder:

    samples.csv, config.yaml   what to run, also usable with ``srnatlas run``
    reads/                     reads that belong to the job
    job.json                   name and settings, written once
    status.json                written by the worker only
    cancel                     exists when the user wants to stop the job
    run.log                    output of the workflow
    results/                   results of the workflow

One worker process runs the jobs of a folder one after the other. It ends when
none is waiting. Locks tell whether a worker or a job is alive, so a job that was
cut off by a restart is recognised and can be continued.
"""

import fcntl
import json
import os
import re
import shutil
import signal
import subprocess
import sys
import tempfile
import time
import uuid
from contextlib import contextmanager
from datetime import datetime
from pathlib import Path
from typing import Any, Dict, List, NamedTuple, Optional

import pandas as pd
import yaml

from .config import load_config
from .workflow import workflow_command

QUEUED, RUNNING, COMPLETED, FAILED, CANCELLED, INTERRUPTED = (
    "queued", "running", "completed", "failed", "cancelled", "interrupted")
ACTIVE = (QUEUED, RUNNING)
GRACE = 10  # seconds a job gets to stop by itself

STEPS = {
    "trim": "Trimming", "index": "Preparing the miRNA reference", "index_other": "Preparing the other RNAs",
    "align": "Aligning", "count": "Counting", "de": "Comparing the groups", "provenance": "Recording the settings",
    "index_pirna": "Preparing the piRNAs", "genome": "Preparing the genome (only the first time, an hour or more)",
    "novel": "Looking for new miRNAs",
}


class Progress(NamedTuple):
    done: int
    total: int
    step: str


def _now() -> str:
    return datetime.now().isoformat(timespec="seconds")


def _write(path: Path, data: Dict[str, Any]) -> None:
    """Replace the file in one step, so that nobody reads half of it."""
    temporary = path.with_name(f".{path.name}.{uuid.uuid4().hex}")
    temporary.write_text(json.dumps(data, indent=2, default=str) + "\n")
    temporary.replace(path)


def _read(path: Path) -> Dict[str, Any]:
    try:
        return json.loads(path.read_text())
    except FileNotFoundError:
        return {}


@contextmanager
def _lock(path: Path, wait: bool):
    """Yields the open lock file, or None when another process has it."""
    with open(path, "a") as handle:
        for attempt in range(20):
            try:
                fcntl.flock(handle, fcntl.LOCK_EX | (0 if wait else fcntl.LOCK_NB))
                break
            except BlockingIOError:
                time.sleep(0.05)  # is_locked may be looking at this moment
        else:
            yield None
            return
        yield handle


def is_locked(path: Path) -> bool:
    try:
        with open(path) as handle:
            fcntl.flock(handle, fcntl.LOCK_SH | fcntl.LOCK_NB)
            return False
    except FileNotFoundError:
        return False
    except BlockingIOError:
        return True


class Job:
    """One job folder."""

    def __init__(self, path: Path):
        self.path = Path(path)
        self.info = _read(self.path / "job.json")
        self._status = _read(self.path / "status.json")
        state = self._status.get("state", QUEUED)
        if state == QUEUED and (self.path / "cancel").exists():
            state = CANCELLED
        elif state == RUNNING and not is_locked(self.path / "lock"):
            # It may have ended between the two looks.
            self._status = _read(self.path / "status.json")
            state = self._status.get("state", QUEUED)
            state = INTERRUPTED if state == RUNNING else state
        self.state: str = state

    @property
    def id(self) -> str:
        return self.path.name

    @property
    def name(self) -> str:
        return self.info["name"]

    @property
    def config(self) -> Path:
        return self.path / "config.yaml"

    @property
    def results(self) -> Path:
        return self.path / "results"

    @property
    def stopping(self) -> bool:
        return self.state == RUNNING and (self.path / "cancel").exists()

    @property
    def error(self) -> str:
        return self._status.get("error", "")

    @property
    def started(self) -> Optional[str]:
        return self._status.get("started")

    @property
    def finished(self) -> Optional[str]:
        return self._status.get("finished")

    def log(self) -> str:
        try:
            return (self.path / "run.log").read_text(errors="replace")
        except FileNotFoundError:
            return ""

    def progress(self) -> Progress:
        log = self.log()
        counts = re.findall(r"^(\d+) of (\d+) steps", log, re.MULTILINE)
        done, total = map(int, counts[-1]) if counts else (0, 0)
        if not total:
            planned = re.search(r"^total\s+(\d+)\s*$", log, re.MULTILINE)
            total = int(planned[1]) if planned else 0
        started = re.findall(r"^(?:local)?rule (\w+):\n((?:[ \t]+.*\n)*)", log, re.MULTILINE)
        step = ""
        if started:
            rule, details = started[-1]
            sample = re.search(r"wildcards: sample=(\S+)", details)
            step = STEPS.get(rule, rule) + (f" {sample[1]}" if sample else "")
        return Progress(done, total, step)

    def cancel(self) -> None:
        (self.path / "cancel").touch()

    def retry(self) -> None:
        """Back into the queue. Steps that were finished are not repeated."""
        if self.state not in (FAILED, CANCELLED, INTERRUPTED):
            raise ValueError("Only a job that has stopped can be continued")
        (self.path / "cancel").unlink(missing_ok=True)
        (self.path / "status.json").unlink(missing_ok=True)

    def delete(self) -> None:
        if self.state == RUNNING:
            raise ValueError("Stop the job before you delete it")
        self.cancel()  # a waiting job must not start while its files disappear
        if Job(self.path).state == RUNNING:
            raise ValueError("The job has just started. Wait until it has stopped, then delete it")
        # Out of the list at once, even when deleting takes long
        hidden = self.path.with_name(f".deleted-{self.id}")
        self.path.rename(hidden)
        shutil.rmtree(hidden)


def list_jobs(root: Path) -> List[Job]:
    """All jobs, the newest first."""
    jobs = []
    for file in Path(root).glob("*/job.json"):
        if not file.parent.name.startswith("."):
            try:
                jobs.append(Job(file.parent))
            except (OSError, ValueError):  # deleted at this moment, or damaged
                continue
    return sorted(jobs, key=lambda j: (j.info.get("created", ""), j.id), reverse=True)


def _keep(source: Path, target: Path) -> None:
    """A second name for the same file when possible, otherwise a copy."""
    try:
        os.link(source.resolve(), target)
    except OSError:
        shutil.copyfile(source, target)


def create_job(root: Path, name: str, samples: pd.DataFrame, settings: Dict[str, Any], cores: int = 4,
               keep_reads: bool = False, **info: Any) -> Job:
    """Check the settings and put a job into the queue.

    samples: columns ``sample`` and ``fastq``, and any others for the comparison
    settings: sections of ``config.yaml`` other than samples and outdir
    keep_reads: put the reads into the job folder, for files that may be deleted
    info: anything else to remember about the job
    """
    name = name.strip() or "Job"
    root = Path(root)
    root.mkdir(parents=True, exist_ok=True)
    created = datetime.now()
    label = re.sub(r"[^A-Za-z0-9]+", "-", name).strip("-")[:40]
    final = root / "-".join(filter(None, (created.strftime("%Y%m%d-%H%M%S"), label, uuid.uuid4().hex[:6])))
    samples = samples.copy()
    # Made aside and renamed, so the worker never sees half a job.
    with tempfile.TemporaryDirectory(dir=root, prefix=".new-") as temporary:
        folder = Path(temporary) / "job"
        folder.mkdir()
        config = folder / "config.yaml"
        config.write_text(yaml.safe_dump({"samples": "samples.csv", "outdir": "results", **settings}, sort_keys=False))
        samples["fastq"] = [str(Path(f).resolve()) for f in samples["fastq"]]
        samples.to_csv(folder / "samples.csv", index=False)
        load_config(config)
        if keep_reads:
            (folder / "reads").mkdir()
            kept = []
            for sample, source in zip(samples["sample"], map(Path, samples["fastq"])):
                target = f"reads/{sample}.fastq{'.gz' if source.suffix == '.gz' else ''}"
                _keep(source, folder / target)
                kept.append(target)
            samples["fastq"] = kept
            samples.to_csv(folder / "samples.csv", index=False)
        _write(folder / "job.json", {
            "name": name, "created": created.isoformat(), "cores": cores, "samples": len(samples), **info})
        folder.rename(final)
    return Job(final)


def package_environment() -> Dict[str, str]:
    """Lets ``python -m srnatlas`` find this copy of the package, installed or not."""
    source = str(Path(__file__).resolve().parents[1])
    return {**os.environ, "PYTHONPATH": os.pathsep.join(filter(None, (source, os.environ.get("PYTHONPATH"))))}


def start_worker(root: Path) -> bool:
    """Start the worker when jobs are waiting and none is running. Returns whether it was started."""
    root = Path(root)
    if is_locked(root / "worker.lock") or not any(j.state == QUEUED for j in list_jobs(root)):
        return False
    with open(root / "worker.log", "a") as log:
        subprocess.Popen(
            [sys.executable, "-m", "srnatlas", "worker", str(root.resolve())], env=package_environment(),
            stdin=subprocess.DEVNULL, stdout=log, stderr=log, start_new_session=True)
    return True


def _next_job(root: Path) -> Optional[Job]:
    return next((j for j in reversed(list_jobs(root)) if j.state == QUEUED), None)


def work(root: Path) -> None:
    """Run the waiting jobs, the oldest first."""
    root = Path(root)
    # A job added while the lock is being released would otherwise stay behind.
    while _next_job(root):
        with _lock(root / "worker.lock", wait=False) as lock:
            if lock is None:
                return
            while job := _next_job(root):
                try:
                    _run_job(job)
                except FileNotFoundError:
                    if job.path.exists():  # otherwise it was deleted at this moment
                        raise


def _stop(process: subprocess.Popen) -> None:
    """End the workflow and the programs it started."""
    for number in (signal.SIGTERM, signal.SIGKILL):
        try:
            os.killpg(process.pid, number)
        except ProcessLookupError:
            break
        try:
            process.wait(GRACE)
        except subprocess.TimeoutExpired:
            continue
    process.wait()


def failure(log: str) -> str:
    """The messages of the steps that failed, or the end of the log."""
    messages = re.findall(r"^srnatlas \w+: (.+)$", log, re.MULTILINE)
    if messages:
        return "\n".join(dict.fromkeys(messages))
    return "\n".join([line for line in log.splitlines() if line.strip()][-5:]) or "The workflow did not start."


def _run_job(job: Job) -> None:
    status = job.path / "status.json"
    with _lock(job.path / "lock", wait=True) as lock:
        started = _now()
        _write(status, {"state": RUNNING, "started": started})

        def finish(state: str, error: str = "") -> None:
            _write(status, {"state": state, "started": started, "finished": _now(), "error": error})

        process = None
        try:
            try:
                load_config(job.config)
                job.results.mkdir(exist_ok=True)
                # Snakemake's own lock stays behind when it is killed. Ours does not.
                command = [*workflow_command(job.config, job.results, job.info["cores"]), "--nolock"]
                with open(job.path / "run.log", "w") as log:
                    process = subprocess.Popen(
                        command, env=package_environment(), stdin=subprocess.DEVNULL, stdout=log, stderr=log,
                        start_new_session=True, pass_fds=[lock.fileno()])
            except (OSError, ValueError) as error:
                finish(FAILED, str(error))
                return
            while process.poll() is None:
                if (job.path / "cancel").exists():
                    _stop(process)
                    finish(CANCELLED)
                    return
                time.sleep(0.5)
            if process.returncode == 0:
                finish(COMPLETED)
            else:
                finish(FAILED, failure(job.log()))
        finally:
            if process and process.poll() is None:  # the worker itself is being stopped
                _stop(process)


def worker_main(root: Path) -> None:
    signal.signal(signal.SIGTERM, lambda *_: sys.exit(1))  # so that the job is stopped too
    work(root)
