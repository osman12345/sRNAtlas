"""Getting a genome in the background, for the app.

Next to the genomes, for every genome that was asked for:

    .CODE.run   locked while the program that was started here is alive; holds its process number
    .CODE.log   its output
    .CODE.lock  locked while anything makes the genome, for example a batch job
"""

import os
import re
import signal
import subprocess
import sys
import time
from pathlib import Path
from typing import NamedTuple, Optional

from .core.genomes import remove_unfinished
from .jobs import GRACE, _lock, is_locked, package_environment

READY, RUNNING, BY_A_JOB, FAILED, INTERRUPTED, MISSING = "ready", "running", "by a job", "failed", "interrupted", "missing"


class GenomeState(NamedTuple):
    state: str
    message: str = ""
    percent: int = 0          # of the download
    minutes: int = 0          # since the message


def _files(code: str, root: Path):
    return tuple(Path(root) / f".{code}.{kind}" for kind in ("run", "log", "lock"))


def genome_state(code: str, root: Path) -> GenomeState:
    run, log, lock = _files(code, root)
    running, by_a_job = is_locked(run), is_locked(lock)
    if (Path(root) / code / "genome.json").is_file():  # after the locks, which are released later
        return GenomeState(READY)
    try:
        text, changed = log.read_text(errors="replace"), log.stat().st_mtime
    except FileNotFoundError:
        text, changed = "", time.time()
    if running:
        # Without the messages that contain the Bowtie command
        messages = re.findall(r"^INFO (?!Building Bowtie index|Index built)(.+)$", text, re.MULTILINE)
        percent = re.match(r"Downloaded (\d+)%", messages[-1]) if messages else None
        return GenomeState(RUNNING, messages[-1] if messages else "Starting", int(percent[1]) if percent else 0,
                           int((time.time() - changed) // 60))
    if by_a_job:
        return GenomeState(BY_A_JOB)
    if not text or "INFO The genome is ready" in text:  # it was deleted later
        return GenomeState(MISSING)
    errors = re.findall(r"^srnatlas genome: (.+)$", text, re.MULTILINE)
    return GenomeState(FAILED, errors[-1]) if errors else GenomeState(INTERRUPTED)


def start_genome(code: str, root: Path, threads: int = 4, fasta: Optional[Path] = None) -> bool:
    """Start to download and index a genome. Returns whether it was started: only one program makes it."""
    root = Path(root)
    root.mkdir(parents=True, exist_ok=True)
    run, log, lock = _files(code, root)
    with _lock(run, wait=False) as handle:
        if handle is None or is_locked(lock):
            return False
        command = [sys.executable, "-m", "srnatlas", "genome", code, "--outdir", str(root.resolve()), "--threads", str(threads)]
        if fasta:
            command += ["--fasta", str(Path(fasta).resolve())]
        with open(log, "w") as output:
            # The program keeps the lock until it ends, whatever happens to the app
            process = subprocess.Popen(command, env=package_environment(), stdin=subprocess.DEVNULL, stdout=output,
                                       stderr=output, start_new_session=True, pass_fds=[handle.fileno()])
        handle.truncate(0)
        handle.write(str(process.pid))
    return True


def stop_genome(code: str, root: Path) -> None:
    """Stop what ``start_genome`` started. The download so far is kept, to go on from there."""
    run, log, lock = _files(code, root)
    for number in (signal.SIGTERM, signal.SIGKILL):
        if not is_locked(run):  # the process number may belong to another program by now
            break
        try:
            os.killpg(int(run.read_text()), number)
        except (ProcessLookupError, ValueError):
            pass
        end = time.time() + GRACE
        while is_locked(run) and time.time() < end:
            time.sleep(0.05)
    with _lock(lock, wait=False) as free:
        if free:  # otherwise a batch job goes on with it, and cleans up itself
            remove_unfinished(code, root)
    log.unlink(missing_ok=True)
