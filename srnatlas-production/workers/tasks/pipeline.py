"""
Main Celery task for running the sRNAtlas pipeline via Snakemake.

Orchestrates pipeline execution by:
1. Writing a Snakemake config.yaml from the job's pipeline_config
2. Launching Snakemake as a subprocess
3. Parsing Snakemake log output for progress updates
4. Updating database checkpoints and job status in real-time
"""

import json
import os
import re
import signal
import subprocess
import threading
import time
import yaml
from datetime import datetime
from pathlib import Path
from typing import Optional
from uuid import UUID

from celery import Task
from celery.exceptions import SoftTimeLimitExceeded
from celery.utils.log import get_task_logger

from api.models.database import Job, JobStatus, CheckpointStatus
from config import get_settings
from workers.celery_app import app
from workers.tasks.utils import (
    get_db_session,
    update_checkpoint,
    add_job_log,
    save_result,
)

logger = get_task_logger(__name__)

# Pipeline rules in execution order
PIPELINE_RULES = [
    "qc",
    "trimming",
    "alignment",
    "post_align_qc",
    "counting",
    "de",
    "enrichment",
    "targets",
    "isomirs",
    "novel_mirna",
    "report",
]

# Snakemake log patterns for progress parsing
RULE_START_PATTERN = re.compile(r"rule (\w+):")
RULE_FINISH_PATTERN = re.compile(r"Finished job.*rule (\w+)")
JOB_COMPLETE_PATTERN = re.compile(r"(\d+) of (\d+) steps \((\d+)%\) done")
ERROR_PATTERN = re.compile(r"Error in rule (\w+)")

# Global registry of running Snakemake processes for cancellation
_running_processes = {}
_process_lock = threading.Lock()


def _register_process(job_id: str, process: subprocess.Popen) -> None:
    """Register a running Snakemake process for potential cancellation."""
    with _process_lock:
        _running_processes[job_id] = process


def _unregister_process(job_id: str) -> None:
    """Unregister a Snakemake process after completion."""
    with _process_lock:
        _running_processes.pop(job_id, None)


def cancel_pipeline_process(job_id: str) -> bool:
    """
    Kill the Snakemake subprocess for a job.

    Sends SIGTERM first, then SIGKILL after 10 seconds if still running.

    Args:
        job_id: Job UUID as string

    Returns:
        True if process was found and killed, False if not running
    """
    with _process_lock:
        process = _running_processes.get(job_id)

    if process is None:
        return False

    try:
        # Send SIGTERM to process group (kills Snakemake + child jobs)
        pgid = os.getpgid(process.pid)
        os.killpg(pgid, signal.SIGTERM)
        logger.info(f"Sent SIGTERM to process group {pgid} for job {job_id}")

        # Wait up to 10 seconds for graceful shutdown
        try:
            process.wait(timeout=10)
        except subprocess.TimeoutExpired:
            # Force kill if still running
            os.killpg(pgid, signal.SIGKILL)
            logger.warning(f"Sent SIGKILL to process group {pgid} for job {job_id}")
            process.wait(timeout=5)

        return True
    except ProcessLookupError:
        logger.info(f"Process for job {job_id} already terminated")
        return True
    except Exception as e:
        logger.error(f"Error killing process for job {job_id}: {e}")
        return False
    finally:
        _unregister_process(job_id)


class PipelineTask(Task):
    """Custom Celery task class with Snakemake integration."""

    autoretry_for = ()  # No auto-retry — Snakemake handles its own resume
    max_retries = 0

    def on_failure(self, exc, task_id, args, kwargs, einfo):
        """Handle task failure — clean up process registry."""
        if args:
            job_id = args[0]
            _unregister_process(job_id)

    def on_success(self, retval, task_id, args, kwargs):
        """Handle task success — clean up process registry."""
        if args:
            job_id = args[0]
            _unregister_process(job_id)


@app.task(base=PipelineTask, bind=True, name="workers.tasks.pipeline.run_pipeline")
def run_pipeline(
    self,
    job_id: str,
) -> dict:
    """
    Execute the sRNAtlas pipeline for a job using Snakemake.

    This task:
    1. Fetches the job from the database
    2. Creates working directory and Snakemake config.yaml
    3. Initializes checkpoints for all enabled rules
    4. Launches Snakemake subprocess
    5. Monitors output for progress, updates DB checkpoints
    6. Collects results and updates job status

    Args:
        job_id: Job UUID as string

    Returns:
        dict with job_id, status, and output_dir

    Raises:
        RuntimeError: If Snakemake execution fails
    """
    session = None

    try:
        job_id_uuid = UUID(job_id)
        session = get_db_session()

        # Fetch job
        job = session.query(Job).filter(Job.id == job_id_uuid).first()
        if not job:
            raise ValueError(f"Job {job_id} not found")

        # Update status to RUNNING
        job.status = JobStatus.RUNNING
        job.started_at = datetime.utcnow()
        session.commit()

        logger.info(f"Starting Snakemake pipeline for job {job_id}")
        self.update_state(
            state="PROGRESS",
            meta={"job_id": job_id, "stage": "initialization", "progress": 5},
        )

        # Set up working directory
        settings = get_settings()
        base_data_dir = Path(os.environ.get(
            "SRNATLAS_DATA_DIR",
            str(Path(__file__).resolve().parents[2] / "data")
        ))
        job_dir = base_data_dir / "jobs" / str(job_id)
        job_dir.mkdir(parents=True, exist_ok=True)
        job.output_dir = str(job_dir)
        session.commit()

        add_job_log(session, job_id_uuid, "INFO", f"Working directory: {job_dir}")

        # Parse pipeline config
        pipeline_config = job.pipeline_config
        if isinstance(pipeline_config, str):
            pipeline_config = json.loads(pipeline_config)

        enabled_steps = pipeline_config.get("steps", PIPELINE_RULES)

        # Build Snakemake config.yaml
        snakemake_config = _build_snakemake_config(
            job_id=job_id,
            job_dir=job_dir,
            pipeline_config=pipeline_config,
            session=session,
            job=job,
        )

        config_file = job_dir / "config.yaml"
        with open(config_file, "w") as f:
            yaml.dump(snakemake_config, f, default_flow_style=False)

        add_job_log(session, job_id_uuid, "INFO", f"Snakemake config written: {config_file}")
        logger.info(f"Snakemake config: {json.dumps(snakemake_config, default=str)[:500]}")

        # Initialize checkpoints
        for rule in PIPELINE_RULES:
            status = CheckpointStatus.PENDING if rule in enabled_steps else CheckpointStatus.SKIPPED
            update_checkpoint(session, job_id_uuid, rule, status)

        # Build Snakemake command
        pipeline_dir = Path(__file__).resolve().parents[2] / "pipeline"
        snakefile = pipeline_dir / "Snakefile"

        snakemake_cmd = [
            "snakemake",
            "--snakefile", str(snakefile),
            "--configfile", str(config_file),
            "--directory", str(job_dir),
            "--cores", str(pipeline_config.get("cores", 8)),
            "--rerun-incomplete",
            "--printshellcmds",
            "--nocolor",
        ]

        # Optional: use conda environments
        if pipeline_config.get("use_conda", False):
            snakemake_cmd.extend(["--use-conda", "--conda-prefix",
                                  str(base_data_dir / ".conda")])

        # Optional: keep going on errors
        if not pipeline_config.get("stop_on_error", True):
            snakemake_cmd.append("--keep-going")

        add_job_log(
            session, job_id_uuid, "INFO",
            f"Launching Snakemake: {' '.join(snakemake_cmd)}"
        )

        # Launch Snakemake with its own process group for clean cancellation
        snakemake_log = job_dir / "snakemake.log"
        process = subprocess.Popen(
            snakemake_cmd,
            stdout=subprocess.PIPE,
            stderr=subprocess.STDOUT,  # merge stderr into stdout
            text=True,
            cwd=str(job_dir),
            preexec_fn=os.setsid,  # Create new process group
        )

        # Register process for cancellation support
        _register_process(job_id, process)

        # Monitor output in real-time
        log_lines = []
        current_rule = None

        with open(snakemake_log, "w") as log_file:
            for line in iter(process.stdout.readline, ""):
                line = line.rstrip()
                log_file.write(line + "\n")
                log_file.flush()
                log_lines.append(line)

                # Parse progress from Snakemake output
                rule_start = RULE_START_PATTERN.search(line)
                if rule_start:
                    current_rule = rule_start.group(1)
                    if current_rule in enabled_steps:
                        update_checkpoint(
                            session, job_id_uuid, current_rule,
                            CheckpointStatus.RUNNING,
                        )
                        add_job_log(
                            session, job_id_uuid, "INFO",
                            f"Starting rule: {current_rule}",
                        )
                        step_idx = enabled_steps.index(current_rule)
                        progress = 10 + int((step_idx / len(enabled_steps)) * 80)
                        self.update_state(
                            state="PROGRESS",
                            meta={
                                "job_id": job_id,
                                "stage": current_rule,
                                "progress": progress,
                                "step": step_idx + 1,
                                "total_steps": len(enabled_steps),
                            },
                        )

                rule_finish = RULE_FINISH_PATTERN.search(line)
                if rule_finish:
                    finished_rule = rule_finish.group(1)
                    if finished_rule in enabled_steps:
                        update_checkpoint(
                            session, job_id_uuid, finished_rule,
                            CheckpointStatus.COMPLETED,
                            log_text=f"Completed by Snakemake",
                        )
                        add_job_log(
                            session, job_id_uuid, "INFO",
                            f"Completed rule: {finished_rule}",
                        )

                        # Register result files
                        _register_rule_results(
                            session, job_id_uuid, finished_rule, job_dir,
                        )

                error_match = ERROR_PATTERN.search(line)
                if error_match:
                    failed_rule = error_match.group(1)
                    update_checkpoint(
                        session, job_id_uuid, failed_rule,
                        CheckpointStatus.FAILED,
                        log_text=line,
                    )
                    add_job_log(
                        session, job_id_uuid, "ERROR",
                        f"Rule failed: {failed_rule}: {line}",
                    )

        # Unregister process from cancellation registry
        _unregister_process(job_id)

        # Wait for process to finish
        return_code = process.wait()

        # Check if job was cancelled while running
        db_job = session.query(Job).filter(Job.id == job_id_uuid).first()
        if db_job and db_job.status == JobStatus.CANCELLED:
            add_job_log(session, job_id_uuid, "INFO", "Job was cancelled by user")
            return {
                "job_id": job_id,
                "status": "cancelled",
                "output_dir": str(job_dir),
            }

        if return_code == 0:
            # Success
            job.status = JobStatus.COMPLETED
            job.completed_at = datetime.utcnow()
            session.commit()

            add_job_log(
                session, job_id_uuid, "INFO",
                "Pipeline execution completed successfully",
            )

            self.update_state(
                state="SUCCESS",
                meta={"job_id": job_id, "status": "completed", "progress": 100},
            )

            return {
                "job_id": job_id,
                "status": "completed",
                "output_dir": str(job_dir),
            }
        else:
            # Snakemake failed
            # Collect last 20 lines for error message
            error_tail = "\n".join(log_lines[-20:])
            raise RuntimeError(
                f"Snakemake exited with code {return_code}.\n"
                f"Last output:\n{error_tail}"
            )

    except SoftTimeLimitExceeded:
        # Celery soft timeout — gracefully shut down Snakemake
        logger.warning(f"Soft time limit exceeded for job {job_id}, shutting down")
        cancel_pipeline_process(job_id)

        if session:
            try:
                job_id_uuid = UUID(job_id)
                job = session.query(Job).filter(Job.id == job_id_uuid).first()
                if job:
                    job.status = JobStatus.FAILED
                    job.error_message = (
                        "Job exceeded the soft time limit. "
                        "Pipeline was stopped gracefully. "
                        "You can resume from the last completed checkpoint."
                    )
                    job.completed_at = datetime.utcnow()
                    session.commit()

                add_job_log(
                    session, job_id_uuid, "ERROR",
                    "Soft time limit exceeded — pipeline stopped",
                )
            except Exception as db_error:
                logger.error(f"Failed to update job status on timeout: {db_error}")

        raise

    except Exception as error:
        logger.error(f"Pipeline failed: {str(error)}", exc_info=True)

        # Clean up subprocess if still running
        cancel_pipeline_process(job_id)

        if session:
            try:
                job_id_uuid = UUID(job_id)
                job = session.query(Job).filter(Job.id == job_id_uuid).first()
                if job:
                    job.status = JobStatus.FAILED
                    job.error_message = str(error)[:2000]
                    job.completed_at = datetime.utcnow()
                    session.commit()

                add_job_log(
                    session, job_id_uuid, "CRITICAL",
                    f"Pipeline failed: {str(error)[:500]}",
                )
            except Exception as db_error:
                logger.error(f"Failed to update job status: {db_error}")

        self.update_state(
            state="FAILURE",
            meta={"job_id": job_id, "error": str(error)[:500]},
        )
        raise

    finally:
        _unregister_process(job_id)
        if session:
            session.close()


def _build_snakemake_config(
    job_id: str,
    job_dir: Path,
    pipeline_config: dict,
    session,
    job,
) -> dict:
    """
    Build the Snakemake config.yaml from job pipeline_config.

    Translates the API-level pipeline_config into Snakemake-native
    config format with file paths resolved.

    Supports two reference modes:
    1. Profile-based (new): pipeline_config["profile_id"] → look up
       OrganismReferenceProfile and build alignment_steps list
    2. Legacy single-reference: pipeline_config["reference_id"] or
       pipeline_config["reference"] → build a legacy reference dict

    Args:
        job_id: Job UUID string
        job_dir: Job working directory
        pipeline_config: Raw pipeline config from database
        session: DB session for querying samples/references
        job: Job ORM instance

    Returns:
        dict suitable for YAML serialization as Snakemake config
    """
    from api.models.database import (
        Sample, Reference, OrganismReferenceProfile, AlignmentStep,
    )

    # Build samples dict: {sample_name: fastq_path}
    samples = {}
    for sample in session.query(Sample).filter(Sample.job_id == job.id).all():
        samples[sample.name] = sample.fastq_path

    # If no samples in DB, check pipeline_config
    if not samples:
        samples = pipeline_config.get("samples", {})

    # ── Build alignment_steps from profile or legacy reference ────────
    alignment_steps = []
    reference = {}

    profile_id = pipeline_config.get("profile_id")
    if profile_id:
        # New mode: load OrganismReferenceProfile and serialize its steps
        profile = (
            session.query(OrganismReferenceProfile)
            .filter(OrganismReferenceProfile.id == UUID(profile_id))
            .first()
        )
        if profile:
            # Load alignment steps ordered by priority
            steps = (
                session.query(AlignmentStep)
                .filter(AlignmentStep.profile_id == profile.id)
                .order_by(AlignmentStep.priority)
                .all()
            )
            for step in steps:
                # Resolve the reference to get actual file paths
                ref = (
                    session.query(Reference)
                    .filter(Reference.id == step.reference_id)
                    .first()
                )
                if not ref:
                    logger.warning(
                        f"AlignmentStep '{step.step_id}' references missing "
                        f"Reference {step.reference_id}, skipping"
                    )
                    continue

                alignment_steps.append({
                    "step_id": step.step_id,
                    "priority": step.priority,
                    "index_prefix": ref.index_prefix or "",
                    "fasta_path": ref.fasta_path or "",
                    "annotation_path": ref.annotation_path or "",
                    "mode": step.mode.value if step.mode else "subtract_and_count",
                    "counting_strategy": (
                        ref.counting_strategy.value
                        if ref.counting_strategy else "per_entry"
                    ),
                    "mismatches": step.mismatches if step.mismatches is not None else 1,
                    "max_alignments": step.max_alignments if step.max_alignments is not None else 10,
                    "best_mode": step.best_mode if step.best_mode is not None else True,
                    "strata": step.strata if step.strata is not None else True,
                    "pass_label": step.pass_label,
                    "require_strict_hit": step.require_strict_hit or False,
                    "reference_type": (
                        ref.reference_type.value
                        if ref.reference_type else "custom"
                    ),
                })

            logger.info(
                f"Built {len(alignment_steps)} alignment steps from profile "
                f"'{profile.name}' ({profile.organism})"
            )
        else:
            logger.warning(
                f"Profile {profile_id} not found; falling back to legacy reference"
            )

    # Also accept alignment_steps directly from pipeline_config (e.g., tests)
    if not alignment_steps:
        alignment_steps = pipeline_config.get("alignment_steps", [])

    # Legacy single-reference fallback
    if not alignment_steps:
        ref_config = pipeline_config.get("reference", {})
        ref_id = pipeline_config.get("reference_id")
        if ref_id:
            ref = session.query(Reference).filter(
                Reference.id == UUID(ref_id)
            ).first()
            if ref:
                ref_config = {
                    "genome_path": ref.fasta_path,
                    "annotation_path": ref.annotation_path or "",
                    "index_prefix": ref.index_prefix or "",
                }
        reference = ref_config

    config = {
        "job_id": job_id,
        "samples": samples,
        "output_dir": str(job_dir),
        "steps": pipeline_config.get("steps", PIPELINE_RULES),
        "metadata_file": pipeline_config.get("metadata_file", ""),
        "organism": pipeline_config.get("organism", "hsapiens"),
        "stop_on_error": pipeline_config.get("stop_on_error", True),
        "settings": pipeline_config.get("settings", {}),
    }

    # Include alignment_steps if available (new mode), else legacy reference
    if alignment_steps:
        config["alignment_steps"] = alignment_steps
    if reference:
        config["reference"] = reference

    return config


def _register_rule_results(
    session,
    job_id: UUID,
    rule_name: str,
    job_dir: Path,
) -> None:
    """
    Register output files from a completed Snakemake rule as Result records.

    Args:
        session: DB session
        job_id: Job UUID
        rule_name: Name of the completed rule
        job_dir: Job working directory
    """
    # Map rule names to their expected output directories and file patterns
    output_map = {
        "qc": ("qc", "*.json"),
        "trimming": ("trimmed", "*.fastq"),
        "alignment": ("alignment", "*.bam"),
        "post_align_qc": ("post_align_qc", "*.json"),
        "counting": ("counting", "*.csv"),
        "de": ("de", "*.json"),
        "enrichment": ("enrichment", "*.json"),
        "targets": ("targets", "*.json"),
        "isomirs": ("isomirs", "*.json"),
        "novel_mirna": ("novel_mirna", "*.json"),
        "report": ("report", "*.html"),
    }

    if rule_name not in output_map:
        return

    subdir, pattern = output_map[rule_name]
    output_dir = job_dir / subdir

    if not output_dir.exists():
        return

    # Find output files and build summary
    output_files = list(output_dir.glob(pattern))
    summary = {"file_count": len(output_files), "files": [f.name for f in output_files]}

    # For JSON result files, load and include summary data
    for f in output_files:
        if f.suffix == ".json":
            try:
                with open(f) as fh:
                    data = json.load(fh)
                if isinstance(data, dict):
                    # Include top-level keys as summary (truncated)
                    for k, v in data.items():
                        if isinstance(v, (int, float, str, bool)):
                            summary[k] = v
                break  # Only summarize first JSON
            except (json.JSONDecodeError, IOError):
                pass

    save_result(
        session,
        job_id,
        result_type=rule_name,
        file_path=str(output_dir),
        summary=summary,
    )


@app.task(bind=True, name="workers.tasks.pipeline.resume_pipeline")
def resume_pipeline(self, job_id: str) -> dict:
    """
    Resume a failed pipeline from its last checkpoint.

    Leverages Snakemake's built-in --rerun-incomplete to automatically
    resume from where the pipeline left off. Resets the job status to RUNNING
    and re-dispatches.

    Args:
        job_id: Job UUID as string

    Returns:
        dict with job_id and status
    """
    session = None
    try:
        session = get_db_session()
        job_id_uuid = UUID(job_id)
        job = session.query(Job).filter(Job.id == job_id_uuid).first()

        if not job:
            raise ValueError(f"Job {job_id} not found")

        if job.status not in (JobStatus.FAILED, JobStatus.CANCELLED):
            raise ValueError(
                f"Cannot resume job with status {job.status.value}. "
                f"Only FAILED or CANCELLED jobs can be resumed."
            )

        # Reset job status
        job.status = JobStatus.QUEUED
        job.error_message = None
        job.completed_at = None
        session.commit()

        add_job_log(session, job_id_uuid, "INFO", "Job queued for resume from last checkpoint")

        # Reset FAILED checkpoints to PENDING so they can be re-run
        failed_checkpoints = (
            session.query(ExecutionCheckpoint)
            .filter(
                ExecutionCheckpoint.job_id == job_id_uuid,
                ExecutionCheckpoint.status == CheckpointStatus.FAILED,
            )
            .all()
        )
        for cp in failed_checkpoints:
            cp.status = CheckpointStatus.PENDING
            cp.started_at = None
            cp.completed_at = None
            cp.log_text = (cp.log_text or "") + "\n--- Resumed ---\n"
        session.commit()

        # Dispatch the pipeline task again
        # Snakemake's --rerun-incomplete will handle resuming
        run_pipeline.delay(job_id)

        return {"job_id": job_id, "status": "resumed"}

    except Exception as e:
        logger.error(f"Failed to resume pipeline {job_id}: {e}", exc_info=True)
        raise
    finally:
        if session:
            session.close()
