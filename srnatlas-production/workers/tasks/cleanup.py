"""
Job cleanup and timeout management for sRNAtlas pipeline.

Provides:
- Periodic stale job detection and timeout enforcement
- Working directory cleanup for completed/failed jobs
- Orphaned process cleanup
- Disk usage monitoring
"""

import logging
import os
import shutil
import signal
from datetime import datetime, timedelta
from pathlib import Path
from typing import Optional
from uuid import UUID

from celery.utils.log import get_task_logger

from api.models.database import Job, JobStatus, CheckpointStatus, ExecutionCheckpoint
from config import get_settings
from workers.celery_app import app
from workers.tasks.utils import get_db_session, add_job_log, update_checkpoint

logger = get_task_logger(__name__)


@app.task(name="workers.tasks.cleanup.check_stale_jobs")
def check_stale_jobs() -> dict:
    """
    Detect and handle stale/timed-out jobs.

    Finds jobs that have been in RUNNING status longer than the configured
    timeout and marks them as FAILED. Also finds QUEUED jobs that have been
    waiting longer than 1 hour (likely Celery delivery failure).

    Returns:
        dict with counts of timed_out and stale_queued jobs handled
    """
    session = None
    try:
        session = get_db_session()
        settings = get_settings()
        timeout_hours = settings.pipeline.job_timeout_hours
        now = datetime.utcnow()

        timed_out_count = 0
        stale_queued_count = 0

        # Find timed-out RUNNING jobs
        timeout_threshold = now - timedelta(hours=timeout_hours)
        stale_running = (
            session.query(Job)
            .filter(
                Job.status == JobStatus.RUNNING,
                Job.started_at < timeout_threshold,
            )
            .all()
        )

        for job in stale_running:
            elapsed = now - job.started_at
            logger.warning(
                f"Job {job.id} timed out after {elapsed.total_seconds() / 3600:.1f}h "
                f"(limit: {timeout_hours}h)"
            )

            job.status = JobStatus.FAILED
            job.error_message = (
                f"Job timed out after {elapsed.total_seconds() / 3600:.1f} hours "
                f"(limit: {timeout_hours}h). The job may have stalled or "
                f"encountered an unrecoverable error."
            )
            job.completed_at = now

            # Mark any RUNNING checkpoints as FAILED
            running_checkpoints = (
                session.query(ExecutionCheckpoint)
                .filter(
                    ExecutionCheckpoint.job_id == job.id,
                    ExecutionCheckpoint.status == CheckpointStatus.RUNNING,
                )
                .all()
            )
            for cp in running_checkpoints:
                cp.status = CheckpointStatus.FAILED
                cp.completed_at = now
                cp.log_text = (cp.log_text or "") + "\nMarked as failed due to job timeout"

            add_job_log(session, job.id, "ERROR", f"Job timed out after {timeout_hours}h")
            timed_out_count += 1

        # Find stale QUEUED jobs (waiting > 1 hour)
        queued_threshold = now - timedelta(hours=1)
        stale_queued = (
            session.query(Job)
            .filter(
                Job.status == JobStatus.QUEUED,
                Job.created_at < queued_threshold,
            )
            .all()
        )

        for job in stale_queued:
            elapsed = now - job.created_at
            logger.warning(
                f"Job {job.id} has been queued for {elapsed.total_seconds() / 3600:.1f}h"
            )

            job.status = JobStatus.FAILED
            job.error_message = (
                f"Job stuck in queue for {elapsed.total_seconds() / 3600:.1f} hours. "
                f"The task may not have been delivered to a worker. "
                f"Please check worker status and retry."
            )
            job.completed_at = now

            add_job_log(
                session, job.id, "ERROR",
                f"Job stuck in queue for {elapsed.total_seconds() / 3600:.1f}h, marked as failed"
            )
            stale_queued_count += 1

        session.commit()

        result = {
            "timed_out": timed_out_count,
            "stale_queued": stale_queued_count,
            "checked_at": now.isoformat(),
        }
        logger.info(f"Stale job check complete: {result}")
        return result

    except Exception as e:
        logger.error(f"Error checking stale jobs: {e}", exc_info=True)
        if session:
            session.rollback()
        raise
    finally:
        if session:
            session.close()


@app.task(name="workers.tasks.cleanup.cleanup_job_files")
def cleanup_job_files(
    job_id: str,
    keep_results: bool = True,
    max_age_days: Optional[int] = None,
) -> dict:
    """
    Clean up working directory files for a completed or failed job.

    By default keeps result files (QC reports, count matrices, DE results,
    HTML reports) but removes intermediate files (trimmed FASTQs, sorted BAMs,
    temporary Snakemake metadata).

    Args:
        job_id: Job UUID as string
        keep_results: If True, keep final result files; if False, remove everything
        max_age_days: If set, only clean jobs older than this many days

    Returns:
        dict with cleanup summary (bytes freed, files removed)
    """
    session = None
    try:
        session = get_db_session()
        job_id_uuid = UUID(job_id)

        job = session.query(Job).filter(Job.id == job_id_uuid).first()
        if not job:
            return {"error": f"Job {job_id} not found"}

        # Only clean completed, failed, or cancelled jobs
        if job.status not in (JobStatus.COMPLETED, JobStatus.FAILED, JobStatus.CANCELLED):
            return {"skipped": True, "reason": f"Job status is {job.status.value}"}

        # Check age if max_age_days is set
        if max_age_days and job.completed_at:
            age = datetime.utcnow() - job.completed_at
            if age.days < max_age_days:
                return {"skipped": True, "reason": f"Job is only {age.days} days old"}

        job_dir = Path(job.output_dir) if job.output_dir else None
        if not job_dir or not job_dir.exists():
            return {"skipped": True, "reason": "No output directory found"}

        # Intermediate directories to clean (large files we don't need)
        intermediate_dirs = ["trimmed", "alignment", ".snakemake"]
        # Intermediate file patterns
        intermediate_patterns = ["*.bam", "*.bai", "*.fastq", "*.fq", "*.sam"]

        files_removed = 0
        bytes_freed = 0

        if not keep_results:
            # Remove entire job directory
            total_size = sum(
                f.stat().st_size for f in job_dir.rglob("*") if f.is_file()
            )
            shutil.rmtree(str(job_dir), ignore_errors=True)
            bytes_freed = total_size
            files_removed = -1  # indicates full removal
            logger.info(f"Removed entire job directory: {job_dir}")
        else:
            # Selective cleanup — remove intermediate files only
            for subdir_name in intermediate_dirs:
                subdir = job_dir / subdir_name
                if subdir.exists():
                    for f in subdir.rglob("*"):
                        if f.is_file():
                            bytes_freed += f.stat().st_size
                            files_removed += 1
                            f.unlink()
                    # Remove empty directories
                    try:
                        shutil.rmtree(str(subdir))
                    except OSError:
                        pass

            # Also clean specific patterns in the root job dir
            for pattern in intermediate_patterns:
                for f in job_dir.glob(pattern):
                    if f.is_file():
                        bytes_freed += f.stat().st_size
                        files_removed += 1
                        f.unlink()

            # Remove Snakemake lock and temp files
            for cleanup_file in ["config.yaml", "snakemake.log"]:
                p = job_dir / cleanup_file
                if p.exists():
                    bytes_freed += p.stat().st_size
                    files_removed += 1
                    p.unlink()

        add_job_log(
            session, job_id_uuid, "INFO",
            f"Cleanup complete: {files_removed} files removed, "
            f"{bytes_freed / (1024 * 1024):.1f} MB freed"
        )
        session.commit()

        result = {
            "job_id": job_id,
            "files_removed": files_removed,
            "bytes_freed": bytes_freed,
            "mb_freed": round(bytes_freed / (1024 * 1024), 2),
        }
        logger.info(f"Cleanup for job {job_id}: {result}")
        return result

    except Exception as e:
        logger.error(f"Error cleaning up job {job_id}: {e}", exc_info=True)
        return {"error": str(e)}
    finally:
        if session:
            session.close()


@app.task(name="workers.tasks.cleanup.cleanup_old_jobs")
def cleanup_old_jobs(max_age_days: int = 30, keep_results: bool = True) -> dict:
    """
    Batch cleanup of old completed/failed job files.

    Args:
        max_age_days: Only clean jobs older than this many days
        keep_results: If True, keep result files; if False, remove everything

    Returns:
        dict with summary of cleanup operations
    """
    session = None
    try:
        session = get_db_session()
        threshold = datetime.utcnow() - timedelta(days=max_age_days)

        old_jobs = (
            session.query(Job)
            .filter(
                Job.status.in_([JobStatus.COMPLETED, JobStatus.FAILED, JobStatus.CANCELLED]),
                Job.completed_at < threshold,
            )
            .all()
        )

        total_freed = 0
        total_files = 0
        jobs_cleaned = 0

        for job in old_jobs:
            result = cleanup_job_files.apply(
                args=[str(job.id)],
                kwargs={"keep_results": keep_results},
            ).get()

            if "bytes_freed" in result:
                total_freed += result["bytes_freed"]
                total_files += result.get("files_removed", 0)
                jobs_cleaned += 1

        summary = {
            "jobs_checked": len(old_jobs),
            "jobs_cleaned": jobs_cleaned,
            "total_files_removed": total_files,
            "total_mb_freed": round(total_freed / (1024 * 1024), 2),
            "max_age_days": max_age_days,
        }
        logger.info(f"Batch cleanup complete: {summary}")
        return summary

    except Exception as e:
        logger.error(f"Error in batch cleanup: {e}", exc_info=True)
        return {"error": str(e)}
    finally:
        if session:
            session.close()


@app.task(name="workers.tasks.cleanup.get_disk_usage")
def get_disk_usage() -> dict:
    """
    Get disk usage statistics for the data directory.

    Returns:
        dict with disk usage information
    """
    settings = get_settings()
    data_dir = Path(os.environ.get(
        "SRNATLAS_DATA_DIR",
        str(Path(__file__).resolve().parents[2] / "data")
    ))

    if not data_dir.exists():
        return {"error": f"Data directory not found: {data_dir}"}

    total, used, free = shutil.disk_usage(str(data_dir))

    # Count job directories
    jobs_dir = data_dir / "jobs"
    job_count = 0
    jobs_size = 0
    if jobs_dir.exists():
        for job_dir in jobs_dir.iterdir():
            if job_dir.is_dir():
                job_count += 1
                jobs_size += sum(
                    f.stat().st_size for f in job_dir.rglob("*") if f.is_file()
                )

    return {
        "data_dir": str(data_dir),
        "disk_total_gb": round(total / (1024 ** 3), 2),
        "disk_used_gb": round(used / (1024 ** 3), 2),
        "disk_free_gb": round(free / (1024 ** 3), 2),
        "disk_usage_pct": round(used / total * 100, 1),
        "job_directories": job_count,
        "jobs_size_gb": round(jobs_size / (1024 ** 3), 2),
    }
