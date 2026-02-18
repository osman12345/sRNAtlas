"""
Job management API routes.

Handles job creation, listing, cancellation, resumption, and result retrieval.
"""

import logging
from datetime import datetime
from typing import Optional
from uuid import UUID

from fastapi import APIRouter, Depends, HTTPException, Query, status
from sqlalchemy.orm import Session

from config import get_settings
from api.deps import get_db, get_settings_dep
from api.models.database import Job, JobLog, ExecutionCheckpoint, Result, JobStatus, CheckpointStatus
from api.schemas.jobs import (
    JobCreate,
    JobResponse,
    JobListResponse,
    CheckpointResponse,
    JobLogResponse,
    ResultResponse,
)

logger = logging.getLogger(__name__)

router = APIRouter(prefix="/api/jobs", tags=["Jobs"])


def _dispatch_pipeline(job_id: str) -> None:
    """Dispatch Celery pipeline task, with graceful fallback if Celery unavailable."""
    import threading

    def _send():
        try:
            from workers.tasks.pipeline import run_pipeline
            run_pipeline.delay(job_id)
            logger.info(f"Dispatched pipeline task for job {job_id}")
        except Exception as e:
            logger.warning(f"Could not dispatch Celery task (broker may be offline): {e}")

    # Dispatch in a daemon thread so we never block the API response
    t = threading.Thread(target=_send, daemon=True)
    t.start()
    # Wait briefly for fast dispatch, but don't block
    t.join(timeout=2.0)
    if t.is_alive():
        logger.warning(f"Celery dispatch for job {job_id} is slow (broker may be starting up)")


def _cancel_celery_task(job_id: str) -> None:
    """Revoke Celery task and kill Snakemake subprocess."""
    try:
        from workers.celery_app import app as celery_app
        celery_app.control.revoke(job_id, terminate=True, signal="SIGTERM")
        logger.info(f"Revoked Celery task for job {job_id}")
    except Exception as e:
        logger.warning(f"Could not revoke Celery task: {e}")

    try:
        from workers.tasks.pipeline import cancel_pipeline_process
        cancel_pipeline_process(job_id)
    except Exception as e:
        logger.warning(f"Could not kill Snakemake process: {e}")


@router.post(
    "/",
    response_model=JobResponse,
    status_code=status.HTTP_201_CREATED,
    summary="Create a new job",
)
async def create_job(
    job_create: JobCreate,
    db: Session = Depends(get_db),
    settings = Depends(get_settings_dep),
) -> JobResponse:
    """
    Create a new job and dispatch it to the pipeline.

    Args:
        job_create: Job creation request data.
        db: Database session.
        settings: Application settings.

    Returns:
        JobResponse: Created job details.

    Raises:
        HTTPException: If job creation fails.
    """
    try:
        # Create job in database with QUEUED status
        job = Job(
            name=job_create.name,
            status=JobStatus.QUEUED,
            pipeline_config=job_create.pipeline_config,
        )

        db.add(job)
        db.commit()
        db.refresh(job)

        logger.info(f"Job created: {job.id} (name={job.name})")

        # Dispatch Celery task for pipeline execution
        _dispatch_pipeline(str(job.id))

        return JobResponse.model_validate(job)

    except Exception as e:
        logger.error(f"Failed to create job: {e}")
        raise HTTPException(
            status_code=status.HTTP_500_INTERNAL_SERVER_ERROR,
            detail="Failed to create job",
        )


@router.get(
    "/",
    response_model=JobListResponse,
    summary="List all jobs",
)
async def list_jobs(
    status_filter: Optional[str] = Query(None, description="Filter by job status"),
    skip: int = Query(0, ge=0, description="Number of records to skip"),
    limit: int = Query(20, ge=1, le=100, description="Maximum records to return"),
    db: Session = Depends(get_db),
) -> JobListResponse:
    """
    List all jobs with optional status filtering.

    Args:
        status_filter: Optional job status to filter by.
        skip: Number of records to skip (pagination).
        limit: Maximum records to return (pagination).
        db: Database session.

    Returns:
        JobListResponse: List of jobs and total count.

    Raises:
        HTTPException: If listing fails.
    """
    try:
        query = db.query(Job)

        # Apply status filter if provided
        if status_filter:
            try:
                status_enum = JobStatus(status_filter)
                query = query.filter(Job.status == status_enum)
            except ValueError:
                raise HTTPException(
                    status_code=status.HTTP_400_BAD_REQUEST,
                    detail=f"Invalid status: {status_filter}",
                )

        # Get total count
        total = query.count()

        # Apply pagination
        jobs = query.order_by(Job.created_at.desc()).offset(skip).limit(limit).all()

        logger.debug(f"Listed {len(jobs)} jobs (total: {total})")

        return JobListResponse(
            jobs=[JobResponse.model_validate(job) for job in jobs],
            total=total,
        )

    except HTTPException:
        raise
    except Exception as e:
        logger.error(f"Failed to list jobs: {e}")
        raise HTTPException(
            status_code=status.HTTP_500_INTERNAL_SERVER_ERROR,
            detail="Failed to list jobs",
        )


@router.get(
    "/{job_id}",
    response_model=JobResponse,
    summary="Get job details",
)
async def get_job(
    job_id: UUID,
    db: Session = Depends(get_db),
) -> JobResponse:
    """
    Get detailed information about a specific job.

    Args:
        job_id: ID of the job to retrieve.
        db: Database session.

    Returns:
        JobResponse: Job details including progress metrics.

    Raises:
        HTTPException: If job not found.
    """
    try:
        job = db.query(Job).filter(Job.id == job_id).first()

        if not job:
            raise HTTPException(
                status_code=status.HTTP_404_NOT_FOUND,
                detail=f"Job not found: {job_id}",
            )

        # Build progress from execution checkpoints
        checkpoints = db.query(ExecutionCheckpoint).filter(
            ExecutionCheckpoint.job_id == job_id
        ).all()

        progress = {}
        for checkpoint in checkpoints:
            progress[checkpoint.rule_name] = {
                "status": checkpoint.status.value,
                "started_at": checkpoint.started_at,
                "completed_at": checkpoint.completed_at,
            }

        response = JobResponse.model_validate(job)
        response.progress = progress

        logger.debug(f"Retrieved job: {job_id}")

        return response

    except HTTPException:
        raise
    except Exception as e:
        logger.error(f"Failed to get job {job_id}: {e}")
        raise HTTPException(
            status_code=status.HTTP_500_INTERNAL_SERVER_ERROR,
            detail="Failed to get job details",
        )


@router.delete(
    "/{job_id}",
    status_code=status.HTTP_204_NO_CONTENT,
    summary="Cancel a job",
)
async def cancel_job(
    job_id: UUID,
    db: Session = Depends(get_db),
) -> None:
    """
    Cancel a job and revoke any associated Celery tasks.

    Args:
        job_id: ID of the job to cancel.
        db: Database session.

    Raises:
        HTTPException: If job not found or cancellation fails.
    """
    try:
        job = db.query(Job).filter(Job.id == job_id).first()

        if not job:
            raise HTTPException(
                status_code=status.HTTP_404_NOT_FOUND,
                detail=f"Job not found: {job_id}",
            )

        if job.status not in (JobStatus.QUEUED, JobStatus.RUNNING):
            raise HTTPException(
                status_code=status.HTTP_400_BAD_REQUEST,
                detail=f"Cannot cancel job with status: {job.status.value}",
            )

        # Set status to CANCELLED
        job.status = JobStatus.CANCELLED
        job.completed_at = datetime.utcnow()
        db.commit()

        logger.info(f"Job cancelled: {job_id}")

        # Revoke Celery task and kill Snakemake subprocess
        _cancel_celery_task(str(job_id))

    except HTTPException:
        raise
    except Exception as e:
        logger.error(f"Failed to cancel job {job_id}: {e}")
        raise HTTPException(
            status_code=status.HTTP_500_INTERNAL_SERVER_ERROR,
            detail="Failed to cancel job",
        )


@router.get(
    "/{job_id}/logs",
    response_model=list[JobLogResponse],
    summary="Get job execution logs",
)
async def get_job_logs(
    job_id: UUID,
    level: Optional[str] = Query(None, description="Filter by log level"),
    skip: int = Query(0, ge=0, description="Number of records to skip"),
    limit: int = Query(100, ge=1, le=1000, description="Maximum records to return"),
    db: Session = Depends(get_db),
) -> list[JobLogResponse]:
    """
    Get execution logs for a specific job.

    Args:
        job_id: ID of the job.
        level: Optional log level to filter by (DEBUG, INFO, WARNING, ERROR, CRITICAL).
        skip: Number of records to skip (pagination).
        limit: Maximum records to return (pagination).
        db: Database session.

    Returns:
        list[JobLogResponse]: List of job logs.

    Raises:
        HTTPException: If job not found.
    """
    try:
        # Verify job exists
        job = db.query(Job).filter(Job.id == job_id).first()
        if not job:
            raise HTTPException(
                status_code=status.HTTP_404_NOT_FOUND,
                detail=f"Job not found: {job_id}",
            )

        query = db.query(JobLog).filter(JobLog.job_id == job_id)

        # Apply level filter if provided
        if level:
            valid_levels = {"DEBUG", "INFO", "WARNING", "ERROR", "CRITICAL"}
            if level.upper() not in valid_levels:
                raise HTTPException(
                    status_code=status.HTTP_400_BAD_REQUEST,
                    detail=f"Invalid log level: {level}",
                )
            query = query.filter(JobLog.level == level.upper())

        logs = query.order_by(JobLog.timestamp.desc()).offset(skip).limit(limit).all()

        logger.debug(f"Retrieved {len(logs)} logs for job {job_id}")

        return [JobLogResponse.model_validate(log) for log in logs]

    except HTTPException:
        raise
    except Exception as e:
        logger.error(f"Failed to get logs for job {job_id}: {e}")
        raise HTTPException(
            status_code=status.HTTP_500_INTERNAL_SERVER_ERROR,
            detail="Failed to retrieve job logs",
        )


@router.get(
    "/{job_id}/results",
    response_model=list[ResultResponse],
    summary="Get job results",
)
async def get_job_results(
    job_id: UUID,
    result_type: Optional[str] = Query(None, description="Filter by result type"),
    db: Session = Depends(get_db),
) -> list[ResultResponse]:
    """
    Get all results associated with a job.

    Args:
        job_id: ID of the job.
        result_type: Optional result type to filter by (e.g., 'qc', 'alignment', 'counting').
        db: Database session.

    Returns:
        list[ResultResponse]: List of results.

    Raises:
        HTTPException: If job not found.
    """
    try:
        # Verify job exists
        job = db.query(Job).filter(Job.id == job_id).first()
        if not job:
            raise HTTPException(
                status_code=status.HTTP_404_NOT_FOUND,
                detail=f"Job not found: {job_id}",
            )

        query = db.query(Result).filter(Result.job_id == job_id)

        if result_type:
            query = query.filter(Result.result_type == result_type)

        results = query.order_by(Result.created_at.asc()).all()

        logger.debug(f"Retrieved {len(results)} results for job {job_id}")

        return [ResultResponse.model_validate(result) for result in results]

    except HTTPException:
        raise
    except Exception as e:
        logger.error(f"Failed to get results for job {job_id}: {e}")
        raise HTTPException(
            status_code=status.HTTP_500_INTERNAL_SERVER_ERROR,
            detail="Failed to retrieve job results",
        )


@router.get(
    "/{job_id}/checkpoints",
    response_model=list[CheckpointResponse],
    summary="Get execution checkpoints",
)
async def get_job_checkpoints(
    job_id: UUID,
    db: Session = Depends(get_db),
) -> list[CheckpointResponse]:
    """
    Get execution checkpoints for a job, showing pipeline rule execution status.

    Args:
        job_id: ID of the job.
        db: Database session.

    Returns:
        list[CheckpointResponse]: List of execution checkpoints.

    Raises:
        HTTPException: If job not found.
    """
    try:
        # Verify job exists
        job = db.query(Job).filter(Job.id == job_id).first()
        if not job:
            raise HTTPException(
                status_code=status.HTTP_404_NOT_FOUND,
                detail=f"Job not found: {job_id}",
            )

        checkpoints = (
            db.query(ExecutionCheckpoint)
            .filter(ExecutionCheckpoint.job_id == job_id)
            .order_by(ExecutionCheckpoint.started_at.asc())
            .all()
        )

        logger.debug(f"Retrieved {len(checkpoints)} checkpoints for job {job_id}")

        return [CheckpointResponse.model_validate(cp) for cp in checkpoints]

    except HTTPException:
        raise
    except Exception as e:
        logger.error(f"Failed to get checkpoints for job {job_id}: {e}")
        raise HTTPException(
            status_code=status.HTTP_500_INTERNAL_SERVER_ERROR,
            detail="Failed to retrieve job checkpoints",
        )


@router.post(
    "/{job_id}/resume",
    response_model=JobResponse,
    summary="Resume a failed or cancelled job",
)
async def resume_job(
    job_id: UUID,
    db: Session = Depends(get_db),
) -> JobResponse:
    """
    Resume a failed or cancelled job from its last checkpoint.

    Snakemake's --rerun-incomplete flag ensures the pipeline resumes
    from where it left off, skipping already-completed rules.

    Args:
        job_id: ID of the job to resume.
        db: Database session.

    Returns:
        JobResponse: Updated job details.

    Raises:
        HTTPException: If job not found or cannot be resumed.
    """
    try:
        job = db.query(Job).filter(Job.id == job_id).first()

        if not job:
            raise HTTPException(
                status_code=status.HTTP_404_NOT_FOUND,
                detail=f"Job not found: {job_id}",
            )

        if job.status not in (JobStatus.FAILED, JobStatus.CANCELLED):
            raise HTTPException(
                status_code=status.HTTP_400_BAD_REQUEST,
                detail=f"Cannot resume job with status: {job.status.value}. "
                       f"Only FAILED or CANCELLED jobs can be resumed.",
            )

        # Reset job status
        job.status = JobStatus.QUEUED
        job.error_message = None
        job.completed_at = None

        # Reset FAILED checkpoints to PENDING
        failed_checkpoints = (
            db.query(ExecutionCheckpoint)
            .filter(
                ExecutionCheckpoint.job_id == job_id,
                ExecutionCheckpoint.status == CheckpointStatus.FAILED,
            )
            .all()
        )
        for cp in failed_checkpoints:
            cp.status = CheckpointStatus.PENDING
            cp.started_at = None
            cp.completed_at = None

        db.commit()
        db.refresh(job)

        # Dispatch pipeline task
        _dispatch_pipeline(str(job.id))

        logger.info(f"Job {job_id} resumed from last checkpoint")

        return JobResponse.model_validate(job)

    except HTTPException:
        raise
    except Exception as e:
        logger.error(f"Failed to resume job {job_id}: {e}")
        raise HTTPException(
            status_code=status.HTTP_500_INTERNAL_SERVER_ERROR,
            detail="Failed to resume job",
        )


@router.post(
    "/{job_id}/cleanup",
    summary="Clean up intermediate files for a completed job",
)
async def cleanup_job(
    job_id: UUID,
    keep_results: bool = Query(True, description="Keep result files, only remove intermediates"),
    db: Session = Depends(get_db),
) -> dict:
    """
    Clean up intermediate files (trimmed FASTQs, BAMs, etc.) for a completed job.

    Args:
        job_id: ID of the job to clean up.
        keep_results: If True, keep final results; if False, remove everything.
        db: Database session.

    Returns:
        dict with cleanup summary.

    Raises:
        HTTPException: If job not found or still running.
    """
    try:
        job = db.query(Job).filter(Job.id == job_id).first()

        if not job:
            raise HTTPException(
                status_code=status.HTTP_404_NOT_FOUND,
                detail=f"Job not found: {job_id}",
            )

        if job.status in (JobStatus.QUEUED, JobStatus.RUNNING):
            raise HTTPException(
                status_code=status.HTTP_400_BAD_REQUEST,
                detail=f"Cannot clean up a {job.status.value} job",
            )

        try:
            from workers.tasks.cleanup import cleanup_job_files
            result = cleanup_job_files.delay(str(job_id), keep_results=keep_results)
            return {"message": "Cleanup task dispatched", "task_id": result.id}
        except Exception as e:
            logger.warning(f"Could not dispatch cleanup task: {e}")
            return {"message": "Cleanup task could not be dispatched (broker offline)"}

    except HTTPException:
        raise
    except Exception as e:
        logger.error(f"Failed to clean up job {job_id}: {e}")
        raise HTTPException(
            status_code=status.HTTP_500_INTERNAL_SERVER_ERROR,
            detail="Failed to initiate cleanup",
        )
