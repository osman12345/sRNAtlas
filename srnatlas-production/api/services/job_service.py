"""
Job management service for sRNAtlas pipeline.

Provides service methods for job CRUD operations, status management, and result retrieval.
"""

import logging
from typing import List, Optional, Tuple, Dict, Any
from uuid import UUID

from sqlalchemy.orm import Session

from api.models.database import (
    Job,
    JobStatus,
    ExecutionCheckpoint,
    CheckpointStatus,
    Sample,
    Result,
    JobLog,
)

logger = logging.getLogger(__name__)


class JobService:
    """Service class for job management operations."""

    @staticmethod
    def create_job(
        db: Session,
        name: str,
        pipeline_config: Dict[str, Any],
        sample_ids: List[UUID] = None,
    ) -> Job:
        """
        Create a new job record.

        Args:
            db: Database session.
            name: Job name.
            pipeline_config: Pipeline configuration dictionary.
            sample_ids: Optional list of sample IDs to associate with the job.

        Returns:
            Created Job instance.

        Raises:
            ValueError: If validation fails.
        """
        if not name or not name.strip():
            raise ValueError("Job name cannot be empty")

        if not isinstance(pipeline_config, dict):
            raise ValueError("Pipeline config must be a dictionary")

        # Create job
        job = Job(
            name=name.strip(),
            status=JobStatus.QUEUED,
            pipeline_config=pipeline_config,
        )

        db.add(job)
        db.flush()  # Get the job ID

        # Associate samples if provided
        if sample_ids:
            for sample_id in sample_ids:
                sample = db.query(Sample).filter(Sample.id == sample_id).first()
                if sample:
                    sample.job_id = job.id

        db.commit()
        db.refresh(job)

        logger.info(f"Created job: {job.id} ({name})")
        return job

    @staticmethod
    def get_job(db: Session, job_id: str) -> Job:
        """
        Retrieve a job by ID.

        Args:
            db: Database session.
            job_id: Job ID (UUID or string).

        Returns:
            Job instance.

        Raises:
            ValueError: If job_id is invalid UUID.
            KeyError: If job not found (raises appropriate HTTP 404).
        """
        try:
            # Convert to UUID if string
            if isinstance(job_id, str):
                job_id = UUID(job_id)
        except (ValueError, AttributeError):
            raise ValueError(f"Invalid job ID format: {job_id}")

        job = db.query(Job).filter(Job.id == job_id).first()

        if not job:
            logger.warning(f"Job not found: {job_id}")
            raise KeyError(f"Job {job_id} not found")

        return job

    @staticmethod
    def list_jobs(
        db: Session,
        status: Optional[str] = None,
        skip: int = 0,
        limit: int = 20,
    ) -> Tuple[List[Job], int]:
        """
        List jobs with optional filtering and pagination.

        Args:
            db: Database session.
            status: Optional job status filter (e.g., "running", "completed").
            skip: Number of jobs to skip (for pagination).
            limit: Maximum number of jobs to return.

        Returns:
            Tuple of (jobs list, total count).

        Raises:
            ValueError: If status is invalid.
        """
        query = db.query(Job)

        # Filter by status if provided
        if status:
            try:
                status_enum = JobStatus(status.lower())
                query = query.filter(Job.status == status_enum)
            except ValueError:
                valid_statuses = [s.value for s in JobStatus]
                raise ValueError(
                    f"Invalid status '{status}'. Must be one of: {valid_statuses}"
                )

        # Get total count
        total = query.count()

        # Apply pagination
        jobs = query.order_by(Job.created_at.desc()).offset(skip).limit(limit).all()

        logger.debug(f"Listed {len(jobs)} jobs (total: {total})")
        return jobs, total

    @staticmethod
    def get_job_progress(db: Session, job_id: str) -> Dict[str, Any]:
        """
        Get detailed progress information for a job.

        Args:
            db: Database session.
            job_id: Job ID.

        Returns:
            Dictionary with progress information including:
                - status: Current job status
                - progress_pct: Percentage complete (0-100)
                - checkpoints: List of checkpoint statuses
                - total_checkpoints: Total number of checkpoints
                - completed_checkpoints: Number of completed/skipped checkpoints
                - error_message: Error message if job failed
        """
        job = JobService.get_job(db, job_id)

        # Calculate progress
        total_checkpoints = len(job.checkpoints)
        completed = sum(
            1 for cp in job.checkpoints
            if cp.status in (CheckpointStatus.COMPLETED, CheckpointStatus.SKIPPED)
        )

        progress_pct = (completed / total_checkpoints * 100) if total_checkpoints > 0 else 0.0

        # Serialize checkpoints
        checkpoints = []
        for cp in job.checkpoints:
            checkpoints.append({
                "id": str(cp.id),
                "rule_name": cp.rule_name,
                "status": cp.status.value,
                "started_at": cp.started_at.isoformat() if cp.started_at else None,
                "completed_at": cp.completed_at.isoformat() if cp.completed_at else None,
            })

        return {
            "status": job.status.value,
            "progress_pct": round(progress_pct, 2),
            "checkpoints": checkpoints,
            "total_checkpoints": total_checkpoints,
            "completed_checkpoints": completed,
            "error_message": job.error_message,
        }

    @staticmethod
    def cancel_job(db: Session, job_id: str) -> Job:
        """
        Cancel a job and revoke any associated Celery task.

        Args:
            db: Database session.
            job_id: Job ID.

        Returns:
            Updated Job instance.

        Raises:
            ValueError: If job cannot be cancelled (already completed).
        """
        job = JobService.get_job(db, job_id)

        # Check if job can be cancelled
        if job.status in (JobStatus.COMPLETED, JobStatus.FAILED, JobStatus.CANCELLED):
            raise ValueError(f"Cannot cancel job with status: {job.status.value}")

        # Update status
        job.status = JobStatus.CANCELLED
        db.commit()
        db.refresh(job)

        # TODO: Revoke Celery task if job has celery_task_id

        logger.info(f"Cancelled job: {job_id}")
        return job

    @staticmethod
    def get_job_logs(
        db: Session,
        job_id: str,
        level: Optional[str] = None,
        limit: int = 100,
    ) -> List[JobLog]:
        """
        Retrieve logs for a job.

        Args:
            db: Database session.
            job_id: Job ID.
            level: Optional log level filter (DEBUG, INFO, WARNING, ERROR, CRITICAL).
            limit: Maximum number of logs to return.

        Returns:
            List of JobLog instances.

        Raises:
            ValueError: If level is invalid.
        """
        job = JobService.get_job(db, job_id)

        query = db.query(JobLog).filter(JobLog.job_id == job.id)

        # Filter by level if provided
        if level:
            valid_levels = ["DEBUG", "INFO", "WARNING", "ERROR", "CRITICAL"]
            if level.upper() not in valid_levels:
                raise ValueError(
                    f"Invalid log level '{level}'. Must be one of: {valid_levels}"
                )
            query = query.filter(JobLog.level == level.upper())

        logs = (
            query.order_by(JobLog.timestamp.desc())
            .limit(limit)
            .all()
        )

        logger.debug(f"Retrieved {len(logs)} logs for job {job_id}")
        return logs

    @staticmethod
    def get_job_results(db: Session, job_id: str) -> List[Result]:
        """
        Retrieve all results for a job.

        Args:
            db: Database session.
            job_id: Job ID.

        Returns:
            List of Result instances.
        """
        job = JobService.get_job(db, job_id)

        results = db.query(Result).filter(Result.job_id == job.id).all()

        logger.debug(f"Retrieved {len(results)} results for job {job_id}")
        return results

    @staticmethod
    def update_job_status(
        db: Session,
        job_id: str,
        status: JobStatus,
        error_message: Optional[str] = None,
    ) -> Job:
        """
        Update job status (internal method).

        Args:
            db: Database session.
            job_id: Job ID.
            status: New JobStatus.
            error_message: Optional error message.

        Returns:
            Updated Job instance.
        """
        job = JobService.get_job(db, job_id)

        job.status = status
        if error_message:
            job.error_message = error_message

        db.commit()
        db.refresh(job)

        logger.info(f"Updated job {job_id} status to {status.value}")
        return job

    @staticmethod
    def add_checkpoint(
        db: Session,
        job_id: str,
        rule_name: str,
        status: CheckpointStatus = CheckpointStatus.PENDING,
    ) -> ExecutionCheckpoint:
        """
        Add an execution checkpoint to a job (internal method).

        Args:
            db: Database session.
            job_id: Job ID.
            rule_name: Name of the workflow rule.
            status: Initial checkpoint status.

        Returns:
            Created ExecutionCheckpoint instance.
        """
        job = JobService.get_job(db, job_id)

        checkpoint = ExecutionCheckpoint(
            job_id=job.id,
            rule_name=rule_name,
            status=status,
        )

        db.add(checkpoint)
        db.commit()
        db.refresh(checkpoint)

        logger.debug(f"Added checkpoint {rule_name} to job {job_id}")
        return checkpoint

    @staticmethod
    def update_checkpoint(
        db: Session,
        checkpoint_id: str,
        status: CheckpointStatus,
        log_text: Optional[str] = None,
    ) -> ExecutionCheckpoint:
        """
        Update an execution checkpoint status (internal method).

        Args:
            db: Database session.
            checkpoint_id: Checkpoint ID.
            status: New status.
            log_text: Optional log text to append.

        Returns:
            Updated ExecutionCheckpoint instance.
        """
        try:
            if isinstance(checkpoint_id, str):
                checkpoint_id = UUID(checkpoint_id)
        except (ValueError, AttributeError):
            raise ValueError(f"Invalid checkpoint ID format: {checkpoint_id}")

        checkpoint = db.query(ExecutionCheckpoint).filter(
            ExecutionCheckpoint.id == checkpoint_id
        ).first()

        if not checkpoint:
            raise KeyError(f"Checkpoint {checkpoint_id} not found")

        checkpoint.status = status
        if log_text:
            checkpoint.log_text = log_text

        db.commit()
        db.refresh(checkpoint)

        logger.debug(f"Updated checkpoint {checkpoint_id} status to {status.value}")
        return checkpoint

    @staticmethod
    def add_log(
        db: Session,
        job_id: str,
        level: str,
        message: str,
    ) -> JobLog:
        """
        Add a log entry to a job (internal method).

        Args:
            db: Database session.
            job_id: Job ID.
            level: Log level (DEBUG, INFO, WARNING, ERROR, CRITICAL).
            message: Log message.

        Returns:
            Created JobLog instance.
        """
        job = JobService.get_job(db, job_id)

        log = JobLog(
            job_id=job.id,
            level=level.upper(),
            message=message,
        )

        db.add(log)
        db.commit()
        db.refresh(log)

        return log

    @staticmethod
    def delete_job(db: Session, job_id: str) -> bool:
        """
        Delete a job and all associated records (internal method).

        Args:
            db: Database session.
            job_id: Job ID.

        Returns:
            True if deleted successfully.

        Raises:
            ValueError: If job cannot be deleted (not in terminal state).
        """
        job = JobService.get_job(db, job_id)

        # Only allow deletion of completed/failed/cancelled jobs
        if job.status not in (JobStatus.COMPLETED, JobStatus.FAILED, JobStatus.CANCELLED):
            raise ValueError(
                f"Cannot delete job in {job.status.value} state. Job must be completed, failed, or cancelled."
            )

        db.delete(job)
        db.commit()

        logger.info(f"Deleted job: {job_id}")
        return True
