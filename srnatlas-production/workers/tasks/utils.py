"""
Utility functions for Celery tasks.

Provides database session management, checkpoint updates, logging,
and result persistence for pipeline execution.
"""

from datetime import datetime
from typing import Optional
from uuid import UUID

from api.models.database import (
    ExecutionCheckpoint,
    CheckpointStatus,
    JobLog,
    Result,
    get_engine,
    get_session_factory,
)
from config import get_settings


def get_db_session():
    """
    Create a new database session for worker use.

    Workers run in separate processes and cannot use request-scoped
    FastAPI dependencies, so they create their own sessions.

    Returns:
        SQLAlchemy Session instance
    """
    settings = get_settings()
    engine = get_engine(settings.database.postgres_url)
    session_factory = get_session_factory(engine)
    return session_factory()


def update_checkpoint(
    session,
    job_id: UUID,
    rule_name: str,
    status: CheckpointStatus,
    log_text: Optional[str] = None,
) -> ExecutionCheckpoint:
    """
    Update or create an execution checkpoint.

    Args:
        session: SQLAlchemy session
        job_id: Job UUID
        rule_name: Name of the pipeline rule (e.g., 'qc', 'alignment')
        status: CheckpointStatus enum value
        log_text: Optional log text to append

    Returns:
        Updated ExecutionCheckpoint instance
    """
    checkpoint = session.query(ExecutionCheckpoint).filter(
        ExecutionCheckpoint.job_id == job_id,
        ExecutionCheckpoint.rule_name == rule_name,
    ).first()

    if not checkpoint:
        checkpoint = ExecutionCheckpoint(
            job_id=job_id,
            rule_name=rule_name,
            status=status,
            log_text=log_text,
        )
        session.add(checkpoint)
    else:
        checkpoint.status = status
        if log_text:
            checkpoint.log_text = (checkpoint.log_text or "") + log_text

        # Update timestamps
        if status == CheckpointStatus.RUNNING:
            checkpoint.started_at = datetime.utcnow()
        elif status in (CheckpointStatus.COMPLETED, CheckpointStatus.FAILED, CheckpointStatus.SKIPPED):
            checkpoint.completed_at = datetime.utcnow()

    session.commit()
    return checkpoint


def add_job_log(
    session,
    job_id: UUID,
    level: str,
    message: str,
) -> JobLog:
    """
    Add a log entry to a job.

    Args:
        session: SQLAlchemy session
        job_id: Job UUID
        level: Log level (DEBUG, INFO, WARNING, ERROR, CRITICAL)
        message: Log message

    Returns:
        Created JobLog instance
    """
    log_entry = JobLog(
        job_id=job_id,
        level=level,
        message=message,
        timestamp=datetime.utcnow(),
    )
    session.add(log_entry)
    session.commit()
    return log_entry


def save_result(
    session,
    job_id: UUID,
    result_type: str,
    file_path: str,
    summary: Optional[dict] = None,
) -> Result:
    """
    Save a result record to the database.

    Args:
        session: SQLAlchemy session
        job_id: Job UUID
        result_type: Type of result (qc, alignment, counting, etc.)
        file_path: Path to result file
        summary: Optional summary dict (e.g., statistics, counts)

    Returns:
        Created Result instance
    """
    result = Result(
        job_id=job_id,
        result_type=result_type,
        file_path=file_path,
        summary=summary,
        created_at=datetime.utcnow(),
    )
    session.add(result)
    session.commit()
    return result
