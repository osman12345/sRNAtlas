"""
Health check and monitoring API routes.

Provides system health, worker status, and pipeline statistics.
"""

import logging
import os
import shutil
from datetime import datetime, timedelta
from pathlib import Path
from typing import Optional

from fastapi import APIRouter, Depends, HTTPException, status
from sqlalchemy import func
from sqlalchemy.orm import Session

from config import get_settings
from api.deps import get_db, get_settings_dep
from api.models.database import Job, JobStatus, ExecutionCheckpoint, CheckpointStatus

logger = logging.getLogger(__name__)

router = APIRouter(prefix="/api/monitoring", tags=["Monitoring"])


@router.get(
    "/health",
    summary="Detailed system health check",
)
async def health_check(
    db: Session = Depends(get_db),
    settings=Depends(get_settings_dep),
) -> dict:
    """
    Comprehensive health check including database, Redis, and disk status.

    Returns:
        dict with health status of each component.
    """
    health = {
        "status": "healthy",
        "timestamp": datetime.utcnow().isoformat(),
        "version": settings.app_version,
        "environment": settings.environment,
        "components": {},
    }

    # Check database
    try:
        db.execute(func.now())
        health["components"]["database"] = {"status": "healthy"}
    except Exception as e:
        health["components"]["database"] = {"status": "unhealthy", "error": str(e)}
        health["status"] = "degraded"

    # Check Redis/Celery broker
    try:
        from workers.celery_app import app as celery_app
        inspect = celery_app.control.inspect(timeout=2.0)
        ping_result = inspect.ping()
        if ping_result:
            worker_count = len(ping_result)
            health["components"]["celery"] = {
                "status": "healthy",
                "workers": worker_count,
                "worker_names": list(ping_result.keys()),
            }
        else:
            health["components"]["celery"] = {
                "status": "degraded",
                "message": "No workers responding",
            }
            health["status"] = "degraded"
    except Exception as e:
        health["components"]["celery"] = {
            "status": "unavailable",
            "error": str(e)[:200],
        }
        # Celery being unavailable is degraded, not unhealthy
        if health["status"] == "healthy":
            health["status"] = "degraded"

    # Check disk space
    data_dir = Path(os.environ.get(
        "SRNATLAS_DATA_DIR",
        str(Path(__file__).resolve().parents[2] / "data")
    ))
    try:
        if data_dir.exists():
            total, used, free = shutil.disk_usage(str(data_dir))
            usage_pct = used / total * 100
            disk_status = "healthy" if usage_pct < 90 else "warning"
            health["components"]["disk"] = {
                "status": disk_status,
                "total_gb": round(total / (1024 ** 3), 2),
                "free_gb": round(free / (1024 ** 3), 2),
                "usage_pct": round(usage_pct, 1),
            }
            if usage_pct >= 95:
                health["status"] = "degraded"
        else:
            health["components"]["disk"] = {
                "status": "warning",
                "message": f"Data directory not found: {data_dir}",
            }
    except Exception as e:
        health["components"]["disk"] = {"status": "unknown", "error": str(e)}

    return health


@router.get(
    "/stats",
    summary="Pipeline execution statistics",
)
async def get_stats(
    db: Session = Depends(get_db),
) -> dict:
    """
    Get aggregate pipeline execution statistics.

    Returns:
        dict with job counts, timing stats, and rule performance.
    """
    now = datetime.utcnow()

    # Job counts by status
    status_counts = dict(
        db.query(Job.status, func.count(Job.id))
        .group_by(Job.status)
        .all()
    )

    total_jobs = sum(status_counts.values())

    # Recent activity (last 24h)
    day_ago = now - timedelta(hours=24)
    recent_created = db.query(func.count(Job.id)).filter(Job.created_at >= day_ago).scalar()
    recent_completed = (
        db.query(func.count(Job.id))
        .filter(Job.status == JobStatus.COMPLETED, Job.completed_at >= day_ago)
        .scalar()
    )
    recent_failed = (
        db.query(func.count(Job.id))
        .filter(Job.status == JobStatus.FAILED, Job.completed_at >= day_ago)
        .scalar()
    )

    # Average completion time for successful jobs
    completed_jobs = (
        db.query(Job)
        .filter(
            Job.status == JobStatus.COMPLETED,
            Job.started_at.isnot(None),
            Job.completed_at.isnot(None),
        )
        .order_by(Job.completed_at.desc())
        .limit(50)
        .all()
    )

    avg_duration_seconds = None
    if completed_jobs:
        durations = [
            (j.completed_at - j.started_at).total_seconds()
            for j in completed_jobs
        ]
        avg_duration_seconds = round(sum(durations) / len(durations), 1)

    # Currently running jobs
    running_jobs = (
        db.query(Job)
        .filter(Job.status == JobStatus.RUNNING)
        .all()
    )
    running_info = []
    for job in running_jobs:
        elapsed = (now - job.started_at).total_seconds() if job.started_at else 0
        # Get current checkpoint
        current_cp = (
            db.query(ExecutionCheckpoint)
            .filter(
                ExecutionCheckpoint.job_id == job.id,
                ExecutionCheckpoint.status == CheckpointStatus.RUNNING,
            )
            .first()
        )
        running_info.append({
            "job_id": str(job.id),
            "name": job.name,
            "elapsed_minutes": round(elapsed / 60, 1),
            "current_rule": current_cp.rule_name if current_cp else "unknown",
        })

    return {
        "total_jobs": total_jobs,
        "by_status": {k.value if hasattr(k, 'value') else k: v for k, v in status_counts.items()},
        "last_24h": {
            "created": recent_created,
            "completed": recent_completed,
            "failed": recent_failed,
        },
        "avg_completion_seconds": avg_duration_seconds,
        "currently_running": running_info,
        "timestamp": now.isoformat(),
    }


@router.get(
    "/jobs/active",
    summary="List all active (running or queued) jobs",
)
async def list_active_jobs(
    db: Session = Depends(get_db),
) -> dict:
    """
    List all currently active jobs with their progress.

    Returns:
        dict with list of active jobs and their checkpoint status.
    """
    active_jobs = (
        db.query(Job)
        .filter(Job.status.in_([JobStatus.QUEUED, JobStatus.RUNNING]))
        .order_by(Job.created_at.asc())
        .all()
    )

    jobs_info = []
    for job in active_jobs:
        checkpoints = (
            db.query(ExecutionCheckpoint)
            .filter(ExecutionCheckpoint.job_id == job.id)
            .all()
        )

        completed = sum(1 for cp in checkpoints if cp.status == CheckpointStatus.COMPLETED)
        total = sum(1 for cp in checkpoints if cp.status != CheckpointStatus.SKIPPED)
        current = next(
            (cp.rule_name for cp in checkpoints if cp.status == CheckpointStatus.RUNNING),
            None,
        )

        elapsed = None
        if job.started_at:
            elapsed = round((datetime.utcnow() - job.started_at).total_seconds() / 60, 1)

        jobs_info.append({
            "job_id": str(job.id),
            "name": job.name,
            "status": job.status.value,
            "created_at": job.created_at.isoformat(),
            "elapsed_minutes": elapsed,
            "current_rule": current,
            "progress": f"{completed}/{total}" if total > 0 else "0/0",
            "progress_pct": round(completed / total * 100, 1) if total > 0 else 0,
        })

    return {
        "active_jobs": jobs_info,
        "count": len(jobs_info),
    }
