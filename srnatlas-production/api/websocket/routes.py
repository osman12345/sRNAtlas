"""
WebSocket endpoint for real-time job status monitoring.

Provides live updates on job execution progress, checkpoints, and status changes.
"""

import asyncio
import logging
from typing import Optional
from uuid import UUID

from fastapi import APIRouter, WebSocket, WebSocketDisconnect, Depends, status
from sqlalchemy.orm import Session

from config import get_settings
from api.deps import get_db
from api.models.database import Job, JobStatus, ExecutionCheckpoint, CheckpointStatus
from api.websocket.manager import manager

logger = logging.getLogger(__name__)

router = APIRouter(prefix="/ws", tags=["WebSocket"])


def _calculate_progress(job: Job) -> float:
    """
    Calculate job progress as a percentage based on checkpoints.

    Args:
        job: The Job model instance.

    Returns:
        Progress percentage (0-100).
    """
    if not job.checkpoints:
        return 0.0

    completed_or_skipped = sum(
        1 for cp in job.checkpoints
        if cp.status in (CheckpointStatus.COMPLETED, CheckpointStatus.SKIPPED)
    )
    total = len(job.checkpoints)

    return (completed_or_skipped / total * 100) if total > 0 else 0.0


def _serialize_checkpoints(job: Job) -> list:
    """
    Serialize job checkpoints to JSON-serializable dicts.

    Args:
        job: The Job model instance.

    Returns:
        List of checkpoint dictionaries.
    """
    checkpoints = []
    for cp in job.checkpoints:
        checkpoints.append({
            "id": str(cp.id),
            "rule_name": cp.rule_name,
            "status": cp.status.value,
            "started_at": cp.started_at.isoformat() if cp.started_at else None,
            "completed_at": cp.completed_at.isoformat() if cp.completed_at else None,
        })
    return checkpoints


def _get_job_state(job: Job) -> dict:
    """
    Get the current state of a job as a serializable dict.

    Args:
        job: The Job model instance.

    Returns:
        Job state dictionary.
    """
    progress_pct = _calculate_progress(job)
    checkpoints = _serialize_checkpoints(job)

    return {
        "type": "job_update",
        "job_id": str(job.id),
        "status": job.status.value,
        "checkpoints": checkpoints,
        "progress_pct": round(progress_pct, 2),
        "created_at": job.created_at.isoformat(),
        "started_at": job.started_at.isoformat() if job.started_at else None,
        "completed_at": job.completed_at.isoformat() if job.completed_at else None,
        "error_message": job.error_message,
    }


@router.websocket("/ws/jobs/{job_id}")
async def websocket_job_endpoint(
    websocket: WebSocket,
    job_id: str,
    db: Session = Depends(get_db),
) -> None:
    """
    WebSocket endpoint for real-time job status monitoring.

    Accepts WebSocket connections and streams job updates including status changes,
    checkpoint progress, and error messages. Clients can send heartbeat/ping messages
    to keep the connection alive.

    Args:
        websocket: The WebSocket connection.
        job_id: The job ID to monitor.
        db: Database session for querying job data.

    Sends:
        - Initial job state on connection
        - Updated job state when checkpoints change
        - Heartbeat acknowledgments when client sends ping

    Message Format:
        {
            "type": "job_update",
            "job_id": str,
            "status": str,
            "checkpoints": [
                {
                    "id": str,
                    "rule_name": str,
                    "status": str,
                    "started_at": Optional[str],
                    "completed_at": Optional[str]
                }
            ],
            "progress_pct": float,
            "created_at": str,
            "started_at": Optional[str],
            "completed_at": Optional[str],
            "error_message": Optional[str]
        }
    """
    # Connect to manager
    await manager.connect(websocket, job_id)

    try:
        # Query job from database
        job = db.query(Job).filter(Job.id == UUID(job_id)).first()

        if not job:
            await websocket.send_json({
                "type": "error",
                "message": f"Job {job_id} not found"
            })
            await websocket.close(code=status.WS_1008_POLICY_VIOLATION)
            return

        # Send initial job state
        initial_state = _get_job_state(job)
        await websocket.send_json(initial_state)
        logger.info(f"Sent initial state for job {job_id}")

        # Track last checkpoint count to detect changes
        last_checkpoint_count = len(job.checkpoints)
        last_job_status = job.status

        # Listen for client messages and periodically poll for updates
        while True:
            try:
                # Use wait_for with timeout to allow periodic database polling
                # while still being responsive to client messages
                message = await asyncio.wait_for(
                    websocket.receive_json(),
                    timeout=5.0  # 5 second timeout for polling interval
                )

                # Handle client messages (heartbeat/ping)
                msg_type = message.get("type", "").lower()

                if msg_type == "ping":
                    await websocket.send_json({
                        "type": "pong",
                        "job_id": job_id
                    })
                    logger.debug(f"Heartbeat received for job {job_id}")

                elif msg_type == "get_state":
                    # Refresh job state from database
                    db.refresh(job)
                    current_state = _get_job_state(job)
                    await websocket.send_json(current_state)
                    logger.debug(f"State request for job {job_id}")

            except asyncio.TimeoutError:
                # Timeout from receive - check for updates in database
                db.refresh(job)

                # Check if job status changed
                if job.status != last_job_status:
                    logger.info(f"Job {job_id} status changed to {job.status.value}")
                    last_job_status = job.status

                # Check if checkpoints changed
                current_checkpoint_count = len(job.checkpoints)
                if current_checkpoint_count != last_checkpoint_count:
                    logger.info(f"Job {job_id} checkpoints updated: {current_checkpoint_count}")
                    last_checkpoint_count = current_checkpoint_count

                    # Send updated state
                    updated_state = _get_job_state(job)
                    await websocket.send_json(updated_state)

            except WebSocketDisconnect:
                await manager.disconnect(websocket, job_id)
                logger.info(f"Client disconnected from job {job_id}")
                break

    except Exception as e:
        logger.error(f"WebSocket error for job {job_id}: {e}", exc_info=True)
        await manager.disconnect(websocket, job_id)
        try:
            await websocket.close(code=status.WS_1011_SERVER_ERROR)
        except Exception:
            pass
