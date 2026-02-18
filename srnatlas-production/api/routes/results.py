"""
Result download and summary API routes.

Handles result file downloads and aggregated summary retrieval.
"""

import logging
import os
from uuid import UUID

from fastapi import APIRouter, Depends, HTTPException, Query, status
from fastapi.responses import FileResponse
from sqlalchemy.orm import Session

from api.deps import get_db
from api.models.database import Result, Job
from api.schemas.jobs import ResultResponse

logger = logging.getLogger(__name__)

router = APIRouter(prefix="/api/results", tags=["Results"])


@router.get(
    "/{result_id}/download",
    summary="Download a result file",
)
async def download_result(
    result_id: UUID,
    db: Session = Depends(get_db),
):
    """
    Download a result file by ID.

    Args:
        result_id: ID of the result to download.
        db: Database session.

    Returns:
        FileResponse: The result file as a downloadable attachment.

    Raises:
        HTTPException: If result not found or file not accessible.
    """
    try:
        result = db.query(Result).filter(Result.id == result_id).first()

        if not result:
            raise HTTPException(
                status_code=status.HTTP_404_NOT_FOUND,
                detail=f"Result not found: {result_id}",
            )

        # Verify file exists
        if not os.path.exists(result.file_path):
            raise HTTPException(
                status_code=status.HTTP_410_GONE,
                detail=f"Result file not found: {result.file_path}",
            )

        logger.info(f"Downloading result: {result_id} from {result.file_path}")

        # Return file as download
        return FileResponse(
            path=result.file_path,
            filename=os.path.basename(result.file_path),
            media_type="application/octet-stream",
        )

    except HTTPException:
        raise
    except Exception as e:
        logger.error(f"Failed to download result {result_id}: {e}")
        raise HTTPException(
            status_code=status.HTTP_500_INTERNAL_SERVER_ERROR,
            detail="Failed to download result",
        )


@router.get(
    "/job/{job_id}/summary",
    response_model=dict,
    summary="Get aggregated result summary for a job",
)
async def get_job_results_summary(
    job_id: UUID,
    db: Session = Depends(get_db),
) -> dict:
    """
    Get an aggregated summary of all results for a job.

    This endpoint compiles all results, their summaries, and metadata into
    a single response for easy analysis and reporting.

    Args:
        job_id: ID of the job.
        db: Database session.

    Returns:
        dict: Aggregated summary including job info, result counts, and individual summaries.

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

        # Get all results for the job
        results = db.query(Result).filter(Result.job_id == job_id).all()

        # Group results by type
        results_by_type = {}
        for result in results:
            if result.result_type not in results_by_type:
                results_by_type[result.result_type] = []

            results_by_type[result.result_type].append(
                {
                    "id": str(result.id),
                    "file_path": result.file_path,
                    "summary": result.summary,
                    "created_at": result.created_at.isoformat(),
                }
            )

        # Build aggregated summary
        summary = {
            "job_id": str(job.id),
            "job_name": job.name,
            "job_status": job.status.value,
            "job_created_at": job.created_at.isoformat(),
            "job_started_at": job.started_at.isoformat() if job.started_at else None,
            "job_completed_at": job.completed_at.isoformat() if job.completed_at else None,
            "total_results": len(results),
            "results_by_type": results_by_type,
            "pipeline_config": job.pipeline_config,
            "error_message": job.error_message,
        }

        # Add result type statistics
        result_type_counts = {}
        for result_type, result_list in results_by_type.items():
            result_type_counts[result_type] = len(result_list)

        summary["result_type_counts"] = result_type_counts

        logger.info(f"Generated summary for job {job_id} with {len(results)} results")

        return summary

    except HTTPException:
        raise
    except Exception as e:
        logger.error(f"Failed to get summary for job {job_id}: {e}")
        raise HTTPException(
            status_code=status.HTTP_500_INTERNAL_SERVER_ERROR,
            detail="Failed to get job results summary",
        )


@router.get(
    "/",
    response_model=list[ResultResponse],
    summary="List all results",
)
async def list_results(
    result_type: str = Query(None, description="Filter by result type"),
    job_id: UUID = Query(None, description="Filter by job ID"),
    skip: int = Query(0, ge=0, description="Number of records to skip"),
    limit: int = Query(20, ge=1, le=100, description="Maximum records to return"),
    db: Session = Depends(get_db),
) -> list[ResultResponse]:
    """
    List all results with optional filtering by type or job.

    Args:
        result_type: Optional result type to filter by.
        job_id: Optional job ID to filter by.
        skip: Number of records to skip (pagination).
        limit: Maximum records to return (pagination).
        db: Database session.

    Returns:
        list[ResultResponse]: List of results.

    Raises:
        HTTPException: If listing fails.
    """
    try:
        query = db.query(Result)

        if result_type:
            query = query.filter(Result.result_type == result_type)

        if job_id:
            query = query.filter(Result.job_id == job_id)

        results = (
            query.order_by(Result.created_at.desc())
            .offset(skip)
            .limit(limit)
            .all()
        )

        logger.debug(f"Listed {len(results)} results")

        return [ResultResponse.model_validate(result) for result in results]

    except Exception as e:
        logger.error(f"Failed to list results: {e}")
        raise HTTPException(
            status_code=status.HTTP_500_INTERNAL_SERVER_ERROR,
            detail="Failed to list results",
        )


@router.get(
    "/{result_id}",
    response_model=ResultResponse,
    summary="Get result details",
)
async def get_result(
    result_id: UUID,
    db: Session = Depends(get_db),
) -> ResultResponse:
    """
    Get detailed information about a specific result.

    Args:
        result_id: ID of the result to retrieve.
        db: Database session.

    Returns:
        ResultResponse: Result details.

    Raises:
        HTTPException: If result not found.
    """
    try:
        result = db.query(Result).filter(Result.id == result_id).first()

        if not result:
            raise HTTPException(
                status_code=status.HTTP_404_NOT_FOUND,
                detail=f"Result not found: {result_id}",
            )

        logger.debug(f"Retrieved result: {result_id}")

        return ResultResponse.model_validate(result)

    except HTTPException:
        raise
    except Exception as e:
        logger.error(f"Failed to get result {result_id}: {e}")
        raise HTTPException(
            status_code=status.HTTP_500_INTERNAL_SERVER_ERROR,
            detail="Failed to retrieve result",
        )
