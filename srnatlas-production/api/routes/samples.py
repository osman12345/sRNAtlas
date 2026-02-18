"""
Sample management API routes.

Handles sample file uploads, listing, retrieval, and deletion.
"""

import logging
import os
from uuid import UUID

from fastapi import APIRouter, Depends, File, HTTPException, Query, UploadFile, status
from sqlalchemy.orm import Session

from config import get_settings
from api.deps import get_db, get_settings_dep
from api.models.database import Sample
from api.schemas.jobs import SampleCreate, SampleResponse

logger = logging.getLogger(__name__)

router = APIRouter(prefix="/api/samples", tags=["Samples"])

# Data upload directory
UPLOAD_DIR = "data/uploads"


def ensure_upload_dir():
    """Ensure upload directory exists."""
    os.makedirs(UPLOAD_DIR, exist_ok=True)


@router.post(
    "/upload",
    response_model=SampleResponse,
    status_code=status.HTTP_201_CREATED,
    summary="Upload a FASTQ sample file",
)
async def upload_sample(
    file: UploadFile = File(..., description="FASTQ file to upload"),
    name: str = Query(..., min_length=1, max_length=255, description="Sample name"),
    db: Session = Depends(get_db),
    settings = Depends(get_settings_dep),
) -> SampleResponse:
    """
    Upload a FASTQ file and create a sample record in the database.

    Args:
        file: FASTQ file to upload.
        name: Name for the sample.
        db: Database session.
        settings: Application settings.

    Returns:
        SampleResponse: Created sample details.

    Raises:
        HTTPException: If upload or database operation fails.
    """
    try:
        ensure_upload_dir()

        # Validate file size
        max_size = settings.pipeline.max_upload_size_mb * 1024 * 1024
        contents = await file.read()

        if len(contents) > max_size:
            raise HTTPException(
                status_code=status.HTTP_413_PAYLOAD_TOO_LARGE,
                detail=f"File size exceeds maximum allowed: {settings.pipeline.max_upload_size_mb}MB",
            )

        # Save file to disk
        file_path = os.path.join(UPLOAD_DIR, file.filename)
        os.makedirs(os.path.dirname(file_path), exist_ok=True)

        with open(file_path, "wb") as f:
            f.write(contents)

        logger.info(f"Uploaded file: {file_path}")

        # Create sample record in database
        sample = Sample(
            name=name,
            fastq_path=file_path,
            metadata_={"original_filename": file.filename, "size_bytes": len(contents)},
        )

        db.add(sample)
        db.commit()
        db.refresh(sample)

        logger.info(f"Created sample: {sample.id} (name={name})")

        return SampleResponse.model_validate(sample)

    except HTTPException:
        raise
    except Exception as e:
        logger.error(f"Failed to upload sample: {e}")
        raise HTTPException(
            status_code=status.HTTP_500_INTERNAL_SERVER_ERROR,
            detail="Failed to upload sample",
        )


@router.get(
    "/",
    response_model=list[SampleResponse],
    summary="List all samples",
)
async def list_samples(
    skip: int = Query(0, ge=0, description="Number of records to skip"),
    limit: int = Query(20, ge=1, le=100, description="Maximum records to return"),
    db: Session = Depends(get_db),
) -> list[SampleResponse]:
    """
    List all samples with pagination.

    Args:
        skip: Number of records to skip (pagination).
        limit: Maximum records to return (pagination).
        db: Database session.

    Returns:
        list[SampleResponse]: List of samples.

    Raises:
        HTTPException: If listing fails.
    """
    try:
        samples = (
            db.query(Sample)
            .order_by(Sample.created_at.desc())
            .offset(skip)
            .limit(limit)
            .all()
        )

        logger.debug(f"Listed {len(samples)} samples")

        return [SampleResponse.model_validate(sample) for sample in samples]

    except Exception as e:
        logger.error(f"Failed to list samples: {e}")
        raise HTTPException(
            status_code=status.HTTP_500_INTERNAL_SERVER_ERROR,
            detail="Failed to list samples",
        )


@router.get(
    "/{sample_id}",
    response_model=SampleResponse,
    summary="Get sample details",
)
async def get_sample(
    sample_id: UUID,
    db: Session = Depends(get_db),
) -> SampleResponse:
    """
    Get detailed information about a specific sample.

    Args:
        sample_id: ID of the sample to retrieve.
        db: Database session.

    Returns:
        SampleResponse: Sample details.

    Raises:
        HTTPException: If sample not found.
    """
    try:
        sample = db.query(Sample).filter(Sample.id == sample_id).first()

        if not sample:
            raise HTTPException(
                status_code=status.HTTP_404_NOT_FOUND,
                detail=f"Sample not found: {sample_id}",
            )

        logger.debug(f"Retrieved sample: {sample_id}")

        return SampleResponse.model_validate(sample)

    except HTTPException:
        raise
    except Exception as e:
        logger.error(f"Failed to get sample {sample_id}: {e}")
        raise HTTPException(
            status_code=status.HTTP_500_INTERNAL_SERVER_ERROR,
            detail="Failed to retrieve sample",
        )


@router.delete(
    "/{sample_id}",
    status_code=status.HTTP_204_NO_CONTENT,
    summary="Delete a sample",
)
async def delete_sample(
    sample_id: UUID,
    db: Session = Depends(get_db),
) -> None:
    """
    Delete a sample and remove its associated file.

    Args:
        sample_id: ID of the sample to delete.
        db: Database session.

    Raises:
        HTTPException: If sample not found or deletion fails.
    """
    try:
        sample = db.query(Sample).filter(Sample.id == sample_id).first()

        if not sample:
            raise HTTPException(
                status_code=status.HTTP_404_NOT_FOUND,
                detail=f"Sample not found: {sample_id}",
            )

        # Delete file from disk
        if os.path.exists(sample.fastq_path):
            try:
                os.remove(sample.fastq_path)
                logger.info(f"Deleted sample file: {sample.fastq_path}")
            except Exception as e:
                logger.warning(f"Failed to delete sample file {sample.fastq_path}: {e}")

        # Delete from database
        db.delete(sample)
        db.commit()

        logger.info(f"Deleted sample: {sample_id}")

    except HTTPException:
        raise
    except Exception as e:
        logger.error(f"Failed to delete sample {sample_id}: {e}")
        raise HTTPException(
            status_code=status.HTTP_500_INTERNAL_SERVER_ERROR,
            detail="Failed to delete sample",
        )
