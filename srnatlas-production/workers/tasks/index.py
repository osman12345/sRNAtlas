"""
Celery task for building reference genome indexes.

Handles the asynchronous indexing of reference genomes required
for alignment operations in the pipeline.
"""

from uuid import UUID

from celery.utils.log import get_task_logger

from api.models.database import Reference
from workers.celery_app import app
from workers.tasks.utils import get_db_session, add_job_log

logger = get_task_logger(__name__)


@app.task(bind=True, name="workers.tasks.index.build_reference_index")
def build_reference_index(
    self,
    reference_id: str,
) -> dict:
    """
    Build alignment index for a reference genome.

    This task:
    1. Fetches the reference from the database
    2. Calls the core indexing function
    3. Updates the reference.index_prefix on success
    4. Reports progress via WebSocket

    Args:
        reference_id: Reference UUID as string

    Returns:
        dict with reference_id and index_prefix

    Raises:
        Exception: If indexing fails
    """
    session = None

    try:
        reference_id_uuid = UUID(reference_id)
        session = get_db_session()

        # Fetch reference from database
        reference = session.query(Reference).filter(
            Reference.id == reference_id_uuid
        ).first()

        if not reference:
            error_msg = f"Reference {reference_id} not found"
            logger.error(error_msg)
            raise ValueError(error_msg)

        logger.info(f"Starting index build for reference {reference.name}")
        self.update_state(
            state="PROGRESS",
            meta={
                "reference_id": reference_id,
                "reference_name": reference.name,
                "progress": 10,
            },
        )

        # Call core indexing function
        from core.references import build_reference_index as core_build_index

        index_prefix = core_build_index(
            genome_path=reference.fasta_path,
            annotation_path=reference.annotation_path,
            output_dir=None,  # Use default location
        )

        logger.info(f"Index build completed. Prefix: {index_prefix}")

        # Update reference in database
        reference.index_prefix = index_prefix
        session.commit()

        logger.info(f"Reference index updated in database: {index_prefix}")

        self.update_state(
            state="SUCCESS",
            meta={
                "reference_id": reference_id,
                "reference_name": reference.name,
                "index_prefix": index_prefix,
                "progress": 100,
            },
        )

        return {
            "reference_id": reference_id,
            "reference_name": reference.name,
            "index_prefix": index_prefix,
        }

    except Exception as error:
        logger.error(f"Index build failed: {str(error)}", exc_info=True)

        self.update_state(
            state="FAILURE",
            meta={
                "reference_id": reference_id,
                "error": str(error),
            },
        )

        raise

    finally:
        if session:
            session.close()
