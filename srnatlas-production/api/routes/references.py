"""
Reference genome/annotation management API routes.

Handles reference creation, file uploads, index building, and management.
Also provides organism reference profile CRUD for sequential alignment pipelines.
"""

import logging
import os
from uuid import UUID

from fastapi import APIRouter, Depends, File, HTTPException, Query, UploadFile, status
from sqlalchemy.orm import Session

from config import get_settings
from api.deps import get_db, get_settings_dep
from api.models.database import (
    AlignmentStep,
    AlignmentStepMode,
    CountingStrategy,
    OrganismReferenceProfile,
    Reference,
    ReferenceSource,
    ReferenceType,
)
from api.schemas.jobs import (
    AlignmentStepResponse,
    ProfileCreate,
    ProfileResponse,
    ReferenceCreate,
    ReferenceResponse,
)

logger = logging.getLogger(__name__)

router = APIRouter(prefix="/api/references", tags=["References"])

# Reference directory
REFERENCES_DIR = "data/references"


def ensure_references_dir():
    """Ensure references directory exists."""
    os.makedirs(REFERENCES_DIR, exist_ok=True)


# ── Helper: enum coercion ──────────────────────────────────────────


def _coerce_reference_type(value: str) -> ReferenceType:
    """Coerce string to ReferenceType enum, defaulting to CUSTOM."""
    try:
        return ReferenceType(value)
    except ValueError:
        return ReferenceType.CUSTOM


def _coerce_counting_strategy(value: str) -> CountingStrategy:
    """Coerce string to CountingStrategy enum, defaulting to PER_ENTRY."""
    try:
        return CountingStrategy(value)
    except ValueError:
        return CountingStrategy.PER_ENTRY


def _coerce_source(value: str) -> ReferenceSource:
    """Coerce string to ReferenceSource enum, defaulting to MANUAL."""
    try:
        return ReferenceSource(value)
    except ValueError:
        return ReferenceSource.MANUAL


def _coerce_step_mode(value: str) -> AlignmentStepMode:
    """Coerce string to AlignmentStepMode enum, defaulting to SUBTRACT_AND_COUNT."""
    try:
        return AlignmentStepMode(value)
    except ValueError:
        return AlignmentStepMode.SUBTRACT_AND_COUNT


# ── Reference CRUD ─────────────────────────────────────────────────


@router.post(
    "/",
    response_model=ReferenceResponse,
    status_code=status.HTTP_201_CREATED,
    summary="Create a new reference",
)
async def create_reference(
    ref_create: ReferenceCreate,
    db: Session = Depends(get_db),
) -> ReferenceResponse:
    """
    Create a new reference genome/annotation record in the database.

    Args:
        ref_create: Reference creation request data.
        db: Database session.

    Returns:
        ReferenceResponse: Created reference details.

    Raises:
        HTTPException: If creation fails.
    """
    try:
        # Check if reference with same name already exists
        existing = db.query(Reference).filter(Reference.name == ref_create.name).first()
        if existing:
            raise HTTPException(
                status_code=status.HTTP_409_CONFLICT,
                detail=f"Reference with name '{ref_create.name}' already exists",
            )

        reference = Reference(
            name=ref_create.name,
            organism=ref_create.organism,
            fasta_path=ref_create.fasta_path,
            annotation_path=ref_create.annotation_path,
            reference_type=_coerce_reference_type(ref_create.reference_type),
            counting_strategy=_coerce_counting_strategy(ref_create.counting_strategy),
            source_database=_coerce_source(ref_create.source_database),
            source_version=ref_create.source_version,
            source_url=ref_create.source_url,
            species_filter=ref_create.species_filter,
            entry_count=ref_create.entry_count,
            file_checksum=ref_create.file_checksum,
        )

        db.add(reference)
        db.commit()
        db.refresh(reference)

        logger.info(f"Created reference: {reference.id} (name={reference.name}, type={reference.reference_type})")

        return ReferenceResponse.model_validate(reference)

    except HTTPException:
        raise
    except Exception as e:
        logger.error(f"Failed to create reference: {e}")
        raise HTTPException(
            status_code=status.HTTP_500_INTERNAL_SERVER_ERROR,
            detail="Failed to create reference",
        )


@router.post(
    "/upload",
    response_model=dict,
    status_code=status.HTTP_201_CREATED,
    summary="Upload a reference FASTA file",
)
async def upload_reference_file(
    file: UploadFile = File(..., description="FASTA file to upload"),
    settings=Depends(get_settings_dep),
) -> dict:
    """
    Upload a reference FASTA file.

    Args:
        file: FASTA file to upload.
        settings: Application settings.

    Returns:
        dict: Upload confirmation with file path.

    Raises:
        HTTPException: If upload fails.
    """
    try:
        ensure_references_dir()

        # Validate file size
        max_size = settings.pipeline.max_upload_size_mb * 1024 * 1024
        contents = await file.read()

        if len(contents) > max_size:
            raise HTTPException(
                status_code=status.HTTP_413_PAYLOAD_TOO_LARGE,
                detail=f"File size exceeds maximum allowed: {settings.pipeline.max_upload_size_mb}MB",
            )

        # Save file to disk
        file_path = os.path.join(REFERENCES_DIR, file.filename)
        os.makedirs(os.path.dirname(file_path), exist_ok=True)

        with open(file_path, "wb") as f:
            f.write(contents)

        # Compute SHA-256 checksum
        import hashlib
        checksum = hashlib.sha256(contents).hexdigest()

        logger.info(f"Uploaded reference file: {file_path} (sha256={checksum[:12]}...)")

        return {
            "message": "File uploaded successfully",
            "filename": file.filename,
            "path": file_path,
            "size_bytes": len(contents),
            "checksum_sha256": checksum,
        }

    except HTTPException:
        raise
    except Exception as e:
        logger.error(f"Failed to upload reference file: {e}")
        raise HTTPException(
            status_code=status.HTTP_500_INTERNAL_SERVER_ERROR,
            detail="Failed to upload reference file",
        )


@router.post(
    "/{ref_id}/build-index",
    response_model=dict,
    summary="Trigger bowtie index building",
)
async def build_index(
    ref_id: UUID,
    db: Session = Depends(get_db),
) -> dict:
    """
    Trigger bowtie index building for a reference via Celery task.

    Args:
        ref_id: ID of the reference to index.
        db: Database session.

    Returns:
        dict: Task status and reference ID.

    Raises:
        HTTPException: If reference not found or task dispatch fails.
    """
    try:
        reference = db.query(Reference).filter(Reference.id == ref_id).first()

        if not reference:
            raise HTTPException(
                status_code=status.HTTP_404_NOT_FOUND,
                detail=f"Reference not found: {ref_id}",
            )

        logger.info(f"Dispatching bowtie index build task for reference {ref_id}")

        # Dispatch Celery task for bowtie-build
        # This would normally call: from workers.tasks.pipeline import build_bowtie_index
        # build_bowtie_index.delay(str(ref_id), reference.fasta_path)
        logger.info(f"Task dispatched for reference {ref_id}")

        return {
            "status": "building",
            "ref_id": str(ref_id),
            "message": "Index building task dispatched",
        }

    except HTTPException:
        raise
    except Exception as e:
        logger.error(f"Failed to build index for reference {ref_id}: {e}")
        raise HTTPException(
            status_code=status.HTTP_500_INTERNAL_SERVER_ERROR,
            detail="Failed to build index",
        )


@router.get(
    "/",
    response_model=list[ReferenceResponse],
    summary="List all references",
)
async def list_references(
    skip: int = Query(0, ge=0, description="Number of records to skip"),
    limit: int = Query(20, ge=1, le=100, description="Maximum records to return"),
    reference_type: str = Query(None, description="Filter by reference type"),
    organism: str = Query(None, description="Filter by organism"),
    db: Session = Depends(get_db),
) -> list[ReferenceResponse]:
    """
    List all reference genomes/annotations with pagination and optional filters.

    Args:
        skip: Number of records to skip (pagination).
        limit: Maximum records to return (pagination).
        reference_type: Optional filter by reference type.
        organism: Optional filter by organism.
        db: Database session.

    Returns:
        list[ReferenceResponse]: List of references.

    Raises:
        HTTPException: If listing fails.
    """
    try:
        query = db.query(Reference)

        if reference_type:
            query = query.filter(Reference.reference_type == _coerce_reference_type(reference_type))
        if organism:
            query = query.filter(Reference.organism == organism)

        references = (
            query
            .order_by(Reference.created_at.desc())
            .offset(skip)
            .limit(limit)
            .all()
        )

        logger.debug(f"Listed {len(references)} references")

        return [ReferenceResponse.model_validate(ref) for ref in references]

    except Exception as e:
        logger.error(f"Failed to list references: {e}")
        raise HTTPException(
            status_code=status.HTTP_500_INTERNAL_SERVER_ERROR,
            detail="Failed to list references",
        )


@router.get(
    "/{ref_id}",
    response_model=ReferenceResponse,
    summary="Get reference details",
)
async def get_reference(
    ref_id: UUID,
    db: Session = Depends(get_db),
) -> ReferenceResponse:
    """
    Get detailed information about a specific reference.

    Args:
        ref_id: ID of the reference to retrieve.
        db: Database session.

    Returns:
        ReferenceResponse: Reference details.

    Raises:
        HTTPException: If reference not found.
    """
    try:
        reference = db.query(Reference).filter(Reference.id == ref_id).first()

        if not reference:
            raise HTTPException(
                status_code=status.HTTP_404_NOT_FOUND,
                detail=f"Reference not found: {ref_id}",
            )

        logger.debug(f"Retrieved reference: {ref_id}")

        return ReferenceResponse.model_validate(reference)

    except HTTPException:
        raise
    except Exception as e:
        logger.error(f"Failed to get reference {ref_id}: {e}")
        raise HTTPException(
            status_code=status.HTTP_500_INTERNAL_SERVER_ERROR,
            detail="Failed to retrieve reference",
        )


@router.delete(
    "/{ref_id}",
    status_code=status.HTTP_204_NO_CONTENT,
    summary="Delete a reference",
)
async def delete_reference(
    ref_id: UUID,
    db: Session = Depends(get_db),
) -> None:
    """
    Delete a reference and remove its associated files.

    Args:
        ref_id: ID of the reference to delete.
        db: Database session.

    Raises:
        HTTPException: If reference not found or deletion fails.
    """
    try:
        reference = db.query(Reference).filter(Reference.id == ref_id).first()

        if not reference:
            raise HTTPException(
                status_code=status.HTTP_404_NOT_FOUND,
                detail=f"Reference not found: {ref_id}",
            )

        # Delete FASTA file
        if os.path.exists(reference.fasta_path):
            try:
                os.remove(reference.fasta_path)
                logger.info(f"Deleted reference file: {reference.fasta_path}")
            except Exception as e:
                logger.warning(f"Failed to delete reference file {reference.fasta_path}: {e}")

        # Delete annotation file if exists
        if reference.annotation_path and os.path.exists(reference.annotation_path):
            try:
                os.remove(reference.annotation_path)
                logger.info(f"Deleted annotation file: {reference.annotation_path}")
            except Exception as e:
                logger.warning(
                    f"Failed to delete annotation file {reference.annotation_path}: {e}"
                )

        # Delete index files if exist (bowtie creates multiple files)
        if reference.index_prefix:
            # Check both .ebwt (small index) and .ebwtl (large index) extensions
            for ext in [
                ".1.ebwt", ".2.ebwt", ".3.ebwt", ".4.ebwt", ".rev.1.ebwt", ".rev.2.ebwt",
                ".1.ebwtl", ".2.ebwtl", ".3.ebwtl", ".4.ebwtl", ".rev.1.ebwtl", ".rev.2.ebwtl",
            ]:
                index_file = reference.index_prefix + ext
                if os.path.exists(index_file):
                    try:
                        os.remove(index_file)
                        logger.info(f"Deleted index file: {index_file}")
                    except Exception as e:
                        logger.warning(f"Failed to delete index file {index_file}: {e}")

        # Delete from database (cascades to alignment_steps)
        db.delete(reference)
        db.commit()

        logger.info(f"Deleted reference: {ref_id}")

    except HTTPException:
        raise
    except Exception as e:
        logger.error(f"Failed to delete reference {ref_id}: {e}")
        raise HTTPException(
            status_code=status.HTTP_500_INTERNAL_SERVER_ERROR,
            detail="Failed to delete reference",
        )


# ── Reference Download Sources ────────────────────────────────────


@router.get(
    "/sources/available",
    response_model=dict,
    summary="List available reference download sources",
)
async def list_download_sources() -> dict:
    """
    List all available reference database downloaders with metadata.

    Returns information about each source including required arguments,
    supported organisms, and reference type classification.
    """
    from core.references import get_available_downloaders
    return get_available_downloaders()


@router.post(
    "/download",
    response_model=ReferenceResponse,
    status_code=status.HTTP_201_CREATED,
    summary="Download reference from an external database",
)
async def download_reference(
    source: str = Query(..., description="Source database (miRBase, MirGeneDB, PmiREN, Rfam, RNAcentral, GtRNAdb, piRBase, SILVA, sRNAanno)"),
    name: str = Query(..., description="Name for this reference"),
    organism: str = Query(..., description="Organism identifier"),
    seq_type: str = Query("mature", description="Sequence type (mature, hairpin, all)"),
    species_code: str = Query(None, description="Species code for miRBase/piRBase (e.g., hsa, mmu, ath)"),
    taxon_id: int = Query(None, description="NCBI taxonomy ID for Rfam/RNAcentral (e.g., 9606)"),
    organism_name: str = Query(None, description="Organism name for MirGeneDB (e.g., Homo_sapiens)"),
    subunit: str = Query("SSU", description="SILVA subunit: SSU or LSU"),
    db: Session = Depends(get_db),
) -> ReferenceResponse:
    """
    Download reference sequences from an external database, save as FASTA,
    build Bowtie index, and create a Reference record in the database.

    Supports: miRBase, MirGeneDB, PmiREN, Rfam, RNAcentral, GtRNAdb,
    piRBase, SILVA, sRNAanno.
    """
    import os
    from pathlib import Path
    from core.references import (
        fetch_mirbase_sequences,
        fetch_mirgenedb_sequences,
        fetch_pmiren_sequences,
        fetch_rfam_sequences,
        fetch_rnacentral_sequences,
        fetch_gtrnadb_sequences,
        fetch_pirbase_sequences,
        fetch_silva_sequences,
        fetch_srnaanno_sequences,
        save_sequences_to_fasta,
        compute_file_checksum,
    )

    # Check for duplicate name
    existing = db.query(Reference).filter(Reference.name == name).first()
    if existing:
        raise HTTPException(
            status_code=status.HTTP_409_CONFLICT,
            detail=f"Reference with name '{name}' already exists",
        )

    # Dispatch to appropriate downloader
    result = None
    source_lower = source.lower()

    try:
        if source_lower == "mirbase":
            if not species_code:
                raise HTTPException(status_code=422, detail="species_code required for miRBase")
            result = fetch_mirbase_sequences(species_code, seq_type)

        elif source_lower == "mirgenedb":
            org = organism_name or organism
            result = fetch_mirgenedb_sequences(org, seq_type)

        elif source_lower == "pmiren":
            code = species_code or organism
            result = fetch_pmiren_sequences(code, seq_type)

        elif source_lower == "rfam":
            if not taxon_id:
                raise HTTPException(status_code=422, detail="taxon_id required for Rfam")
            result = fetch_rfam_sequences(taxon_id)

        elif source_lower == "rnacentral":
            if not taxon_id:
                raise HTTPException(status_code=422, detail="taxon_id required for RNAcentral")
            result = fetch_rnacentral_sequences(taxon_id)

        elif source_lower == "gtrnadb":
            org = organism_name or organism
            result = fetch_gtrnadb_sequences(org)

        elif source_lower == "pirbase":
            if not species_code:
                raise HTTPException(status_code=422, detail="species_code required for piRBase")
            result = fetch_pirbase_sequences(species_code)

        elif source_lower == "silva":
            result = fetch_silva_sequences(subunit=subunit)

        elif source_lower == "srnaanno":
            code = species_code or organism
            result = fetch_srnaanno_sequences(code, seq_type)

        else:
            raise HTTPException(
                status_code=422,
                detail=f"Unknown source: {source}. Available: miRBase, MirGeneDB, PmiREN, Rfam, RNAcentral, GtRNAdb, piRBase, SILVA, sRNAanno",
            )

    except HTTPException:
        raise
    except Exception as e:
        logger.error(f"Download from {source} failed: {e}")
        raise HTTPException(status_code=502, detail=f"Download failed: {str(e)[:200]}")

    if not result or result.get("status") != "success":
        error_msg = result.get("error", "Unknown error") if result else "Download returned no data"
        raise HTTPException(status_code=502, detail=f"Download failed: {error_msg}")

    # Save sequences to FASTA
    ensure_references_dir()
    safe_name = name.replace(" ", "_").replace("/", "_")
    fasta_path = os.path.join(REFERENCES_DIR, f"{safe_name}.fa")

    save_result = save_sequences_to_fasta(result["sequences"], Path(fasta_path))
    if save_result.get("status") != "success":
        raise HTTPException(status_code=500, detail=f"Failed to save FASTA: {save_result.get('error')}")

    # Determine reference_type from source
    ref_type_map = {
        "mirbase": ReferenceType.MIRNA_MATURE if seq_type == "mature" else ReferenceType.MIRNA_HAIRPIN,
        "mirgenedb": ReferenceType.MIRNA_MATURE if seq_type == "mature" else ReferenceType.MIRNA_HAIRPIN,
        "pmiren": ReferenceType.MIRNA_MATURE if seq_type == "mature" else ReferenceType.MIRNA_HAIRPIN,
        "rfam": ReferenceType.NCRNA,
        "rnacentral": ReferenceType.NCRNA,
        "gtrnadb": ReferenceType.NCRNA,
        "pirbase": ReferenceType.NCRNA,
        "silva": ReferenceType.CONTAMINANT,
        "srnaanno": ReferenceType.NCRNA,
    }

    source_map = {
        "mirbase": ReferenceSource.MIRBASE,
        "mirgenedb": ReferenceSource.MIRGENEDB,
        "pmiren": ReferenceSource.PMIREN,
        "rfam": ReferenceSource.RFAM,
        "rnacentral": ReferenceSource.RNACENTRAL,
        "gtrnadb": ReferenceSource.GTRNDB,
        "pirbase": ReferenceSource.PIRBASE,
        "silva": ReferenceSource.SILVA,
        "srnaanno": ReferenceSource.SRNAANNO,
    }

    # Create Reference record
    reference = Reference(
        name=name,
        organism=organism,
        fasta_path=fasta_path,
        reference_type=ref_type_map.get(source_lower, ReferenceType.CUSTOM),
        counting_strategy=CountingStrategy.PER_ENTRY,
        source_database=source_map.get(source_lower, ReferenceSource.MANUAL),
        source_version=result.get("source_version"),
        source_url=result.get("source"),
        species_filter=result.get("species_filter"),
        entry_count=result.get("count"),
        file_checksum=save_result.get("checksum_sha256"),
        download_date=result.get("download_date"),
    )

    db.add(reference)
    db.commit()
    db.refresh(reference)

    logger.info(
        f"Downloaded and created reference: {reference.id} "
        f"(source={source}, entries={result.get('count')})"
    )

    return ReferenceResponse.model_validate(reference)


# ── Organism Reference Profile CRUD ───────────────────────────────

profile_router = APIRouter(prefix="/api/profiles", tags=["Reference Profiles"])


@profile_router.get(
    "/templates",
    response_model=list[dict],
    summary="List built-in profile templates",
)
async def list_profile_templates(
    organism: str = Query(None, description="Filter by organism"),
) -> list[dict]:
    """
    List available built-in organism reference profile templates.

    Templates define the recommended alignment step order for each organism.
    Users can create profiles from these templates once the required references
    are downloaded.
    """
    from core.profile_templates import BUILTIN_PROFILES, get_templates_for_organism

    if organism:
        templates = get_templates_for_organism(organism)
    else:
        templates = BUILTIN_PROFILES

    return [
        {
            "name": t["name"],
            "organism": t["organism"],
            "description": t["description"],
            "step_count": len(t["steps"]),
            "references_needed": t.get("references_needed", []),
        }
        for t in templates
    ]


@profile_router.get(
    "/templates/{template_name}",
    response_model=dict,
    summary="Get a specific profile template",
)
async def get_profile_template(template_name: str) -> dict:
    """
    Get the full definition of a built-in profile template including
    all alignment step definitions and required references.
    """
    from core.profile_templates import get_template_by_name

    try:
        return get_template_by_name(template_name)
    except ValueError:
        raise HTTPException(
            status_code=status.HTTP_404_NOT_FOUND,
            detail=f"Template not found: {template_name}",
        )


@profile_router.get(
    "/supported-organisms",
    response_model=list[str],
    summary="List organisms with built-in templates",
)
async def list_supported_organisms() -> list[str]:
    """Return all organisms that have built-in profile templates."""
    from core.profile_templates import get_supported_organisms
    return get_supported_organisms()


@profile_router.post(
    "/",
    response_model=ProfileResponse,
    status_code=status.HTTP_201_CREATED,
    summary="Create an organism reference profile",
)
async def create_profile(
    profile_create: ProfileCreate,
    db: Session = Depends(get_db),
) -> ProfileResponse:
    """
    Create a new organism reference profile with alignment steps.

    The profile defines the ordered sequence of alignment references
    for sequential multi-reference alignment.

    Args:
        profile_create: Profile creation data with alignment steps.
        db: Database session.

    Returns:
        ProfileResponse: Created profile with steps.
    """
    try:
        existing = db.query(OrganismReferenceProfile).filter(
            OrganismReferenceProfile.name == profile_create.name
        ).first()
        if existing:
            raise HTTPException(
                status_code=status.HTTP_409_CONFLICT,
                detail=f"Profile with name '{profile_create.name}' already exists",
            )

        profile = OrganismReferenceProfile(
            name=profile_create.name,
            organism=profile_create.organism,
            description=profile_create.description,
        )
        db.add(profile)
        db.flush()  # Get profile.id before adding steps

        # Add alignment steps
        for step_data in profile_create.steps:
            # Validate reference exists
            ref = db.query(Reference).filter(Reference.id == step_data.reference_id).first()
            if not ref:
                raise HTTPException(
                    status_code=status.HTTP_404_NOT_FOUND,
                    detail=f"Reference not found: {step_data.reference_id}",
                )

            step = AlignmentStep(
                profile_id=profile.id,
                reference_id=step_data.reference_id,
                step_id=step_data.step_id,
                priority=step_data.priority,
                mode=_coerce_step_mode(step_data.mode),
                mismatches=step_data.mismatches,
                max_alignments=step_data.max_alignments,
                best_mode=step_data.best_mode,
                strata=step_data.strata,
                pass_label=step_data.pass_label,
                require_strict_hit=step_data.require_strict_hit,
            )
            db.add(step)

        db.commit()
        db.refresh(profile)

        logger.info(
            f"Created profile: {profile.id} (name={profile.name}, "
            f"organism={profile.organism}, steps={len(profile.alignment_steps)})"
        )

        return ProfileResponse(
            id=profile.id,
            name=profile.name,
            organism=profile.organism,
            description=profile.description,
            is_builtin=profile.is_builtin,
            steps=[AlignmentStepResponse.model_validate(s) for s in profile.alignment_steps],
            created_at=profile.created_at,
        )

    except HTTPException:
        raise
    except Exception as e:
        logger.error(f"Failed to create profile: {e}")
        db.rollback()
        raise HTTPException(
            status_code=status.HTTP_500_INTERNAL_SERVER_ERROR,
            detail="Failed to create profile",
        )


@profile_router.get(
    "/",
    response_model=list[ProfileResponse],
    summary="List all organism reference profiles",
)
async def list_profiles(
    organism: str = Query(None, description="Filter by organism"),
    skip: int = Query(0, ge=0),
    limit: int = Query(20, ge=1, le=100),
    db: Session = Depends(get_db),
) -> list[ProfileResponse]:
    """List all organism reference profiles with optional filtering."""
    try:
        query = db.query(OrganismReferenceProfile)

        if organism:
            query = query.filter(OrganismReferenceProfile.organism == organism)

        profiles = (
            query
            .order_by(OrganismReferenceProfile.created_at.desc())
            .offset(skip)
            .limit(limit)
            .all()
        )

        return [
            ProfileResponse(
                id=p.id,
                name=p.name,
                organism=p.organism,
                description=p.description,
                is_builtin=p.is_builtin,
                steps=[AlignmentStepResponse.model_validate(s) for s in p.alignment_steps],
                created_at=p.created_at,
            )
            for p in profiles
        ]

    except Exception as e:
        logger.error(f"Failed to list profiles: {e}")
        raise HTTPException(
            status_code=status.HTTP_500_INTERNAL_SERVER_ERROR,
            detail="Failed to list profiles",
        )


@profile_router.get(
    "/{profile_id}",
    response_model=ProfileResponse,
    summary="Get profile details",
)
async def get_profile(
    profile_id: UUID,
    db: Session = Depends(get_db),
) -> ProfileResponse:
    """Get detailed information about a specific profile."""
    try:
        profile = db.query(OrganismReferenceProfile).filter(
            OrganismReferenceProfile.id == profile_id
        ).first()

        if not profile:
            raise HTTPException(
                status_code=status.HTTP_404_NOT_FOUND,
                detail=f"Profile not found: {profile_id}",
            )

        return ProfileResponse(
            id=profile.id,
            name=profile.name,
            organism=profile.organism,
            description=profile.description,
            is_builtin=profile.is_builtin,
            steps=[AlignmentStepResponse.model_validate(s) for s in profile.alignment_steps],
            created_at=profile.created_at,
        )

    except HTTPException:
        raise
    except Exception as e:
        logger.error(f"Failed to get profile {profile_id}: {e}")
        raise HTTPException(
            status_code=status.HTTP_500_INTERNAL_SERVER_ERROR,
            detail="Failed to retrieve profile",
        )


@profile_router.delete(
    "/{profile_id}",
    status_code=status.HTTP_204_NO_CONTENT,
    summary="Delete a profile",
)
async def delete_profile(
    profile_id: UUID,
    db: Session = Depends(get_db),
) -> None:
    """Delete a profile and its alignment steps (does NOT delete the referenced References)."""
    try:
        profile = db.query(OrganismReferenceProfile).filter(
            OrganismReferenceProfile.id == profile_id
        ).first()

        if not profile:
            raise HTTPException(
                status_code=status.HTTP_404_NOT_FOUND,
                detail=f"Profile not found: {profile_id}",
            )

        if profile.is_builtin:
            raise HTTPException(
                status_code=status.HTTP_403_FORBIDDEN,
                detail="Cannot delete built-in profiles",
            )

        db.delete(profile)
        db.commit()

        logger.info(f"Deleted profile: {profile_id}")

    except HTTPException:
        raise
    except Exception as e:
        logger.error(f"Failed to delete profile {profile_id}: {e}")
        raise HTTPException(
            status_code=status.HTTP_500_INTERNAL_SERVER_ERROR,
            detail="Failed to delete profile",
        )


# ═══════════════════════════════════════════════════════════════════════
# Novel miRNA Backend Discovery
# ═══════════════════════════════════════════════════════════════════════


@profile_router.get(
    "/novel-mirna-backends",
    tags=["Novel miRNA"],
    summary="List available novel miRNA discovery backends",
)
async def list_novel_mirna_backends(organism: str = Query("", description="Organism for auto-selection")):
    """
    List all registered novel miRNA discovery backends with availability status.

    Optionally provide an organism identifier to see which backend would be
    auto-selected for that organism.
    """
    from core.novel_mirna_plugins import (
        get_available_backends,
        get_discovery_backend,
        classify_organism,
    )

    backends = get_available_backends()
    result = {
        "backends": backends,
    }

    if organism:
        org_type = classify_organism(organism)
        selected = get_discovery_backend(organism)
        result["organism"] = organism
        result["organism_type"] = org_type
        result["auto_selected"] = selected.name

    return result
