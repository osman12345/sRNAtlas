"""
File browser API routes.

Provides server-side file browsing for mounted host directories,
allowing the dashboard to browse and select FASTQ files, references, etc.
"""

import logging
import os
from pathlib import Path
from typing import Optional

from fastapi import APIRouter, HTTPException, Query, status

logger = logging.getLogger(__name__)

router = APIRouter(prefix="/api/files", tags=["Files"])

# Base directories that are allowed to be browsed
# These correspond to Docker volume mounts
ALLOWED_ROOTS = {
    "user": "/app/data/user",       # Mounted host data directory
    "uploads": "/app/data/uploads",  # Uploaded files
    "jobs": "/app/data/jobs",        # Job output data
}

# File extensions recognized as bioinformatics data
FASTQ_EXTENSIONS = {".fastq", ".fq", ".fastq.gz", ".fq.gz"}
FASTA_EXTENSIONS = {".fa", ".fasta", ".fna", ".fa.gz", ".fasta.gz"}
ANNOTATION_EXTENSIONS = {".gff", ".gff3", ".gtf", ".bed", ".gff.gz", ".gtf.gz"}
INDEX_EXTENSIONS = {".bt2", ".bt2l", ".ebwt"}


def _get_file_type(filename: str) -> str:
    """Classify file by extension."""
    lower = filename.lower()
    if any(lower.endswith(ext) for ext in FASTQ_EXTENSIONS):
        return "fastq"
    if any(lower.endswith(ext) for ext in FASTA_EXTENSIONS):
        return "fasta"
    if any(lower.endswith(ext) for ext in ANNOTATION_EXTENSIONS):
        return "annotation"
    if any(lower.endswith(ext) for ext in INDEX_EXTENSIONS):
        return "index"
    return "other"


def _safe_resolve(root: str, subpath: str) -> Path:
    """
    Resolve a subpath within a root directory, preventing path traversal.

    Raises:
        HTTPException: If the resolved path is outside the allowed root.
    """
    root_path = Path(root).resolve()
    target = (root_path / subpath).resolve()

    if not str(target).startswith(str(root_path)):
        raise HTTPException(
            status_code=status.HTTP_403_FORBIDDEN,
            detail="Path traversal not allowed",
        )
    return target


@router.get(
    "/browse",
    summary="Browse files in a mounted directory",
)
async def browse_files(
    root: str = Query("user", description="Root directory key: user, uploads, or jobs"),
    path: str = Query("", description="Subdirectory path relative to root"),
    filter_type: Optional[str] = Query(None, description="Filter by file type: fastq, fasta, annotation, or None for all"),
) -> dict:
    """
    List files and directories in a mounted volume.

    Returns a directory listing with file metadata (name, size, type, is_dir).
    Paths are relative to the selected root — no absolute paths are exposed.
    """
    if root not in ALLOWED_ROOTS:
        raise HTTPException(
            status_code=status.HTTP_400_BAD_REQUEST,
            detail=f"Invalid root. Choose from: {', '.join(ALLOWED_ROOTS.keys())}",
        )

    base_dir = ALLOWED_ROOTS[root]

    if not os.path.isdir(base_dir):
        return {
            "root": root,
            "path": path,
            "entries": [],
            "error": f"Directory not mounted. Set DATA_DIR in .env to mount your data directory.",
        }

    target = _safe_resolve(base_dir, path)

    if not target.is_dir():
        raise HTTPException(
            status_code=status.HTTP_404_NOT_FOUND,
            detail="Directory not found",
        )

    entries = []
    try:
        for entry in sorted(target.iterdir(), key=lambda e: (not e.is_dir(), e.name.lower())):
            # Skip hidden files
            if entry.name.startswith("."):
                continue

            is_dir = entry.is_dir()
            file_type = _get_file_type(entry.name) if not is_dir else "directory"

            # Apply filter
            if filter_type and not is_dir and file_type != filter_type:
                continue

            info = {
                "name": entry.name,
                "is_dir": is_dir,
                "type": file_type,
                "path": str(entry.relative_to(Path(base_dir).resolve())),
            }

            if not is_dir:
                try:
                    stat = entry.stat()
                    info["size"] = stat.st_size
                    info["size_human"] = _human_size(stat.st_size)
                except OSError:
                    info["size"] = 0
                    info["size_human"] = "—"

            entries.append(info)

    except PermissionError:
        raise HTTPException(
            status_code=status.HTTP_403_FORBIDDEN,
            detail="Permission denied reading directory",
        )

    # Build breadcrumb parts
    breadcrumbs = [{"name": root, "path": ""}]
    if path:
        parts = Path(path).parts
        for i, part in enumerate(parts):
            breadcrumbs.append({
                "name": part,
                "path": str(Path(*parts[: i + 1])),
            })

    return {
        "root": root,
        "path": path,
        "breadcrumbs": breadcrumbs,
        "entries": entries,
    }


@router.get(
    "/validate",
    summary="Validate that a file exists and return metadata",
)
async def validate_file(
    root: str = Query("user", description="Root directory key"),
    path: str = Query(..., description="File path relative to root"),
) -> dict:
    """
    Check if a file exists in a mounted volume and return its metadata.
    """
    if root not in ALLOWED_ROOTS:
        raise HTTPException(
            status_code=status.HTTP_400_BAD_REQUEST,
            detail=f"Invalid root. Choose from: {', '.join(ALLOWED_ROOTS.keys())}",
        )

    base_dir = ALLOWED_ROOTS[root]
    target = _safe_resolve(base_dir, path)

    if not target.exists():
        return {"exists": False, "path": path}

    try:
        stat = target.stat()
        return {
            "exists": True,
            "path": path,
            "name": target.name,
            "is_dir": target.is_dir(),
            "type": _get_file_type(target.name),
            "size": stat.st_size,
            "size_human": _human_size(stat.st_size),
        }
    except OSError as e:
        return {"exists": False, "path": path, "error": str(e)}


def _human_size(size_bytes: int) -> str:
    """Convert bytes to human-readable size string."""
    for unit in ["B", "KB", "MB", "GB", "TB"]:
        if size_bytes < 1024:
            return f"{size_bytes:.1f} {unit}"
        size_bytes /= 1024
    return f"{size_bytes:.1f} PB"
