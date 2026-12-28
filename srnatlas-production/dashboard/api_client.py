"""
HTTP client for communicating with the sRNAtlas FastAPI backend.

Provides typed wrapper functions for all API endpoints used by the dashboard.
"""

import logging
import os
from typing import Optional

import requests

logger = logging.getLogger(__name__)

API_URL = os.environ.get("SRNATLAS_API_URL", "http://localhost:8000")
TIMEOUT = 10  # seconds


def _url(path: str) -> str:
    """Build full API URL from path."""
    return f"{API_URL}{path}"


def _handle_response(response: requests.Response, entity: str = "resource") -> dict:
    """Handle API response, raise on error."""
    if response.ok:
        return response.json()
    logger.error(f"API error for {entity}: {response.status_code} {response.text[:200]}")
    response.raise_for_status()


# ==================== Health ====================

def get_health() -> dict:
    """Get system health status."""
    try:
        r = requests.get(_url("/health"), timeout=TIMEOUT)
        return r.json()
    except Exception as e:
        logger.error(f"Health check failed: {e}")
        return {"status": "unreachable", "error": str(e)}


def get_monitoring_health() -> dict:
    """Get detailed monitoring health."""
    try:
        r = requests.get(_url("/api/monitoring/health"), timeout=TIMEOUT)
        return r.json()
    except Exception as e:
        return {"status": "unreachable", "error": str(e)}


def get_stats() -> dict:
    """Get pipeline execution statistics."""
    try:
        r = requests.get(_url("/api/monitoring/stats"), timeout=TIMEOUT)
        return r.json()
    except Exception as e:
        return {"error": str(e)}


def get_active_jobs() -> dict:
    """Get currently active jobs."""
    try:
        r = requests.get(_url("/api/monitoring/jobs/active"), timeout=TIMEOUT)
        return r.json()
    except Exception as e:
        return {"active_jobs": [], "count": 0}


# ==================== Jobs ====================

def list_jobs(
    status_filter: Optional[str] = None,
    skip: int = 0,
    limit: int = 20,
) -> dict:
    """List jobs with optional filtering."""
    try:
        params = {"skip": skip, "limit": limit}
        if status_filter:
            params["status_filter"] = status_filter
        r = requests.get(_url("/api/jobs/"), params=params, timeout=TIMEOUT)
        return _handle_response(r, "jobs")
    except Exception as e:
        logger.error(f"Failed to list jobs: {e}")
        return {"jobs": [], "total": 0}


def get_job(job_id: str) -> Optional[dict]:
    """Get job details."""
    try:
        r = requests.get(_url(f"/api/jobs/{job_id}"), timeout=TIMEOUT)
        return _handle_response(r, "job")
    except Exception:
        return None


def create_job(name: str, pipeline_config: dict) -> Optional[dict]:
    """Create a new pipeline job."""
    try:
        r = requests.post(
            _url("/api/jobs/"),
            json={"name": name, "pipeline_config": pipeline_config},
            timeout=TIMEOUT,
        )
        return _handle_response(r, "job")
    except Exception as e:
        logger.error(f"Failed to create job: {e}")
        return None


def cancel_job(job_id: str) -> bool:
    """Cancel a running job."""
    try:
        r = requests.delete(_url(f"/api/jobs/{job_id}"), timeout=TIMEOUT)
        return r.status_code == 204
    except Exception:
        return False


def resume_job(job_id: str) -> Optional[dict]:
    """Resume a failed job."""
    try:
        r = requests.post(_url(f"/api/jobs/{job_id}/resume"), timeout=TIMEOUT)
        return _handle_response(r, "job")
    except Exception:
        return None


def get_job_logs(job_id: str, level: Optional[str] = None, limit: int = 100) -> list:
    """Get job execution logs."""
    try:
        params = {"limit": limit}
        if level:
            params["level"] = level
        r = requests.get(_url(f"/api/jobs/{job_id}/logs"), params=params, timeout=TIMEOUT)
        return r.json() if r.ok else []
    except Exception:
        return []


def get_job_checkpoints(job_id: str) -> list:
    """Get job execution checkpoints."""
    try:
        r = requests.get(_url(f"/api/jobs/{job_id}/checkpoints"), timeout=TIMEOUT)
        return r.json() if r.ok else []
    except Exception:
        return []


def get_job_results(job_id: str) -> list:
    """Get job results."""
    try:
        r = requests.get(_url(f"/api/jobs/{job_id}/results"), timeout=TIMEOUT)
        return r.json() if r.ok else []
    except Exception:
        return []


def cleanup_job(job_id: str, keep_results: bool = True) -> dict:
    """Trigger cleanup for a job."""
    try:
        r = requests.post(
            _url(f"/api/jobs/{job_id}/cleanup"),
            params={"keep_results": keep_results},
            timeout=TIMEOUT,
        )
        return r.json() if r.ok else {"error": r.text}
    except Exception as e:
        return {"error": str(e)}


# ==================== Samples ====================

def list_samples(skip: int = 0, limit: int = 50) -> list:
    """List all samples."""
    try:
        r = requests.get(
            _url("/api/samples/"),
            params={"skip": skip, "limit": limit},
            timeout=TIMEOUT,
        )
        return r.json() if r.ok else []
    except Exception:
        return []


def upload_sample(name: str, file_path: str) -> Optional[dict]:
    """Upload a sample FASTQ file."""
    try:
        with open(file_path, "rb") as f:
            r = requests.post(
                _url("/api/samples/upload"),
                files={"file": f},
                data={"name": name},
                timeout=60,
            )
        return r.json() if r.ok else None
    except Exception:
        return None


def delete_sample(sample_id: str) -> bool:
    """Delete a sample."""
    try:
        r = requests.delete(_url(f"/api/samples/{sample_id}"), timeout=TIMEOUT)
        return r.status_code == 204
    except Exception:
        return False


# ==================== References ====================

def list_references() -> list:
    """List all references."""
    try:
        r = requests.get(_url("/api/references/"), timeout=TIMEOUT)
        return r.json() if r.ok else []
    except Exception:
        return []


def create_reference(name: str, organism: str, genome_path: str, annotation_path: str = "") -> Optional[dict]:
    """Create a reference entry."""
    try:
        r = requests.post(
            _url("/api/references/"),
            json={
                "name": name,
                "organism": organism,
                "genome_path": genome_path,
                "annotation_path": annotation_path or None,
            },
            timeout=TIMEOUT,
        )
        return r.json() if r.ok else None
    except Exception:
        return None


def build_reference_index(ref_id: str) -> Optional[dict]:
    """Trigger index building for a reference."""
    try:
        r = requests.post(_url(f"/api/references/{ref_id}/build-index"), timeout=TIMEOUT)
        return r.json() if r.ok else None
    except Exception:
        return None


def delete_reference(ref_id: str) -> bool:
    """Delete a reference."""
    try:
        r = requests.delete(_url(f"/api/references/{ref_id}"), timeout=TIMEOUT)
        return r.status_code == 204
    except Exception:
        return False


# ==================== Results ====================

def list_results(skip: int = 0, limit: int = 50) -> list:
    """List all results."""
    try:
        r = requests.get(
            _url("/api/results/"),
            params={"skip": skip, "limit": limit},
            timeout=TIMEOUT,
        )
        return r.json() if r.ok else []
    except Exception:
        return []


def get_result_download_url(result_id: str) -> str:
    """Get download URL for a result file."""
    return _url(f"/api/results/{result_id}/download")


# ==================== File Browser ====================

def browse_files(root: str = "user", path: str = "", filter_type: str = None) -> dict:
    """Browse files in a mounted directory."""
    try:
        params = {"root": root, "path": path}
        if filter_type:
            params["filter_type"] = filter_type
        r = requests.get(_url("/api/files/browse"), params=params, timeout=TIMEOUT)
        return r.json() if r.ok else {"entries": [], "error": r.text}
    except Exception as e:
        return {"entries": [], "error": str(e)}


def validate_file(root: str, path: str) -> dict:
    """Validate that a file exists and get metadata."""
    try:
        r = requests.get(
            _url("/api/files/validate"),
            params={"root": root, "path": path},
            timeout=TIMEOUT,
        )
        return r.json() if r.ok else {"exists": False}
    except Exception:
        return {"exists": False}


# ==================== Organism Reference Profiles ====================

def list_profiles(organism: Optional[str] = None) -> list:
    """List organism reference profiles, optionally filtered by organism."""
    try:
        params = {}
        if organism:
            params["organism"] = organism
        r = requests.get(_url("/api/profiles/"), params=params, timeout=TIMEOUT)
        return r.json() if r.ok else []
    except Exception:
        return []


def get_profile(profile_id: str) -> Optional[dict]:
    """Get a single profile with its alignment steps."""
    try:
        r = requests.get(_url(f"/api/profiles/{profile_id}"), timeout=TIMEOUT)
        return r.json() if r.ok else None
    except Exception:
        return None


def create_profile(data: dict) -> Optional[dict]:
    """Create a new organism reference profile."""
    try:
        r = requests.post(_url("/api/profiles/"), json=data, timeout=TIMEOUT)
        return r.json() if r.ok else None
    except Exception as e:
        logger.error(f"Failed to create profile: {e}")
        return None


def delete_profile(profile_id: str) -> bool:
    """Delete a profile."""
    try:
        r = requests.delete(_url(f"/api/profiles/{profile_id}"), timeout=TIMEOUT)
        return r.status_code == 204
    except Exception:
        return False


# ==================== Profile Templates ====================

def list_profile_templates(organism: Optional[str] = None) -> list:
    """List built-in profile templates."""
    try:
        params = {}
        if organism:
            params["organism"] = organism
        r = requests.get(_url("/api/profiles/templates"), params=params, timeout=TIMEOUT)
        return r.json() if r.ok else []
    except Exception:
        return []


def get_profile_template(template_name: str) -> Optional[dict]:
    """Get a specific profile template with full step definitions."""
    try:
        r = requests.get(_url(f"/api/profiles/templates/{template_name}"), timeout=TIMEOUT)
        return r.json() if r.ok else None
    except Exception:
        return None


# ==================== Novel miRNA Backends ====================

def list_novel_mirna_backends(organism: str = "") -> dict:
    """List available novel miRNA discovery backends."""
    try:
        params = {}
        if organism:
            params["organism"] = organism
        r = requests.get(
            _url("/api/profiles/novel-mirna-backends"),
            params=params,
            timeout=TIMEOUT,
        )
        return r.json() if r.ok else {"backends": {}}
    except Exception:
        return {"backends": {}}
