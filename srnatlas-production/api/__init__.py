"""
sRNAtlas REST API module.

Provides FastAPI-based REST endpoints for job management, sample upload,
reference genome handling, and result retrieval.
"""

from api.main import app, create_app

__all__ = ["app", "create_app"]
