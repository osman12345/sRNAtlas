"""
Dependency injection for FastAPI application.

Provides database sessions, settings, and external service clients to route handlers.
"""

import logging
from typing import Generator

import minio
from sqlalchemy.orm import Session

from config import Settings, get_settings
from api.models.database import get_engine, get_session_factory

logger = logging.getLogger(__name__)

# Global session factory (initialized on app startup)
_session_factory = None


def init_session_factory(settings: Settings) -> None:
    """
    Initialize the global session factory with database settings.

    Args:
        settings: Application settings with database configuration.
    """
    global _session_factory
    engine = get_engine(settings.database.postgres_url)
    _session_factory = get_session_factory(engine)
    logger.info("Session factory initialized")


def get_db() -> Generator[Session, None, None]:
    """
    Dependency to get SQLAlchemy database session.

    Yields a session that is automatically closed after the request.

    Yields:
        Session: SQLAlchemy session for database operations.

    Raises:
        RuntimeError: If session factory is not initialized.
    """
    if _session_factory is None:
        raise RuntimeError(
            "Session factory not initialized. Call init_session_factory() on app startup."
        )

    session = _session_factory()
    try:
        yield session
    finally:
        session.close()


def get_settings_dep() -> Settings:
    """
    Dependency to get application settings.

    Returns:
        Settings: Cached application settings instance.
    """
    return get_settings()


def get_minio_client(settings: Settings = None) -> minio.Minio:
    """
    Dependency to get MinIO client for object storage operations.

    Args:
        settings: Optional application settings. If not provided, uses get_settings().

    Returns:
        minio.Minio: Configured MinIO client instance.
    """
    if settings is None:
        settings = get_settings()

    minio_config = settings.minio

    client = minio.Minio(
        endpoint=minio_config.endpoint,
        access_key=minio_config.access_key,
        secret_key=minio_config.secret_key,
        secure=False,  # Set to True for HTTPS in production
    )

    return client
