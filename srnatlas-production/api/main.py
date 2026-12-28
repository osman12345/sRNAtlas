"""
FastAPI application factory for sRNAtlas production system.

Creates and configures the FastAPI application with middleware, routes, and startup events.
"""

import logging
from contextlib import asynccontextmanager

import minio
from fastapi import FastAPI
from fastapi.middleware.cors import CORSMiddleware

from config import get_settings
from api.deps import init_session_factory, get_minio_client
from api.middleware import RequestLoggingMiddleware, setup_logging
from api.models.database import init_db
from api.routes import jobs, samples, references, results, monitoring, files

logger = logging.getLogger(__name__)


@asynccontextmanager
async def lifespan(app: FastAPI):
    """
    FastAPI lifespan context manager for startup and shutdown events.

    Args:
        app: FastAPI application instance.
    """
    # Startup
    settings = get_settings()

    # Configure structured logging
    setup_logging(settings.environment, settings.debug)

    logger.info("Starting up sRNAtlas API v%s (%s)", settings.app_version, settings.environment)

    # Initialize database
    try:
        init_db(settings.database.postgres_url)
        logger.info("Database initialized")
    except Exception as e:
        logger.error("Failed to initialize database: %s", e)
        raise

    # Initialize session factory for dependency injection
    try:
        init_session_factory(settings)
        logger.info("Session factory initialized")
    except Exception as e:
        logger.error("Failed to initialize session factory: %s", e)
        raise

    # Ensure MinIO bucket exists
    try:
        client = get_minio_client(settings)
        bucket_name = settings.minio.bucket_name

        if not client.bucket_exists(bucket_name):
            client.make_bucket(bucket_name)
            logger.info("Created MinIO bucket: %s", bucket_name)
        else:
            logger.info("MinIO bucket already exists: %s", bucket_name)
    except Exception as e:
        logger.error("Failed to initialize MinIO bucket: %s", e)
        logger.warning("MinIO bucket initialization failed, continuing anyway")

    yield

    # Shutdown
    logger.info("Shutting down sRNAtlas API")


def create_app() -> FastAPI:
    """
    Create and configure FastAPI application.

    Returns:
        FastAPI: Configured FastAPI application instance.
    """
    settings = get_settings()

    app = FastAPI(
        title="sRNAtlas API",
        description="REST API for sRNAtlas small RNA analysis platform",
        version=settings.app_version,
        docs_url="/docs" if settings.environment != "production" else None,
        redoc_url="/redoc" if settings.environment != "production" else None,
        openapi_url="/openapi.json" if settings.environment != "production" else None,
        lifespan=lifespan,
    )

    # Request logging middleware (outermost — executes first)
    app.add_middleware(RequestLoggingMiddleware)

    # CORS middleware
    if settings.environment == "production":
        app.add_middleware(
            CORSMiddleware,
            allow_origins=[
                f"http://localhost:{8050}",
                "http://dashboard:8050",
            ],
            allow_credentials=True,
            allow_methods=["GET", "POST", "PUT", "DELETE"],
            allow_headers=["*"],
        )
    else:
        app.add_middleware(
            CORSMiddleware,
            allow_origins=["*"],
            allow_credentials=True,
            allow_methods=["*"],
            allow_headers=["*"],
        )

    # Health check endpoint
    @app.get("/health", tags=["Health"])
    async def health_check():
        """
        Health check endpoint.

        Returns:
            dict: Health status.
        """
        return {
            "status": "healthy",
            "app_name": settings.app_name,
            "version": settings.app_version,
            "environment": settings.environment,
        }

    # Root endpoint
    @app.get("/", tags=["Root"])
    async def root():
        """
        Root endpoint.

        Returns:
            dict: API information.
        """
        return {
            "name": "sRNAtlas API",
            "version": settings.app_version,
            "description": "REST API for sRNAtlas small RNA analysis platform",
        }

    # Include route routers
    app.include_router(jobs.router)
    app.include_router(samples.router)
    app.include_router(references.router)
    app.include_router(references.profile_router)
    app.include_router(results.router)
    app.include_router(monitoring.router)
    app.include_router(files.router)

    logger.info(
        "FastAPI application created: %s v%s", settings.app_name, settings.app_version
    )

    return app


# Create the application instance
app = create_app()

if __name__ == "__main__":
    import uvicorn

    settings = get_settings()
    uvicorn.run(
        "api.main:app",
        host="0.0.0.0",
        port=8000,
        reload=settings.debug,
        log_level="info",
    )
