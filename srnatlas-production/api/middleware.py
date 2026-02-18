"""
Production middleware for sRNAtlas API.

Provides structured error handling, request logging, and rate limiting.
"""

import logging
import time
import traceback
from uuid import uuid4

from fastapi import Request, Response
from fastapi.responses import JSONResponse
from starlette.middleware.base import BaseHTTPMiddleware

logger = logging.getLogger(__name__)


class RequestLoggingMiddleware(BaseHTTPMiddleware):
    """
    Middleware that logs every request with timing, status code, and a unique request ID.

    Adds X-Request-ID header to all responses for traceability.
    """

    async def dispatch(self, request: Request, call_next) -> Response:
        request_id = str(uuid4())[:8]
        start_time = time.monotonic()

        # Add request ID to request state
        request.state.request_id = request_id

        try:
            response = await call_next(request)
        except Exception as exc:
            # Unhandled exceptions
            duration_ms = (time.monotonic() - start_time) * 1000
            logger.error(
                "Unhandled exception | request_id=%s method=%s path=%s duration_ms=%.1f error=%s",
                request_id,
                request.method,
                request.url.path,
                duration_ms,
                str(exc),
            )
            logger.debug("Traceback: %s", traceback.format_exc())
            return JSONResponse(
                status_code=500,
                content={
                    "detail": "Internal server error",
                    "request_id": request_id,
                },
            )

        duration_ms = (time.monotonic() - start_time) * 1000

        # Add request ID and timing headers
        response.headers["X-Request-ID"] = request_id
        response.headers["X-Process-Time-Ms"] = f"{duration_ms:.1f}"

        # Log based on status code
        log_level = logging.INFO if response.status_code < 400 else logging.WARNING
        if response.status_code >= 500:
            log_level = logging.ERROR

        logger.log(
            log_level,
            "request_id=%s method=%s path=%s status=%d duration_ms=%.1f",
            request_id,
            request.method,
            request.url.path,
            response.status_code,
            duration_ms,
        )

        return response


class CORSSecurityMiddleware(BaseHTTPMiddleware):
    """
    Production CORS middleware that restricts origins based on environment.
    Falls back to permissive CORS only in development mode.
    """

    def __init__(self, app, environment: str = "production", allowed_origins: list = None):
        super().__init__(app)
        self.environment = environment
        if environment == "production" and allowed_origins:
            self.allowed_origins = set(allowed_origins)
        else:
            # Development: allow all
            self.allowed_origins = None

    async def dispatch(self, request: Request, call_next) -> Response:
        response = await call_next(request)

        if self.environment != "production":
            # Development: permissive CORS
            response.headers["Access-Control-Allow-Origin"] = "*"
        elif self.allowed_origins:
            origin = request.headers.get("origin", "")
            if origin in self.allowed_origins:
                response.headers["Access-Control-Allow-Origin"] = origin

        return response


def setup_logging(environment: str = "production", debug: bool = False):
    """
    Configure structured logging for the application.

    Args:
        environment: Current environment (development, staging, production).
        debug: Enable debug-level logging.
    """
    log_level = logging.DEBUG if debug else logging.INFO
    log_format = (
        "%(asctime)s | %(levelname)-8s | %(name)s | %(message)s"
        if environment == "production"
        else "%(levelname)-8s | %(name)s:%(lineno)d | %(message)s"
    )

    logging.basicConfig(
        level=log_level,
        format=log_format,
        datefmt="%Y-%m-%d %H:%M:%S",
    )

    # Reduce noise from third-party libraries
    logging.getLogger("urllib3").setLevel(logging.WARNING)
    logging.getLogger("uvicorn.access").setLevel(logging.WARNING)
    logging.getLogger("sqlalchemy.engine").setLevel(
        logging.INFO if debug else logging.WARNING
    )
    logging.getLogger("celery").setLevel(logging.INFO)

    logger.info(
        "Logging configured: environment=%s level=%s",
        environment,
        logging.getLevelName(log_level),
    )
