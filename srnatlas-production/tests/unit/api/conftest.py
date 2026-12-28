"""
Pytest configuration for FastAPI integration tests.

Sets up an in-memory SQLite database for testing, overrides dependencies,
and provides fixtures for the test client and database sessions.
"""

import logging
from typing import Generator
from uuid import uuid4

import pytest
from fastapi.testclient import TestClient
from sqlalchemy import create_engine, event
from sqlalchemy.orm import Session, sessionmaker

from api.deps import init_session_factory
from api.main import create_app
from api.models.database import (
    AlignmentStep, Base, Job, JobStatus, JobLog, ExecutionCheckpoint,
    CheckpointStatus, OrganismReferenceProfile,
)
from config import Settings, get_settings

logger = logging.getLogger(__name__)


# Module-level engine and session factory for in-memory SQLite
# Important: SQLite in-memory databases must use the same engine instance
# to avoid creating separate isolated databases
_test_engine = None
_test_session_factory = None


def create_test_engine():
    """Create a file-based SQLite engine for testing."""
    # Use file-based SQLite instead of in-memory to avoid separate databases per connection
    # SQLite in-memory (sqlite:///:memory:) creates a new database for each connection!
    import tempfile
    import os

    # Create a temporary file for the database
    fd, db_path = tempfile.mkstemp(suffix=".db", prefix="srnatlas_test_")
    os.close(fd)
    os.unlink(db_path)  # Remove file, SQLite will create it

    engine = create_engine(
        f"sqlite:///{db_path}",
        connect_args={"check_same_thread": False, "timeout": 30},
        echo=False,
        poolclass=None,
    )

    # Store path for cleanup
    engine.test_db_path = db_path

    # Enable foreign keys for SQLite
    @event.listens_for(engine, "connect")
    def set_sqlite_pragma(dbapi_conn, connection_record):
        cursor = dbapi_conn.cursor()
        cursor.execute("PRAGMA foreign_keys=ON")
        cursor.close()

    return engine


@pytest.fixture(scope="session")
def test_engine():
    """Create and return test database engine (session-scoped)."""
    global _test_engine

    if _test_engine is None:
        _test_engine = create_test_engine()
        # Create all tables
        Base.metadata.create_all(_test_engine)
        logger.info(f"Test engine created: {id(_test_engine)}")

    yield _test_engine

    # Cleanup
    import os
    Base.metadata.drop_all(_test_engine)
    _test_engine.dispose()

    # Delete the test database file
    if hasattr(_test_engine, "test_db_path"):
        try:
            os.unlink(_test_engine.test_db_path)
        except Exception as e:
            logger.warning(f"Failed to delete test database file: {e}")


@pytest.fixture(scope="function")
def test_session_factory(test_engine):
    """
    Create and return test session factory.

    Args:
        test_engine: The test database engine with all tables created.

    Returns:
        sessionmaker: Session factory bound to test engine.
    """
    # Return a new factory for each test function, but using the same engine
    # This ensures session independence while sharing the database
    return sessionmaker(bind=test_engine, expire_on_commit=False)


@pytest.fixture(scope="function")
def test_db(test_session_factory) -> Generator[Session, None, None]:
    """
    Provide a clean test database session for each test function.

    Yields:
        Session: SQLAlchemy database session for tests.
    """
    session = test_session_factory()
    try:
        yield session
    finally:
        # Clean up: delete all data from tables to ensure isolation
        # But keep the table structure intact
        from api.models.database import (
            AlignmentStep, Job, Sample, Result, Reference, ExecutionCheckpoint,
            JobLog, OrganismReferenceProfile,
        )

        session.query(JobLog).delete()
        session.query(ExecutionCheckpoint).delete()
        session.query(Sample).delete()
        session.query(Result).delete()
        session.query(Job).delete()
        session.query(AlignmentStep).delete()
        session.query(OrganismReferenceProfile).delete()
        session.query(Reference).delete()
        session.commit()

        # Rollback any uncommitted transactions
        session.rollback()
        session.close()


@pytest.fixture(scope="function")
def app_with_test_db(test_engine, test_session_factory):
    """
    Create FastAPI app with test database dependencies overridden.

    Args:
        test_engine: The test database engine with tables created.
        test_session_factory: Session factory bound to the test engine.

    Returns:
        FastAPI: Configured app instance for testing.
    """
    # We don't use create_app() here because it has a lifespan context manager
    # that tries to initialize the real database. Instead, we create the app manually
    # with test database settings.
    from fastapi import FastAPI, Depends
    from fastapi.middleware.cors import CORSMiddleware
    from api.routes import jobs, samples, references, results
    from api.deps import get_db
    from config import get_settings

    # Create a minimal app without lifespan
    app = FastAPI(
        title="sRNAtlas API (Test)",
        description="REST API for sRNAtlas small RNA analysis platform (Testing)",
        version="2.0.0-test",
        docs_url="/docs",
        redoc_url="/redoc",
        openapi_url="/openapi.json",
    )

    # Store session factory in app state
    app.state.test_session_factory = test_session_factory

    # Add CORS middleware
    app.add_middleware(
        CORSMiddleware,
        allow_origins=["*"],
        allow_credentials=True,
        allow_methods=["*"],
        allow_headers=["*"],
    )

    # Health check endpoints
    settings = get_settings()

    @app.get("/health", tags=["Health"])
    async def health_check():
        return {
            "status": "healthy",
            "app_name": settings.app_name,
            "version": settings.app_version,
            "environment": settings.environment,
        }

    @app.get("/", tags=["Root"])
    async def root():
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

    # Override get_db dependency to use test database
    def override_get_db() -> Generator[Session, None, None]:
        logger.info(f"override_get_db called, using factory {id(app.state.test_session_factory)}")
        session = app.state.test_session_factory()
        logger.info(f"Session created: {id(session)}, engine: {id(session.get_bind())}")
        try:
            yield session
        finally:
            # Don't rollback - let the endpoint control the transaction
            # Just close the session
            session.close()

    app.dependency_overrides[get_db] = override_get_db
    logger.info(f"get_db dependency overridden with factory {id(test_session_factory)}, engine {id(test_engine)}")

    return app


@pytest.fixture(scope="function")
def client(app_with_test_db, test_session_factory):
    """
    Provide FastAPI TestClient with test database.

    The test_session_factory dependency ensures that any data created during
    the test is cleaned up after the test completes.

    Returns:
        TestClient: FastAPI test client.
    """
    test_client = TestClient(app_with_test_db)

    yield test_client

    # Cleanup: delete all test data after each test
    from api.models.database import (
        Job, Sample, Result, Reference, ExecutionCheckpoint, JobLog
    )

    session = test_session_factory()
    try:
        session.query(JobLog).delete()
        session.query(ExecutionCheckpoint).delete()
        session.query(Sample).delete()
        session.query(Result).delete()
        session.query(Job).delete()
        session.query(Reference).delete()
        session.commit()
    finally:
        session.close()


@pytest.fixture(scope="function")
def test_job(test_db: Session):
    """
    Create a test job in the database.

    Args:
        test_db: Test database session.

    Returns:
        Job: Created job instance.
    """
    job = Job(
        id=uuid4(),
        name="test_job",
        status=JobStatus.QUEUED,
        pipeline_config={"test": "config"},
    )
    test_db.add(job)
    test_db.commit()
    test_db.refresh(job)
    return job


@pytest.fixture(scope="function")
def test_job_with_logs(test_db: Session, test_job: Job):
    """
    Create a test job with logs.

    Args:
        test_db: Test database session.
        test_job: Test job instance.

    Returns:
        Job: Job with associated logs.
    """
    log = JobLog(
        id=uuid4(),
        job_id=test_job.id,
        level="INFO",
        message="Test log message",
    )
    test_db.add(log)
    test_db.commit()
    test_db.refresh(test_job)
    return test_job


@pytest.fixture(scope="function")
def test_job_with_checkpoints(test_db: Session, test_job: Job):
    """
    Create a test job with execution checkpoints.

    Args:
        test_db: Test database session.
        test_job: Test job instance.

    Returns:
        Job: Job with associated checkpoints.
    """
    checkpoint = ExecutionCheckpoint(
        id=uuid4(),
        job_id=test_job.id,
        rule_name="test_rule",
        status=CheckpointStatus.COMPLETED,
    )
    test_db.add(checkpoint)
    test_db.commit()
    test_db.refresh(test_job)
    return test_job
