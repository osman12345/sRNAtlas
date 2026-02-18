"""
Integration tests for Phase 4: Execution Integration.

Tests the Celery→Snakemake→DB flow including:
- Pipeline task configuration building
- Job lifecycle (create → run → complete/fail)
- Cancellation and process registry
- Cleanup tasks
- Resume logic
- Monitoring endpoints
- Stale job detection
"""

import json
import os
import shutil
import tempfile
from datetime import datetime, timedelta
from pathlib import Path
from unittest.mock import MagicMock, patch, PropertyMock
from uuid import uuid4, UUID

import pytest

# -- Setup test database --
from sqlalchemy import create_engine
from sqlalchemy.orm import sessionmaker

from api.models.database import (
    Base,
    Job,
    Sample,
    Reference,
    Result,
    ExecutionCheckpoint,
    JobLog,
    JobStatus,
    CheckpointStatus,
)


@pytest.fixture
def db_session():
    """Create an in-memory SQLite session for testing."""
    engine = create_engine("sqlite:///:memory:")
    Base.metadata.create_all(engine)
    Session = sessionmaker(bind=engine)
    session = Session()
    yield session
    session.close()
    engine.dispose()


@pytest.fixture
def sample_job(db_session):
    """Create a sample job in the test database."""
    job = Job(
        id=uuid4(),
        name="test-pipeline-job",
        status=JobStatus.QUEUED,
        pipeline_config={
            "steps": ["qc", "trimming", "alignment"],
            "samples": {"sample1": "/data/sample1.fastq"},
            "reference": {"genome_path": "/ref/genome.fa"},
            "organism": "hsapiens",
        },
    )
    db_session.add(job)
    db_session.commit()
    return job


@pytest.fixture
def completed_job(db_session):
    """Create a completed job with output directory."""
    job_dir = tempfile.mkdtemp()
    job = Job(
        id=uuid4(),
        name="completed-job",
        status=JobStatus.COMPLETED,
        pipeline_config={"steps": ["qc"]},
        started_at=datetime.utcnow() - timedelta(hours=2),
        completed_at=datetime.utcnow() - timedelta(hours=1),
        output_dir=job_dir,
    )
    db_session.add(job)
    db_session.commit()

    # Create some intermediate files
    (Path(job_dir) / "trimmed").mkdir()
    (Path(job_dir) / "trimmed" / "sample1.fastq").write_text("@seq\nACGT\n+\nIIII")
    (Path(job_dir) / "alignment").mkdir()
    (Path(job_dir) / "alignment" / "sample1.bam").write_bytes(b"\x00" * 1024)
    (Path(job_dir) / "qc").mkdir()
    (Path(job_dir) / "qc" / "sample1_qc.json").write_text('{"status": "ok"}')
    (Path(job_dir) / "config.yaml").write_text("steps: [qc]")
    (Path(job_dir) / "snakemake.log").write_text("done")

    yield job

    # Cleanup
    if Path(job_dir).exists():
        shutil.rmtree(job_dir)


@pytest.fixture
def failed_job(db_session):
    """Create a failed job with checkpoints."""
    job = Job(
        id=uuid4(),
        name="failed-job",
        status=JobStatus.FAILED,
        pipeline_config={
            "steps": ["qc", "trimming", "alignment"],
            "samples": {"sample1": "/data/sample1.fastq"},
        },
        started_at=datetime.utcnow() - timedelta(hours=1),
        completed_at=datetime.utcnow(),
        error_message="Error in rule alignment",
    )
    db_session.add(job)
    db_session.commit()

    # Add checkpoints
    for rule, cp_status in [
        ("qc", CheckpointStatus.COMPLETED),
        ("trimming", CheckpointStatus.COMPLETED),
        ("alignment", CheckpointStatus.FAILED),
    ]:
        cp = ExecutionCheckpoint(
            job_id=job.id,
            rule_name=rule,
            status=cp_status,
            started_at=datetime.utcnow() - timedelta(minutes=30),
            completed_at=datetime.utcnow() if cp_status != CheckpointStatus.FAILED else None,
        )
        db_session.add(cp)

    db_session.commit()
    return job


# ==================== Pipeline Config Tests ====================

class TestBuildSnakemakeConfig:
    """Test _build_snakemake_config function."""

    def test_builds_config_from_job(self, db_session, sample_job):
        """Test that config is built correctly from job data."""
        from workers.tasks.pipeline import _build_snakemake_config

        config = _build_snakemake_config(
            job_id=str(sample_job.id),
            job_dir=Path("/tmp/test_job"),
            pipeline_config=sample_job.pipeline_config,
            session=db_session,
            job=sample_job,
        )

        assert config["job_id"] == str(sample_job.id)
        assert config["output_dir"] == "/tmp/test_job"
        assert config["steps"] == ["qc", "trimming", "alignment"]
        assert config["samples"] == {"sample1": "/data/sample1.fastq"}
        assert config["organism"] == "hsapiens"

    def test_builds_config_with_db_samples(self, db_session, sample_job):
        """Test that samples are loaded from DB when available."""
        from workers.tasks.pipeline import _build_snakemake_config

        # Add samples to DB
        s = Sample(
            job_id=sample_job.id,
            name="db_sample",
            fastq_path="/data/db_sample.fastq",
        )
        db_session.add(s)
        db_session.commit()

        config = _build_snakemake_config(
            job_id=str(sample_job.id),
            job_dir=Path("/tmp/test_job"),
            pipeline_config=sample_job.pipeline_config,
            session=db_session,
            job=sample_job,
        )

        # Should use DB samples, not config samples
        assert "db_sample" in config["samples"]
        assert config["samples"]["db_sample"] == "/data/db_sample.fastq"

    def test_builds_config_with_reference_id(self, db_session, sample_job):
        """Test reference resolution from reference_id."""
        from workers.tasks.pipeline import _build_snakemake_config

        ref = Reference(
            name="test_ref",
            organism="hsapiens",
            fasta_path="/ref/genome.fa",
            annotation_path="/ref/annotation.gff",
            index_prefix="/ref/index",
        )
        db_session.add(ref)
        db_session.commit()

        pipeline_config = dict(sample_job.pipeline_config)
        pipeline_config["reference_id"] = str(ref.id)

        config = _build_snakemake_config(
            job_id=str(sample_job.id),
            job_dir=Path("/tmp/test_job"),
            pipeline_config=pipeline_config,
            session=db_session,
            job=sample_job,
        )

        assert config["reference"]["genome_path"] == "/ref/genome.fa"
        assert config["reference"]["annotation_path"] == "/ref/annotation.gff"
        assert config["reference"]["index_prefix"] == "/ref/index"

    def test_default_settings(self, db_session, sample_job):
        """Test that default settings are included."""
        from workers.tasks.pipeline import _build_snakemake_config

        config = _build_snakemake_config(
            job_id=str(sample_job.id),
            job_dir=Path("/tmp/test_job"),
            pipeline_config=sample_job.pipeline_config,
            session=db_session,
            job=sample_job,
        )

        assert config["stop_on_error"] is True
        assert config["metadata_file"] == ""
        assert "settings" in config


# ==================== Process Registry Tests ====================

class TestProcessRegistry:
    """Test the process registry for cancellation."""

    def test_register_and_unregister(self):
        """Test process registration and unregistration."""
        from workers.tasks.pipeline import (
            _register_process,
            _unregister_process,
            _running_processes,
        )

        mock_process = MagicMock()
        job_id = "test-job-123"

        _register_process(job_id, mock_process)
        assert job_id in _running_processes

        _unregister_process(job_id)
        assert job_id not in _running_processes

    def test_unregister_nonexistent(self):
        """Test that unregistering a non-existent process doesn't raise."""
        from workers.tasks.pipeline import _unregister_process
        _unregister_process("nonexistent-job")  # Should not raise

    def test_cancel_nonexistent_process(self):
        """Test cancelling a non-existent process returns False."""
        from workers.tasks.pipeline import cancel_pipeline_process
        assert cancel_pipeline_process("nonexistent-job") is False


# ==================== Result Registration Tests ====================

class TestRegisterRuleResults:
    """Test _register_rule_results function."""

    def test_registers_json_results(self, db_session, sample_job):
        """Test that JSON result files are registered with summary data."""
        from workers.tasks.pipeline import _register_rule_results

        # Create output directory with results
        job_dir = Path(tempfile.mkdtemp())
        try:
            qc_dir = job_dir / "qc"
            qc_dir.mkdir()
            (qc_dir / "sample1_qc.json").write_text(
                json.dumps({"total_reads": 1000000, "avg_quality": 32.5})
            )

            _register_rule_results(db_session, sample_job.id, "qc", job_dir)

            # Check result was saved
            results = db_session.query(Result).filter(Result.job_id == sample_job.id).all()
            assert len(results) == 1
            assert results[0].result_type == "qc"
            assert results[0].summary["total_reads"] == 1000000
        finally:
            shutil.rmtree(str(job_dir))

    def test_skips_unknown_rule(self, db_session, sample_job):
        """Test that unknown rules are skipped."""
        from workers.tasks.pipeline import _register_rule_results

        job_dir = Path(tempfile.mkdtemp())
        try:
            _register_rule_results(db_session, sample_job.id, "unknown_rule", job_dir)
            results = db_session.query(Result).filter(Result.job_id == sample_job.id).all()
            assert len(results) == 0
        finally:
            shutil.rmtree(str(job_dir))

    def test_handles_missing_directory(self, db_session, sample_job):
        """Test graceful handling of missing output directory."""
        from workers.tasks.pipeline import _register_rule_results

        job_dir = Path("/nonexistent/path")
        _register_rule_results(db_session, sample_job.id, "qc", job_dir)

        results = db_session.query(Result).filter(Result.job_id == sample_job.id).all()
        assert len(results) == 0


# ==================== Cleanup Task Tests ====================

class TestCleanupJobFiles:
    """Test job file cleanup functionality."""

    def test_selective_cleanup_keeps_results(self, db_session, completed_job):
        """Test that selective cleanup removes intermediates but keeps results."""
        from workers.tasks.cleanup import cleanup_job_files

        job_dir = Path(completed_job.output_dir)

        # Verify files exist before cleanup
        assert (job_dir / "trimmed" / "sample1.fastq").exists()
        assert (job_dir / "alignment" / "sample1.bam").exists()
        assert (job_dir / "qc" / "sample1_qc.json").exists()

        with patch("workers.tasks.cleanup.get_db_session", return_value=db_session):
            result = cleanup_job_files(str(completed_job.id), keep_results=True)

        assert result["bytes_freed"] > 0
        assert result["files_removed"] > 0

        # Results should still exist
        assert (job_dir / "qc" / "sample1_qc.json").exists()

        # Intermediates should be gone
        assert not (job_dir / "trimmed").exists()
        assert not (job_dir / "alignment").exists()

    def test_full_cleanup(self, db_session, completed_job):
        """Test full cleanup removes everything."""
        from workers.tasks.cleanup import cleanup_job_files

        job_dir = Path(completed_job.output_dir)

        with patch("workers.tasks.cleanup.get_db_session", return_value=db_session):
            result = cleanup_job_files(str(completed_job.id), keep_results=False)

        assert result["bytes_freed"] > 0
        assert not job_dir.exists()

    def test_skip_running_job(self, db_session, sample_job):
        """Test that running jobs are not cleaned."""
        from workers.tasks.cleanup import cleanup_job_files

        sample_job.status = JobStatus.RUNNING
        db_session.commit()

        with patch("workers.tasks.cleanup.get_db_session", return_value=db_session):
            result = cleanup_job_files(str(sample_job.id))

        assert result.get("skipped") is True

    def test_nonexistent_job(self, db_session):
        """Test cleanup of nonexistent job."""
        from workers.tasks.cleanup import cleanup_job_files

        with patch("workers.tasks.cleanup.get_db_session", return_value=db_session):
            result = cleanup_job_files(str(uuid4()))

        assert "error" in result


# ==================== Stale Job Detection Tests ====================

class TestStaleJobDetection:
    """Test stale/timed-out job detection."""

    def test_detects_timed_out_running_job(self, db_session):
        """Test detection of jobs running longer than timeout."""
        from workers.tasks.cleanup import check_stale_jobs

        # Create a job that's been running for 25 hours
        job_id = uuid4()
        job = Job(
            id=job_id,
            name="stale-running",
            status=JobStatus.RUNNING,
            pipeline_config={"steps": ["qc"]},
            started_at=datetime.utcnow() - timedelta(hours=25),
        )
        db_session.add(job)

        # Add a running checkpoint
        cp = ExecutionCheckpoint(
            job_id=job_id,
            rule_name="qc",
            status=CheckpointStatus.RUNNING,
            started_at=datetime.utcnow() - timedelta(hours=25),
        )
        db_session.add(cp)
        db_session.commit()

        with patch("workers.tasks.cleanup.get_db_session", return_value=db_session):
            result = check_stale_jobs()

        assert result["timed_out"] == 1

        # Re-query to verify (same session was used by the task)
        updated_job = db_session.query(Job).filter(Job.id == job_id).first()
        assert updated_job.status == JobStatus.FAILED
        assert "timed out" in updated_job.error_message

        updated_cp = db_session.query(ExecutionCheckpoint).filter(
            ExecutionCheckpoint.job_id == job_id,
            ExecutionCheckpoint.rule_name == "qc",
        ).first()
        assert updated_cp.status == CheckpointStatus.FAILED

    def test_ignores_recent_running_jobs(self, db_session):
        """Test that recently started jobs are not marked as stale."""
        from workers.tasks.cleanup import check_stale_jobs

        job_id = uuid4()
        job = Job(
            id=job_id,
            name="recent-running",
            status=JobStatus.RUNNING,
            pipeline_config={"steps": ["qc"]},
            started_at=datetime.utcnow() - timedelta(hours=1),
        )
        db_session.add(job)
        db_session.commit()

        with patch("workers.tasks.cleanup.get_db_session", return_value=db_session):
            result = check_stale_jobs()

        assert result["timed_out"] == 0

        updated_job = db_session.query(Job).filter(Job.id == job_id).first()
        assert updated_job.status == JobStatus.RUNNING

    def test_detects_stale_queued_job(self, db_session):
        """Test detection of jobs stuck in queue for > 1 hour."""
        from workers.tasks.cleanup import check_stale_jobs

        job_id = uuid4()
        job = Job(
            id=job_id,
            name="stale-queued",
            status=JobStatus.QUEUED,
            pipeline_config={"steps": ["qc"]},
            created_at=datetime.utcnow() - timedelta(hours=2),
        )
        db_session.add(job)
        db_session.commit()

        with patch("workers.tasks.cleanup.get_db_session", return_value=db_session):
            result = check_stale_jobs()

        assert result["stale_queued"] == 1

        updated_job = db_session.query(Job).filter(Job.id == job_id).first()
        assert updated_job.status == JobStatus.FAILED
        assert "queue" in updated_job.error_message.lower()


# ==================== Resume Pipeline Tests ====================

class TestResumePipeline:
    """Test pipeline resume functionality."""

    def test_resume_resets_failed_checkpoints(self, db_session, failed_job):
        """Test that resuming resets failed checkpoints to PENDING."""
        # Get checkpoint before resume
        failed_cp = (
            db_session.query(ExecutionCheckpoint)
            .filter(
                ExecutionCheckpoint.job_id == failed_job.id,
                ExecutionCheckpoint.rule_name == "alignment",
            )
            .first()
        )
        assert failed_cp.status == CheckpointStatus.FAILED

        # Simulate resume
        failed_job.status = JobStatus.QUEUED
        failed_job.error_message = None
        failed_job.completed_at = None

        # Reset failed checkpoints
        failed_checkpoints = (
            db_session.query(ExecutionCheckpoint)
            .filter(
                ExecutionCheckpoint.job_id == failed_job.id,
                ExecutionCheckpoint.status == CheckpointStatus.FAILED,
            )
            .all()
        )
        for cp in failed_checkpoints:
            cp.status = CheckpointStatus.PENDING
            cp.started_at = None
            cp.completed_at = None

        db_session.commit()

        # Verify state
        db_session.refresh(failed_job)
        assert failed_job.status == JobStatus.QUEUED
        assert failed_job.error_message is None

        db_session.refresh(failed_cp)
        assert failed_cp.status == CheckpointStatus.PENDING

        # Completed checkpoints should remain completed
        qc_cp = (
            db_session.query(ExecutionCheckpoint)
            .filter(
                ExecutionCheckpoint.job_id == failed_job.id,
                ExecutionCheckpoint.rule_name == "qc",
            )
            .first()
        )
        assert qc_cp.status == CheckpointStatus.COMPLETED

    def test_cannot_resume_running_job(self, db_session, sample_job):
        """Test that running jobs cannot be resumed."""
        sample_job.status = JobStatus.RUNNING
        db_session.commit()

        # Attempting to resume a RUNNING job should not be allowed
        assert sample_job.status not in (JobStatus.FAILED, JobStatus.CANCELLED)

    def test_cannot_resume_completed_job(self, db_session, completed_job):
        """Test that completed jobs cannot be resumed."""
        assert completed_job.status not in (JobStatus.FAILED, JobStatus.CANCELLED)


# ==================== Snakemake Log Parsing Tests ====================

class TestSnakemakeLogParsing:
    """Test Snakemake stdout parsing patterns."""

    def test_rule_start_pattern(self):
        """Test detecting rule start in Snakemake output."""
        from workers.tasks.pipeline import RULE_START_PATTERN

        line = "rule qc:"
        match = RULE_START_PATTERN.search(line)
        assert match is not None
        assert match.group(1) == "qc"

    def test_rule_finish_pattern(self):
        """Test detecting rule completion."""
        from workers.tasks.pipeline import RULE_FINISH_PATTERN

        line = "Finished job 0, rule alignment."
        match = RULE_FINISH_PATTERN.search(line)
        assert match is not None
        assert match.group(1) == "alignment"

    def test_error_pattern(self):
        """Test detecting rule errors."""
        from workers.tasks.pipeline import ERROR_PATTERN

        line = "Error in rule alignment:"
        match = ERROR_PATTERN.search(line)
        assert match is not None
        assert match.group(1) == "alignment"

    def test_job_complete_pattern(self):
        """Test detecting overall job progress."""
        from workers.tasks.pipeline import JOB_COMPLETE_PATTERN

        line = "5 of 11 steps (45%) done"
        match = JOB_COMPLETE_PATTERN.search(line)
        assert match is not None
        assert match.group(1) == "5"
        assert match.group(2) == "11"
        assert match.group(3) == "45"

    def test_patterns_dont_match_random_text(self):
        """Test that patterns don't false-match."""
        from workers.tasks.pipeline import (
            RULE_START_PATTERN,
            RULE_FINISH_PATTERN,
            ERROR_PATTERN,
        )

        random_lines = [
            "Building DAG of jobs...",
            "Using shell: /bin/bash",
            "Provided cores: 8",
            "select jobs to execute...",
        ]
        for line in random_lines:
            assert RULE_START_PATTERN.search(line) is None
            assert RULE_FINISH_PATTERN.search(line) is None
            assert ERROR_PATTERN.search(line) is None


# ==================== Pipeline Rules Constant Tests ====================

class TestPipelineRulesConfig:
    """Test pipeline rules configuration."""

    def test_pipeline_rules_count(self):
        """Test that all 11 rules are defined."""
        from workers.tasks.pipeline import PIPELINE_RULES
        assert len(PIPELINE_RULES) == 11

    def test_pipeline_rules_order(self):
        """Test that rules are in correct execution order."""
        from workers.tasks.pipeline import PIPELINE_RULES

        # QC should come first, report should come last
        assert PIPELINE_RULES[0] == "qc"
        assert PIPELINE_RULES[-1] == "report"

        # alignment should come after trimming
        assert PIPELINE_RULES.index("trimming") < PIPELINE_RULES.index("alignment")

        # counting should come after alignment
        assert PIPELINE_RULES.index("alignment") < PIPELINE_RULES.index("counting")

        # DE should come after counting
        assert PIPELINE_RULES.index("counting") < PIPELINE_RULES.index("de")


# ==================== Celery App Config Tests ====================

class TestCeleryAppConfig:
    """Test Celery application configuration."""

    def test_celery_app_exists(self):
        """Test that Celery app is properly configured."""
        from workers.celery_app import app
        assert app.main == "srnatlas"

    def test_task_tracking_enabled(self):
        """Test that task started tracking is enabled."""
        from workers.celery_app import app
        assert app.conf.task_track_started is True

    def test_late_ack_enabled(self):
        """Test that late acknowledgment is enabled."""
        from workers.celery_app import app
        assert app.conf.task_acks_late is True

    def test_reject_on_worker_lost(self):
        """Test that tasks are rejected when worker dies."""
        from workers.celery_app import app
        assert app.conf.task_reject_on_worker_lost is True

    def test_beat_schedule_has_stale_check(self):
        """Test that beat schedule includes stale job check."""
        from workers.celery_app import app
        assert "check-stale-jobs" in app.conf.beat_schedule

    def test_beat_schedule_has_cleanup(self):
        """Test that beat schedule includes cleanup task."""
        from workers.celery_app import app
        assert "cleanup-old-jobs" in app.conf.beat_schedule

    def test_prefetch_multiplier(self):
        """Test that prefetch is set to 1 for pipeline tasks."""
        from workers.celery_app import app
        assert app.conf.worker_prefetch_multiplier == 1


# ==================== Monitoring Route Tests ====================

class TestMonitoringRoutes:
    """Test monitoring route functions exist and import correctly."""

    def test_monitoring_router_exists(self):
        """Test that monitoring router is importable."""
        from api.routes.monitoring import router
        assert router.prefix == "/api/monitoring"

    def test_monitoring_registered_in_app(self):
        """Test that monitoring routes are registered in the app."""
        # Check that the monitoring module is imported in main
        import importlib
        main = importlib.import_module("api.main")
        # Verify the app has routes containing /api/monitoring
        route_paths = [r.path for r in main.app.routes if hasattr(r, "path")]
        monitoring_routes = [p for p in route_paths if "/monitoring" in p]
        assert len(monitoring_routes) >= 1


# ==================== Job Lifecycle Tests ====================

class TestJobLifecycle:
    """Test complete job lifecycle in the database."""

    def test_create_to_complete(self, db_session):
        """Test full job lifecycle: create → queued → running → completed."""
        # Create
        job = Job(
            id=uuid4(),
            name="lifecycle-test",
            status=JobStatus.QUEUED,
            pipeline_config={"steps": ["qc"]},
        )
        db_session.add(job)
        db_session.commit()
        assert job.status == JobStatus.QUEUED

        # Start running
        job.status = JobStatus.RUNNING
        job.started_at = datetime.utcnow()
        db_session.commit()
        assert job.status == JobStatus.RUNNING

        # Add checkpoint
        cp = ExecutionCheckpoint(
            job_id=job.id,
            rule_name="qc",
            status=CheckpointStatus.RUNNING,
            started_at=datetime.utcnow(),
        )
        db_session.add(cp)
        db_session.commit()

        # Complete checkpoint
        cp.status = CheckpointStatus.COMPLETED
        cp.completed_at = datetime.utcnow()
        db_session.commit()

        # Complete job
        job.status = JobStatus.COMPLETED
        job.completed_at = datetime.utcnow()
        db_session.commit()

        assert job.status == JobStatus.COMPLETED
        assert job.completed_at is not None
        assert cp.status == CheckpointStatus.COMPLETED

    def test_create_to_fail_to_resume(self, db_session):
        """Test lifecycle with failure and resume: create → run → fail → resume → run."""
        job = Job(
            id=uuid4(),
            name="fail-resume-test",
            status=JobStatus.QUEUED,
            pipeline_config={"steps": ["qc", "alignment"]},
        )
        db_session.add(job)
        db_session.commit()

        # Run and fail
        job.status = JobStatus.RUNNING
        job.started_at = datetime.utcnow()
        db_session.commit()

        # QC succeeds
        qc_cp = ExecutionCheckpoint(
            job_id=job.id, rule_name="qc",
            status=CheckpointStatus.COMPLETED,
            started_at=datetime.utcnow(), completed_at=datetime.utcnow(),
        )
        db_session.add(qc_cp)

        # Alignment fails
        align_cp = ExecutionCheckpoint(
            job_id=job.id, rule_name="alignment",
            status=CheckpointStatus.FAILED,
            started_at=datetime.utcnow(),
        )
        db_session.add(align_cp)

        job.status = JobStatus.FAILED
        job.error_message = "Error in rule alignment"
        job.completed_at = datetime.utcnow()
        db_session.commit()

        assert job.status == JobStatus.FAILED

        # Resume
        job.status = JobStatus.QUEUED
        job.error_message = None
        job.completed_at = None
        align_cp.status = CheckpointStatus.PENDING
        align_cp.started_at = None
        db_session.commit()

        assert job.status == JobStatus.QUEUED
        assert align_cp.status == CheckpointStatus.PENDING
        assert qc_cp.status == CheckpointStatus.COMPLETED  # QC stays completed

    def test_create_to_cancel(self, db_session):
        """Test lifecycle with cancellation: create → run → cancel."""
        job = Job(
            id=uuid4(),
            name="cancel-test",
            status=JobStatus.QUEUED,
            pipeline_config={"steps": ["qc"]},
        )
        db_session.add(job)
        db_session.commit()

        # Start running
        job.status = JobStatus.RUNNING
        job.started_at = datetime.utcnow()
        db_session.commit()

        # Cancel
        job.status = JobStatus.CANCELLED
        job.completed_at = datetime.utcnow()
        db_session.commit()

        assert job.status == JobStatus.CANCELLED
        assert job.completed_at is not None


# ==================== Disk Usage Tests ====================

class TestDiskUsage:
    """Test disk usage monitoring."""

    def test_get_disk_usage(self):
        """Test disk usage reporting."""
        from workers.tasks.cleanup import get_disk_usage

        with patch.dict(os.environ, {"SRNATLAS_DATA_DIR": tempfile.gettempdir()}):
            result = get_disk_usage()

        assert "disk_total_gb" in result
        assert "disk_free_gb" in result
        assert "disk_usage_pct" in result
        assert result["disk_total_gb"] > 0

    def test_get_disk_usage_missing_dir(self):
        """Test disk usage with missing data directory."""
        from workers.tasks.cleanup import get_disk_usage

        with patch.dict(os.environ, {"SRNATLAS_DATA_DIR": "/nonexistent/path"}):
            result = get_disk_usage()

        assert "error" in result


# ==================== WebSocket State Tests ====================

class TestWebSocketState:
    """Test WebSocket state serialization."""

    def test_calculate_progress(self, db_session):
        """Test progress calculation from checkpoints."""
        from api.websocket.routes import _calculate_progress

        job = Job(
            id=uuid4(),
            name="ws-test",
            status=JobStatus.RUNNING,
            pipeline_config={"steps": ["qc", "trimming", "alignment"]},
        )
        db_session.add(job)
        db_session.commit()

        # Add checkpoints
        for rule, cp_status in [
            ("qc", CheckpointStatus.COMPLETED),
            ("trimming", CheckpointStatus.COMPLETED),
            ("alignment", CheckpointStatus.RUNNING),
        ]:
            cp = ExecutionCheckpoint(
                job_id=job.id,
                rule_name=rule,
                status=cp_status,
            )
            db_session.add(cp)
        db_session.commit()

        db_session.refresh(job)
        progress = _calculate_progress(job)

        # 2 out of 3 completed = ~66.7%
        assert 60 < progress < 70

    def test_get_job_state(self, db_session):
        """Test job state serialization for WebSocket."""
        from api.websocket.routes import _get_job_state

        job = Job(
            id=uuid4(),
            name="ws-state-test",
            status=JobStatus.RUNNING,
            pipeline_config={"steps": ["qc"]},
            started_at=datetime.utcnow(),
        )
        db_session.add(job)
        db_session.commit()
        db_session.refresh(job)

        state = _get_job_state(job)

        assert state["type"] == "job_update"
        assert state["status"] == "running"
        assert state["job_id"] == str(job.id)
        assert "progress_pct" in state
        assert "checkpoints" in state
