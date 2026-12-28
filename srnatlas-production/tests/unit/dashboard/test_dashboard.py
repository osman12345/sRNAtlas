"""
Tests for Phase 5: Dash Frontend.

Tests dashboard structure, page registration, API client, and component rendering.
"""

import os
from pathlib import Path
from unittest.mock import patch, MagicMock

import pytest


# ==================== File Structure Tests ====================

class TestDashboardStructure:
    """Test that all dashboard files exist and are properly structured."""

    DASHBOARD_DIR = Path(__file__).resolve().parents[3] / "dashboard"

    def test_app_entry_point_exists(self):
        assert (self.DASHBOARD_DIR / "app.py").exists()

    def test_api_client_exists(self):
        assert (self.DASHBOARD_DIR / "api_client.py").exists()

    def test_pages_directory_exists(self):
        assert (self.DASHBOARD_DIR / "pages").is_dir()

    def test_assets_directory_exists(self):
        assert (self.DASHBOARD_DIR / "assets").is_dir()

    def test_stylesheet_exists(self):
        assert (self.DASHBOARD_DIR / "assets" / "style.css").exists()

    @pytest.mark.parametrize("page", [
        "home.py",
        "submit.py",
        "jobs.py",
        "results.py",
        "samples.py",
        "references.py",
        "settings.py",
    ])
    def test_page_files_exist(self, page):
        assert (self.DASHBOARD_DIR / "pages" / page).exists()

    @pytest.mark.parametrize("page", [
        "home.py",
        "submit.py",
        "jobs.py",
        "results.py",
        "samples.py",
        "references.py",
        "settings.py",
    ])
    def test_pages_have_layout(self, page):
        """Test that each page defines a layout variable."""
        content = (self.DASHBOARD_DIR / "pages" / page).read_text()
        assert "layout" in content, f"{page} missing layout"

    @pytest.mark.parametrize("page", [
        "home.py",
        "submit.py",
        "jobs.py",
        "results.py",
        "samples.py",
        "references.py",
        "settings.py",
    ])
    def test_pages_register(self, page):
        """Test that each page calls dash.register_page."""
        content = (self.DASHBOARD_DIR / "pages" / page).read_text()
        assert "register_page" in content, f"{page} missing register_page call"

    @pytest.mark.parametrize("page", [
        "home.py",
        "submit.py",
        "jobs.py",
        "results.py",
        "samples.py",
        "references.py",
        "settings.py",
    ])
    def test_pages_use_bootstrap(self, page):
        """Test that pages use dash_bootstrap_components."""
        content = (self.DASHBOARD_DIR / "pages" / page).read_text()
        assert "dash_bootstrap_components" in content, f"{page} missing dbc import"


# ==================== API Client Tests ====================

class TestApiClient:
    """Test the API client wrapper functions."""

    def test_api_client_imports(self):
        """Test that API client can be imported."""
        from dashboard.api_client import (
            get_health,
            get_stats,
            list_jobs,
            get_job,
            create_job,
            cancel_job,
            resume_job,
            get_job_logs,
            get_job_checkpoints,
            get_job_results,
            list_samples,
            list_references,
            list_results,
        )

    def test_get_health_handles_failure(self):
        """Test health check handles connection failures gracefully."""
        from dashboard.api_client import get_health

        with patch("dashboard.api_client.requests.get", side_effect=ConnectionError("refused")):
            result = get_health()
            assert result["status"] == "unreachable"

    def test_list_jobs_handles_failure(self):
        """Test list_jobs returns empty on failure."""
        from dashboard.api_client import list_jobs

        with patch("dashboard.api_client.requests.get", side_effect=ConnectionError("refused")):
            result = list_jobs()
            assert result["jobs"] == []
            assert result["total"] == 0

    def test_get_stats_handles_failure(self):
        """Test get_stats handles connection failures gracefully."""
        from dashboard.api_client import get_stats

        with patch("dashboard.api_client.requests.get", side_effect=ConnectionError("refused")):
            result = get_stats()
            assert "error" in result

    def test_create_job_handles_failure(self):
        """Test create_job returns None on failure."""
        from dashboard.api_client import create_job

        with patch("dashboard.api_client.requests.post", side_effect=ConnectionError("refused")):
            result = create_job("test", {"steps": ["qc"]})
            assert result is None

    def test_cancel_job_handles_failure(self):
        """Test cancel_job returns False on failure."""
        from dashboard.api_client import cancel_job

        with patch("dashboard.api_client.requests.delete", side_effect=ConnectionError("refused")):
            result = cancel_job("fake-id")
            assert result is False

    def test_resume_job_handles_failure(self):
        """Test resume_job returns None on failure."""
        from dashboard.api_client import resume_job

        with patch("dashboard.api_client.requests.post", side_effect=ConnectionError("refused")):
            result = resume_job("fake-id")
            assert result is None

    def test_get_job_logs_handles_failure(self):
        """Test get_job_logs returns empty list on failure."""
        from dashboard.api_client import get_job_logs

        with patch("dashboard.api_client.requests.get", side_effect=ConnectionError("refused")):
            result = get_job_logs("fake-id")
            assert result == []

    def test_get_job_checkpoints_handles_failure(self):
        """Test get_job_checkpoints returns empty list on failure."""
        from dashboard.api_client import get_job_checkpoints

        with patch("dashboard.api_client.requests.get", side_effect=ConnectionError("refused")):
            result = get_job_checkpoints("fake-id")
            assert result == []

    def test_list_samples_handles_failure(self):
        """Test list_samples returns empty list on failure."""
        from dashboard.api_client import list_samples

        with patch("dashboard.api_client.requests.get", side_effect=ConnectionError("refused")):
            result = list_samples()
            assert result == []

    def test_list_references_handles_failure(self):
        """Test list_references returns empty list on failure."""
        from dashboard.api_client import list_references

        with patch("dashboard.api_client.requests.get", side_effect=ConnectionError("refused")):
            result = list_references()
            assert result == []

    def test_get_result_download_url(self):
        """Test download URL construction."""
        from dashboard.api_client import get_result_download_url

        url = get_result_download_url("abc-123")
        assert "/api/results/abc-123/download" in url

    def test_get_active_jobs_handles_failure(self):
        """Test get_active_jobs returns empty on failure."""
        from dashboard.api_client import get_active_jobs

        with patch("dashboard.api_client.requests.get", side_effect=ConnectionError("refused")):
            result = get_active_jobs()
            assert result["active_jobs"] == []
            assert result["count"] == 0

    def test_cleanup_job_handles_failure(self):
        """Test cleanup_job returns error on failure."""
        from dashboard.api_client import cleanup_job

        with patch("dashboard.api_client.requests.post", side_effect=ConnectionError("refused")):
            result = cleanup_job("fake-id")
            assert "error" in result

    def test_list_jobs_success(self):
        """Test list_jobs with successful response."""
        from dashboard.api_client import list_jobs

        mock_response = MagicMock()
        mock_response.ok = True
        mock_response.json.return_value = {"jobs": [{"id": "1", "name": "test"}], "total": 1}

        with patch("dashboard.api_client.requests.get", return_value=mock_response):
            result = list_jobs()
            assert result["total"] == 1
            assert len(result["jobs"]) == 1

    def test_create_job_success(self):
        """Test create_job with successful response."""
        from dashboard.api_client import create_job

        mock_response = MagicMock()
        mock_response.ok = True
        mock_response.json.return_value = {"id": "new-job-id", "name": "test", "status": "queued"}

        with patch("dashboard.api_client.requests.post", return_value=mock_response):
            result = create_job("test", {"steps": ["qc"]})
            assert result["id"] == "new-job-id"


# ==================== Page Content Tests ====================

class TestPageContent:
    """Test page content and structure."""

    DASHBOARD_DIR = Path(__file__).resolve().parents[3] / "dashboard"

    def test_home_has_stat_cards(self):
        """Test home page includes stat cards."""
        content = (self.DASHBOARD_DIR / "pages" / "home.py").read_text()
        assert "Total Jobs" in content
        assert "Running" in content
        assert "Completed" in content
        assert "Failed" in content

    def test_home_has_active_jobs_list(self):
        """Test home page includes active jobs section."""
        content = (self.DASHBOARD_DIR / "pages" / "home.py").read_text()
        assert "Active Jobs" in content
        assert "System Health" in content

    def test_submit_has_pipeline_steps(self):
        """Test submit page includes all pipeline steps."""
        content = (self.DASHBOARD_DIR / "pages" / "submit.py").read_text()
        for step in ["qc", "trimming", "alignment", "counting", "de", "enrichment",
                      "targets", "isomirs", "novel_mirna", "report"]:
            assert step in content, f"Missing step: {step}"

    def test_submit_has_organism_options(self):
        """Test submit page includes organism selection."""
        content = (self.DASHBOARD_DIR / "pages" / "submit.py").read_text()
        assert "hsapiens" in content
        assert "mmusculus" in content

    def test_submit_has_advanced_settings(self):
        """Test submit page has advanced settings section."""
        content = (self.DASHBOARD_DIR / "pages" / "submit.py").read_text()
        assert "Advanced Settings" in content
        assert "setting-threads" in content
        assert "setting-padj" in content

    def test_jobs_has_status_filter(self):
        """Test jobs page has status filter."""
        content = (self.DASHBOARD_DIR / "pages" / "jobs.py").read_text()
        assert "job-status-filter" in content
        assert "job-selector" in content

    def test_jobs_has_checkpoint_display(self):
        """Test jobs page shows checkpoints."""
        content = (self.DASHBOARD_DIR / "pages" / "jobs.py").read_text()
        assert "Pipeline Progress" in content
        assert "Logs" in content
        assert "Configuration" in content

    def test_jobs_has_action_buttons(self):
        """Test jobs page has cancel/resume/cleanup actions."""
        content = (self.DASHBOARD_DIR / "pages" / "jobs.py").read_text()
        assert "Cancel" in content
        assert "Resume" in content
        assert "Cleanup" in content

    def test_results_has_type_filter(self):
        """Test results page has type filter."""
        content = (self.DASHBOARD_DIR / "pages" / "results.py").read_text()
        assert "results-type-filter" in content
        assert "Download" in content

    def test_samples_has_add_form(self):
        """Test samples page has add sample form."""
        content = (self.DASHBOARD_DIR / "pages" / "samples.py").read_text()
        assert "sample-name" in content
        assert "sample-fastq" in content  # file browser component prefix

    def test_references_has_add_form(self):
        """Test references page has add reference form."""
        content = (self.DASHBOARD_DIR / "pages" / "references.py").read_text()
        assert "ref-name" in content
        assert "ref-genome-add" in content  # file browser component prefix
        assert "Build Index" in content

    def test_settings_has_health_check(self):
        """Test settings page has health check section."""
        content = (self.DASHBOARD_DIR / "pages" / "settings.py").read_text()
        assert "Component Health" in content
        assert "Storage" in content
        assert "Maintenance" in content


# ==================== App Configuration Tests ====================

class TestAppConfiguration:
    """Test Dash app configuration."""

    DASHBOARD_DIR = Path(__file__).resolve().parents[3] / "dashboard"

    def test_app_uses_pages(self):
        """Test app is configured for multi-page mode."""
        content = (self.DASHBOARD_DIR / "app.py").read_text()
        assert "use_pages=True" in content

    def test_app_uses_bootstrap(self):
        """Test app uses dash-bootstrap-components."""
        content = (self.DASHBOARD_DIR / "app.py").read_text()
        assert "dbc.themes" in content

    def test_app_has_sidebar(self):
        """Test app has sidebar navigation."""
        content = (self.DASHBOARD_DIR / "app.py").read_text()
        assert "sidebar" in content
        assert "Home" in content
        assert "Submit Job" in content
        assert "Job Status" in content
        assert "Results" in content
        assert "Samples" in content
        assert "References" in content
        assert "Settings" in content

    def test_app_has_auto_refresh(self):
        """Test app includes auto-refresh interval."""
        content = (self.DASHBOARD_DIR / "app.py").read_text()
        assert "global-refresh-interval" in content
        assert "Interval" in content

    def test_app_has_api_url_store(self):
        """Test app stores API URL."""
        content = (self.DASHBOARD_DIR / "app.py").read_text()
        assert "api-url-store" in content
        assert "SRNATLAS_API_URL" in content

    def test_app_exposes_server(self):
        """Test app exposes Flask server for Gunicorn."""
        content = (self.DASHBOARD_DIR / "app.py").read_text()
        assert "server = app.server" in content


# ==================== CSS Tests ====================

class TestStylesheet:
    """Test CSS stylesheet."""

    DASHBOARD_DIR = Path(__file__).resolve().parents[3] / "dashboard"

    def test_css_not_empty(self):
        """Test that stylesheet has content."""
        css = (self.DASHBOARD_DIR / "assets" / "style.css").read_text()
        assert len(css) > 100

    def test_css_has_sidebar_styles(self):
        """Test CSS has sidebar styles."""
        css = (self.DASHBOARD_DIR / "assets" / "style.css").read_text()
        assert ".nav-pills" in css

    def test_css_has_card_styles(self):
        """Test CSS has card styles."""
        css = (self.DASHBOARD_DIR / "assets" / "style.css").read_text()
        assert ".card" in css
