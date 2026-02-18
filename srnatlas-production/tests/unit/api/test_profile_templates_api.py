"""
Tests for profile template API endpoints.

Tests GET /api/profiles/templates, /api/profiles/templates/{name},
and /api/profiles/supported-organisms.
"""

import sys
from pathlib import Path

import pytest

PROJECT_ROOT = Path(__file__).resolve().parents[3]
sys.path.insert(0, str(PROJECT_ROOT))


class TestListProfileTemplates:
    """Test GET /api/profiles/templates."""

    def test_returns_200(self, client):
        response = client.get("/api/profiles/templates")
        assert response.status_code == 200

    def test_returns_list(self, client):
        response = client.get("/api/profiles/templates")
        data = response.json()
        assert isinstance(data, list)
        assert len(data) > 0

    def test_includes_human_template(self, client):
        response = client.get("/api/profiles/templates")
        names = [t["name"] for t in response.json()]
        assert "human_standard" in names

    def test_includes_plant_template(self, client):
        response = client.get("/api/profiles/templates")
        names = [t["name"] for t in response.json()]
        assert "arabidopsis_standard" in names

    def test_filter_by_organism(self, client):
        response = client.get("/api/profiles/templates?organism=hsapiens")
        data = response.json()
        assert len(data) >= 1
        assert all(t["organism"] == "hsapiens" for t in data)

    def test_filter_by_nonexistent_organism(self, client):
        response = client.get("/api/profiles/templates?organism=unicornus")
        assert response.status_code == 200
        assert response.json() == []

    def test_template_has_expected_fields(self, client):
        response = client.get("/api/profiles/templates")
        template = response.json()[0]
        assert "name" in template
        assert "organism" in template
        assert "description" in template
        assert "step_count" in template
        assert "references_needed" in template


class TestGetProfileTemplate:
    """Test GET /api/profiles/templates/{name}."""

    def test_get_human_template(self, client):
        response = client.get("/api/profiles/templates/human_standard")
        assert response.status_code == 200
        data = response.json()
        assert data["name"] == "human_standard"
        assert data["organism"] == "hsapiens"
        assert "steps" in data

    def test_get_nonexistent_template_returns_404(self, client):
        response = client.get("/api/profiles/templates/nonexistent")
        assert response.status_code == 404


class TestListSupportedOrganisms:
    """Test GET /api/profiles/supported-organisms."""

    def test_returns_200(self, client):
        response = client.get("/api/profiles/supported-organisms")
        assert response.status_code == 200

    def test_returns_list_of_strings(self, client):
        response = client.get("/api/profiles/supported-organisms")
        data = response.json()
        assert isinstance(data, list)
        assert all(isinstance(o, str) for o in data)

    def test_includes_common_organisms(self, client):
        response = client.get("/api/profiles/supported-organisms")
        organisms = response.json()
        assert "hsapiens" in organisms
        assert "mmusculus" in organisms
        assert "athaliana" in organisms
