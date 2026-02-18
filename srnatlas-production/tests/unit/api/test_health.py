"""
Integration tests for health check endpoints.

Tests the root and health check endpoints of the FastAPI application.
"""

import pytest
from fastapi.testclient import TestClient


class TestHealthEndpoints:
    """Test suite for health check endpoints."""

    def test_root_endpoint_returns_200(self, client: TestClient):
        """Test that root endpoint returns 200 status code."""
        response = client.get("/")
        assert response.status_code == 200

    def test_root_endpoint_returns_app_info(self, client: TestClient):
        """Test that root endpoint returns application information."""
        response = client.get("/")
        data = response.json()

        assert "name" in data
        assert data["name"] == "sRNAtlas API"
        assert "version" in data
        assert "description" in data

    def test_health_endpoint_returns_200(self, client: TestClient):
        """Test that health endpoint returns 200 status code."""
        response = client.get("/health")
        assert response.status_code == 200

    def test_health_endpoint_returns_healthy_status(self, client: TestClient):
        """Test that health endpoint indicates healthy status."""
        response = client.get("/health")
        data = response.json()

        assert "status" in data
        assert data["status"] == "healthy"

    def test_health_endpoint_returns_required_fields(self, client: TestClient):
        """Test that health endpoint returns all required fields."""
        response = client.get("/health")
        data = response.json()

        required_fields = ["status", "app_name", "version", "environment"]
        for field in required_fields:
            assert field in data, f"Missing field: {field}"

    def test_health_endpoint_app_name_is_srnatlas(self, client: TestClient):
        """Test that health endpoint reports correct app name."""
        response = client.get("/health")
        data = response.json()

        assert data["app_name"] == "sRNAtlas"
