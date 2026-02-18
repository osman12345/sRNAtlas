"""
Tests for the reference download API endpoints.

Tests the /api/references/sources/available and /api/references/download
endpoints added in Step 3.
"""

import sys
from pathlib import Path
from uuid import uuid4
from unittest.mock import MagicMock, patch

import pytest
from sqlalchemy.orm import Session

# Add project root to path
PROJECT_ROOT = Path(__file__).resolve().parents[3]
sys.path.insert(0, str(PROJECT_ROOT))

from api.models.database import (
    Reference,
    ReferenceType,
    CountingStrategy,
    ReferenceSource,
)


@pytest.fixture
def test_reference(test_db: Session):
    """Create a test reference for download endpoint tests."""
    existing = test_db.query(Reference).filter(Reference.name == "download_test_ref").first()
    if existing:
        test_db.delete(existing)
        test_db.commit()

    reference = Reference(
        id=uuid4(),
        name="download_test_ref",
        organism="test_organism",
        fasta_path="/data/test_genome.fasta",
        reference_type=ReferenceType.MIRNA_MATURE,
        counting_strategy=CountingStrategy.PER_ENTRY,
        source_database=ReferenceSource.MIRBASE,
    )
    test_db.add(reference)
    test_db.commit()
    test_db.refresh(reference)
    return reference


class TestListDownloadSources:
    """Test GET /api/references/sources/available."""

    def test_list_sources_returns_200(self, client):
        response = client.get("/api/references/sources/available")
        assert response.status_code == 200

    def test_list_sources_returns_all_databases(self, client):
        response = client.get("/api/references/sources/available")
        data = response.json()
        expected_sources = [
            "miRBase", "MirGeneDB", "PmiREN", "Rfam", "RNAcentral",
            "GtRNAdb", "piRBase", "SILVA", "sRNAanno",
        ]
        for source in expected_sources:
            assert source in data, f"Missing source: {source}"

    def test_list_sources_includes_metadata(self, client):
        response = client.get("/api/references/sources/available")
        data = response.json()
        # Check one source has all expected fields
        mirbase = data.get("miRBase", {})
        assert "description" in mirbase
        assert "function" in mirbase
        assert "required_args" in mirbase
        assert "reference_type" in mirbase
        assert "organisms" in mirbase


class TestDownloadReferenceEndpoint:
    """Test POST /api/references/download."""

    def test_download_missing_source_returns_422(self, client):
        """Missing required 'source' param should return 422."""
        response = client.post(
            "/api/references/download",
            params={"name": "test", "organism": "hsapiens"},
        )
        assert response.status_code == 422

    def test_download_unknown_source_returns_422(self, client):
        """Unknown source database should return 422."""
        response = client.post(
            "/api/references/download",
            params={
                "source": "UnknownDB",
                "name": "test",
                "organism": "hsapiens",
            },
        )
        assert response.status_code == 422

    def test_download_mirbase_missing_species_code_returns_422(self, client):
        """miRBase download without species_code should return 422."""
        response = client.post(
            "/api/references/download",
            params={
                "source": "miRBase",
                "name": "test_mirbase",
                "organism": "hsapiens",
            },
        )
        assert response.status_code == 422

    def test_download_rfam_missing_taxon_id_returns_422(self, client):
        """Rfam download without taxon_id should return 422."""
        response = client.post(
            "/api/references/download",
            params={
                "source": "Rfam",
                "name": "test_rfam",
                "organism": "hsapiens",
            },
        )
        assert response.status_code == 422

    def test_download_duplicate_name_returns_409(self, client, test_reference):
        """Downloading with an existing reference name should return 409."""
        response = client.post(
            "/api/references/download",
            params={
                "source": "miRBase",
                "name": test_reference.name,
                "organism": "hsapiens",
                "species_code": "hsa",
            },
        )
        assert response.status_code == 409
