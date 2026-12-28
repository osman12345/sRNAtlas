"""
Integration tests for reference genome management API endpoints.

Tests reference creation, listing, retrieval, and deletion,
including the new reference type, provenance, and counting strategy fields.
Also tests organism reference profile CRUD.
"""

from uuid import uuid4

import pytest
from fastapi.testclient import TestClient
from sqlalchemy.orm import Session

from api.models.database import (
    AlignmentStep,
    AlignmentStepMode,
    CountingStrategy,
    OrganismReferenceProfile,
    Reference,
    ReferenceSource,
    ReferenceType,
)


@pytest.fixture
def test_reference(test_db: Session):
    """
    Create a test reference in the database.

    Args:
        test_db: Test database session.

    Returns:
        Reference: Created reference instance.
    """
    # Clear any existing test_reference before creating new one
    existing = test_db.query(Reference).filter(Reference.name == "test_reference").first()
    if existing:
        test_db.delete(existing)
        test_db.commit()

    reference = Reference(
        id=uuid4(),
        name="test_reference",
        organism="test_organism",
        fasta_path="/data/test_genome.fasta",
        annotation_path="/data/test_annotation.gff",
        reference_type=ReferenceType.MIRNA_MATURE,
        counting_strategy=CountingStrategy.PER_ENTRY,
        source_database=ReferenceSource.MIRBASE,
        source_version="22.1",
        species_filter="hsa",
        entry_count=2656,
    )
    test_db.add(reference)
    test_db.commit()
    test_db.refresh(reference)
    return reference


class TestReferenceCreation:
    """Test suite for reference creation endpoints."""

    def test_create_reference_returns_201(self, client: TestClient):
        """Test that creating a reference returns 201 status code."""
        ref_data = {
            "name": "test_reference",
            "organism": "test_organism",
            "fasta_path": "/data/genome.fasta",
            "annotation_path": "/data/annotation.gff",
        }
        response = client.post("/api/references/", json=ref_data)
        assert response.status_code == 201

    def test_create_reference_returns_reference_response(self, client: TestClient):
        """Test that creating a reference returns reference response with required fields."""
        ref_data = {
            "name": "test_reference",
            "organism": "test_organism",
            "fasta_path": "/data/genome.fasta",
            "annotation_path": "/data/annotation.gff",
        }
        response = client.post("/api/references/", json=ref_data)
        data = response.json()

        assert "id" in data
        assert "name" in data
        assert data["name"] == "test_reference"
        assert "organism" in data
        assert data["organism"] == "test_organism"
        assert "fasta_path" in data
        assert "created_at" in data

    def test_create_reference_without_annotation_path(self, client: TestClient):
        """Test that creating a reference without annotation_path is allowed."""
        ref_data = {
            "name": "test_reference",
            "organism": "test_organism",
            "fasta_path": "/data/genome.fasta",
        }
        response = client.post("/api/references/", json=ref_data)
        assert response.status_code == 201
        data = response.json()
        assert data["annotation_path"] is None

    def test_create_reference_with_duplicate_name_returns_409(self, client: TestClient, test_reference: Reference):
        """Test that creating a reference with duplicate name returns 409."""
        ref_data = {
            "name": "test_reference",  # Same as test_reference
            "organism": "different_organism",
            "fasta_path": "/data/genome.fasta",
        }
        response = client.post("/api/references/", json=ref_data)
        assert response.status_code == 409

    def test_create_reference_with_invalid_data_returns_422(self, client: TestClient):
        """Test that creating a reference with invalid data returns 422."""
        invalid_ref_data = {
            "name": "",  # Empty name is invalid
            "organism": "test_organism",
            "fasta_path": "/data/genome.fasta",
        }
        response = client.post("/api/references/", json=invalid_ref_data)
        assert response.status_code == 422

    def test_create_reference_without_required_fields_returns_422(self, client: TestClient):
        """Test that creating a reference without required fields returns 422."""
        incomplete_ref_data = {
            "name": "test_reference",
            # Missing organism and fasta_path
        }
        response = client.post("/api/references/", json=incomplete_ref_data)
        assert response.status_code == 422

    def test_create_reference_with_type_and_provenance(self, client: TestClient):
        """Test creating a reference with full type and provenance metadata."""
        ref_data = {
            "name": "mirbase_mature_hsa",
            "organism": "Homo sapiens",
            "fasta_path": "/data/references/mirbase_mature_hsa.fa",
            "reference_type": "mirna_mature",
            "counting_strategy": "per_entry",
            "source_database": "miRBase",
            "source_version": "22.1",
            "species_filter": "hsa",
            "entry_count": 2656,
            "file_checksum": "abc123def456",
        }
        response = client.post("/api/references/", json=ref_data)
        assert response.status_code == 201
        data = response.json()
        assert data["reference_type"] == "mirna_mature"
        assert data["counting_strategy"] == "per_entry"
        assert data["source_database"] == "miRBase"
        assert data["source_version"] == "22.1"
        assert data["species_filter"] == "hsa"
        assert data["entry_count"] == 2656

    def test_create_reference_defaults_to_custom_type(self, client: TestClient):
        """Test that references default to custom type when not specified."""
        ref_data = {
            "name": "test_reference",
            "organism": "test_organism",
            "fasta_path": "/data/genome.fasta",
        }
        response = client.post("/api/references/", json=ref_data)
        data = response.json()
        assert data["reference_type"] == "custom"
        assert data["counting_strategy"] == "per_entry"
        assert data["source_database"] == "manual"


class TestReferenceListing:
    """Test suite for reference listing endpoints."""

    def test_list_references_returns_200(self, client: TestClient):
        """Test that listing references returns 200 status code."""
        response = client.get("/api/references/")
        assert response.status_code == 200

    def test_list_references_returns_empty_list(self, client: TestClient):
        """Test that listing references with no references returns empty list."""
        response = client.get("/api/references/")
        data = response.json()

        assert isinstance(data, list)
        assert len(data) == 0

    def test_list_references_returns_created_references(self, client: TestClient, test_reference: Reference):
        """Test that listing references returns created references."""
        response = client.get("/api/references/")
        data = response.json()

        assert len(data) == 1
        assert data[0]["name"] == "test_reference"
        assert data[0]["organism"] == "test_organism"

    def test_list_references_respects_pagination_skip(self, client: TestClient, test_db: Session):
        """Test that reference listing respects skip parameter."""
        # Create multiple references
        for i in range(5):
            ref = Reference(
                id=uuid4(),
                name=f"reference_{i}",
                organism=f"organism_{i}",
                fasta_path=f"/data/genome_{i}.fasta",
            )
            test_db.add(ref)
        test_db.commit()

        # List references with skip
        response = client.get("/api/references/?skip=2")
        data = response.json()

        assert len(data) == 3

    def test_list_references_respects_pagination_limit(self, client: TestClient, test_db: Session):
        """Test that reference listing respects limit parameter."""
        # Create multiple references
        for i in range(5):
            ref = Reference(
                id=uuid4(),
                name=f"reference_{i}",
                organism=f"organism_{i}",
                fasta_path=f"/data/genome_{i}.fasta",
            )
            test_db.add(ref)
        test_db.commit()

        # List references with limit
        response = client.get("/api/references/?limit=2")
        data = response.json()

        assert len(data) == 2

    def test_list_references_filter_by_type(self, client: TestClient, test_db: Session):
        """Test filtering references by reference_type."""
        ref_mirna = Reference(
            id=uuid4(), name="mirna_ref", organism="human",
            fasta_path="/data/mirna.fa", reference_type=ReferenceType.MIRNA_MATURE,
        )
        ref_contam = Reference(
            id=uuid4(), name="contam_ref", organism="human",
            fasta_path="/data/contam.fa", reference_type=ReferenceType.CONTAMINANT,
        )
        test_db.add_all([ref_mirna, ref_contam])
        test_db.commit()

        response = client.get("/api/references/?reference_type=mirna_mature")
        data = response.json()
        assert len(data) == 1
        assert data[0]["reference_type"] == "mirna_mature"


class TestReferenceRetrieval:
    """Test suite for retrieving individual references."""

    def test_get_reference_returns_200(self, client: TestClient, test_reference: Reference):
        """Test that getting a reference returns 200 status code."""
        response = client.get(f"/api/references/{test_reference.id}")
        assert response.status_code == 200

    def test_get_reference_returns_reference_details(self, client: TestClient, test_reference: Reference):
        """Test that getting a reference returns reference details."""
        response = client.get(f"/api/references/{test_reference.id}")
        data = response.json()

        assert data["id"] == str(test_reference.id)
        assert data["name"] == test_reference.name
        assert data["organism"] == test_reference.organism
        assert data["fasta_path"] == test_reference.fasta_path

    def test_get_nonexistent_reference_returns_404(self, client: TestClient):
        """Test that getting a nonexistent reference returns 404."""
        fake_id = uuid4()
        response = client.get(f"/api/references/{fake_id}")
        assert response.status_code == 404

    def test_get_reference_includes_optional_fields(self, client: TestClient, test_reference: Reference):
        """Test that getting a reference includes optional fields."""
        response = client.get(f"/api/references/{test_reference.id}")
        data = response.json()

        assert "annotation_path" in data
        assert "index_prefix" in data
        assert "reference_type" in data
        assert "source_database" in data
        assert "source_version" in data

    def test_get_reference_provenance_fields(self, client: TestClient, test_reference: Reference):
        """Test that provenance fields are returned correctly."""
        response = client.get(f"/api/references/{test_reference.id}")
        data = response.json()

        assert data["reference_type"] == "mirna_mature"
        assert data["source_database"] == "miRBase"
        assert data["source_version"] == "22.1"
        assert data["species_filter"] == "hsa"
        assert data["entry_count"] == 2656


class TestReferenceDeletion:
    """Test suite for reference deletion endpoints."""

    def test_delete_reference_returns_204(self, client: TestClient, test_reference: Reference):
        """Test that deleting a reference returns 204 status code."""
        response = client.delete(f"/api/references/{test_reference.id}")
        assert response.status_code == 204

    def test_delete_reference_removes_from_database(self, client: TestClient, test_reference: Reference, test_db: Session):
        """Test that deleting a reference removes it from the database."""
        client.delete(f"/api/references/{test_reference.id}")

        # Verify reference is deleted
        deleted_ref = test_db.query(Reference).filter(Reference.id == test_reference.id).first()
        assert deleted_ref is None

    def test_delete_nonexistent_reference_returns_404(self, client: TestClient):
        """Test that deleting a nonexistent reference returns 404."""
        fake_id = uuid4()
        response = client.delete(f"/api/references/{fake_id}")
        assert response.status_code == 404


class TestOrganismReferenceProfiles:
    """Test suite for organism reference profile CRUD."""

    def test_create_profile_returns_201(self, client: TestClient, test_reference: Reference):
        """Test creating a profile with alignment steps."""
        profile_data = {
            "name": "Human miRNA profiling",
            "organism": "Homo sapiens",
            "description": "Standard human miRNA pipeline",
            "steps": [
                {
                    "step_id": "mirna_strict",
                    "reference_id": str(test_reference.id),
                    "priority": 0,
                    "mode": "subtract_and_count",
                    "mismatches": 0,
                },
                {
                    "step_id": "mirna_loose",
                    "reference_id": str(test_reference.id),
                    "priority": 1,
                    "mode": "count_only",
                    "mismatches": 1,
                    "pass_label": "loose",
                    "require_strict_hit": True,
                },
            ],
        }
        response = client.post("/api/profiles/", json=profile_data)
        assert response.status_code == 201
        data = response.json()
        assert data["name"] == "Human miRNA profiling"
        assert data["organism"] == "Homo sapiens"
        assert len(data["steps"]) == 2
        assert data["steps"][0]["step_id"] == "mirna_strict"
        assert data["steps"][1]["require_strict_hit"] is True

    def test_create_profile_without_steps(self, client: TestClient):
        """Test creating an empty profile (steps added later)."""
        profile_data = {
            "name": "Empty profile",
            "organism": "Homo sapiens",
        }
        response = client.post("/api/profiles/", json=profile_data)
        assert response.status_code == 201
        data = response.json()
        assert len(data["steps"]) == 0

    def test_create_profile_duplicate_name_returns_409(self, client: TestClient, test_reference: Reference):
        """Test that duplicate profile names return 409."""
        profile_data = {
            "name": "dup_profile",
            "organism": "Homo sapiens",
        }
        client.post("/api/profiles/", json=profile_data)
        response = client.post("/api/profiles/", json=profile_data)
        assert response.status_code == 409

    def test_create_profile_invalid_reference_returns_404(self, client: TestClient):
        """Test that referencing nonexistent reference in step returns 404."""
        fake_ref_id = str(uuid4())
        profile_data = {
            "name": "Bad profile",
            "organism": "Homo sapiens",
            "steps": [
                {
                    "step_id": "bad_step",
                    "reference_id": fake_ref_id,
                    "priority": 0,
                },
            ],
        }
        response = client.post("/api/profiles/", json=profile_data)
        assert response.status_code == 404

    def test_list_profiles_returns_200(self, client: TestClient):
        """Test listing profiles."""
        response = client.get("/api/profiles/")
        assert response.status_code == 200
        assert isinstance(response.json(), list)

    def test_get_profile_returns_steps(self, client: TestClient, test_reference: Reference):
        """Test getting a profile includes its alignment steps."""
        # Create profile
        profile_data = {
            "name": "test_get_profile",
            "organism": "Homo sapiens",
            "steps": [
                {
                    "step_id": "contaminant",
                    "reference_id": str(test_reference.id),
                    "priority": 0,
                    "mode": "subtract",
                    "mismatches": 0,
                },
            ],
        }
        create_resp = client.post("/api/profiles/", json=profile_data)
        profile_id = create_resp.json()["id"]

        # Retrieve
        response = client.get(f"/api/profiles/{profile_id}")
        assert response.status_code == 200
        data = response.json()
        assert len(data["steps"]) == 1
        assert data["steps"][0]["mode"] == "subtract"

    def test_delete_profile_returns_204(self, client: TestClient):
        """Test deleting a profile."""
        # Create
        profile_data = {
            "name": "delete_me",
            "organism": "Homo sapiens",
        }
        create_resp = client.post("/api/profiles/", json=profile_data)
        profile_id = create_resp.json()["id"]

        # Delete
        response = client.delete(f"/api/profiles/{profile_id}")
        assert response.status_code == 204

    def test_delete_nonexistent_profile_returns_404(self, client: TestClient):
        """Test deleting nonexistent profile."""
        response = client.delete(f"/api/profiles/{uuid4()}")
        assert response.status_code == 404

    def test_delete_builtin_profile_returns_403(self, client: TestClient, test_db: Session):
        """Test that built-in profiles cannot be deleted."""
        profile = OrganismReferenceProfile(
            id=uuid4(),
            name="builtin_profile",
            organism="Homo sapiens",
            is_builtin=True,
        )
        test_db.add(profile)
        test_db.commit()

        response = client.delete(f"/api/profiles/{profile.id}")
        assert response.status_code == 403
