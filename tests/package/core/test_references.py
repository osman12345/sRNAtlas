"""
Tests for the expanded reference downloaders in core/references.py.

Tests cover:
- FASTA parsing helper
- All new downloader function signatures and return formats
- Checksum computation
- Available downloaders registry
- Error handling for failed downloads
"""

import sys
from pathlib import Path
from unittest.mock import MagicMock, patch

import pytest

# Add project root to path
PROJECT_ROOT = Path(__file__).resolve().parents[3]
sys.path.insert(0, str(PROJECT_ROOT))

from srnatlas.core.references import (
    _parse_fasta_content,
    compute_file_checksum,
    compute_content_checksum,
    get_available_downloaders,
    save_sequences_to_fasta,
    merge_fasta_files,
)


class TestParseFastaContent:
    """Test the shared FASTA parsing helper."""

    def test_parse_basic_fasta(self):
        content = ">seq1\nATCGATCG\n>seq2\nGGGGAAAA\n"
        result = _parse_fasta_content(content)
        assert len(result) == 2
        assert result["seq1"] == "ATCGATCG"
        assert result["seq2"] == "GGGGAAAA"

    def test_parse_rna_to_dna(self):
        """RNA sequences (U) should be converted to DNA (T)."""
        content = ">rna_seq\nAUCGAUCG\n"
        result = _parse_fasta_content(content)
        assert result["rna_seq"] == "ATCGATCG"

    def test_parse_multiline_sequences(self):
        content = ">seq1\nATCG\nATCG\n>seq2\nGGGG\nAAAA\n"
        result = _parse_fasta_content(content)
        assert result["seq1"] == "ATCGATCG"
        assert result["seq2"] == "GGGGAAAA"

    def test_parse_with_species_filter(self):
        content = ">hsa-miR-1\nATCG\n>mmu-miR-1\nGGGG\n>hsa-miR-2\nAAAA\n"
        result = _parse_fasta_content(content, species_filter="hsa")
        assert len(result) == 2
        assert "hsa-miR-1" in result
        assert "hsa-miR-2" in result
        assert "mmu-miR-1" not in result

    def test_parse_with_max_sequences(self):
        content = ">s1\nA\n>s2\nC\n>s3\nG\n>s4\nT\n"
        result = _parse_fasta_content(content, max_sequences=2)
        assert len(result) == 2

    def test_parse_empty_content(self):
        result = _parse_fasta_content("")
        assert result == {}

    def test_parse_skips_comment_lines(self):
        content = "# This is a comment\n>seq1\nATCG\n"
        result = _parse_fasta_content(content)
        assert len(result) == 1
        assert result["seq1"] == "ATCG"

    def test_parse_header_takes_first_token(self):
        content = ">seq1 some description here\nATCG\n"
        result = _parse_fasta_content(content)
        assert "seq1" in result


class TestChecksumFunctions:
    """Test checksum computation utilities."""

    def test_compute_content_checksum(self):
        result = compute_content_checksum(b"hello")
        assert isinstance(result, str)
        assert len(result) == 64  # SHA-256 hex digest

    def test_compute_content_checksum_deterministic(self):
        a = compute_content_checksum(b"test data")
        b = compute_content_checksum(b"test data")
        assert a == b

    def test_compute_content_checksum_different_inputs(self):
        a = compute_content_checksum(b"data1")
        b = compute_content_checksum(b"data2")
        assert a != b

    def test_compute_file_checksum(self, tmp_path):
        test_file = tmp_path / "test.fa"
        test_file.write_text(">seq1\nATCG\n")
        result = compute_file_checksum(test_file)
        assert isinstance(result, str)
        assert len(result) == 64


class TestSaveSequencesToFasta:
    """Test FASTA file writing."""

    def test_save_basic_sequences(self, tmp_path):
        seqs = {"seq1": "ATCG", "seq2": "GGGG"}
        output = tmp_path / "test.fa"
        result = save_sequences_to_fasta(seqs, output)
        assert result["status"] == "success"
        assert result["count"] == 2
        assert "checksum_sha256" in result
        assert output.exists()

    def test_save_creates_parent_dirs(self, tmp_path):
        seqs = {"seq1": "ATCG"}
        output = tmp_path / "nested" / "dir" / "test.fa"
        result = save_sequences_to_fasta(seqs, output)
        assert result["status"] == "success"
        assert output.exists()

    def test_save_validates_sequences(self, tmp_path):
        seqs = {"bad": "ATCG@@@"}
        output = tmp_path / "test.fa"
        result = save_sequences_to_fasta(seqs, output)
        assert result["status"] == "error"
        assert "invalid characters" in result["error"].lower()

    def test_save_content_is_valid_fasta(self, tmp_path):
        seqs = {"seq1": "ATCG", "seq2": "GGGG"}
        output = tmp_path / "test.fa"
        save_sequences_to_fasta(seqs, output)
        content = output.read_text()
        assert ">seq1\n" in content
        assert "ATCG\n" in content


class TestMergeFastaFiles:
    """Test FASTA file merging."""

    def test_merge_two_files(self, tmp_path):
        f1 = tmp_path / "a.fa"
        f2 = tmp_path / "b.fa"
        f1.write_text(">s1\nATCG\n")
        f2.write_text(">s2\nGGGG\n")
        output = tmp_path / "merged.fa"
        result = merge_fasta_files([f1, f2], output)
        assert result["status"] == "success"
        assert result["input_sequences"] == 2

    def test_merge_with_deduplication(self, tmp_path):
        f1 = tmp_path / "a.fa"
        f2 = tmp_path / "b.fa"
        f1.write_text(">s1\nATCG\n")
        f2.write_text(">s2\nATCG\n")  # Same sequence, different ID
        output = tmp_path / "merged.fa"
        result = merge_fasta_files([f1, f2], output, deduplicate=True)
        assert result["status"] == "success"
        assert result["output_sequences"] == 1


class TestGetAvailableDownloaders:
    """Test the downloader registry."""

    def test_returns_dict(self):
        result = get_available_downloaders()
        assert isinstance(result, dict)
        assert len(result) > 0

    def test_includes_all_sources(self):
        result = get_available_downloaders()
        expected = [
            "miRBase", "MirGeneDB", "PmiREN", "Rfam", "RNAcentral",
            "GtRNAdb", "piRBase", "SILVA", "sRNAanno",
        ]
        for source in expected:
            assert source in result, f"Missing source: {source}"

    def test_each_source_has_required_fields(self):
        result = get_available_downloaders()
        for source_name, meta in result.items():
            assert "description" in meta, f"{source_name} missing description"
            assert "function" in meta, f"{source_name} missing function"
            assert "required_args" in meta, f"{source_name} missing required_args"
            assert "reference_type" in meta, f"{source_name} missing reference_type"
            assert "organisms" in meta, f"{source_name} missing organisms"


class TestDownloaderFunctionSignatures:
    """Verify all downloader functions exist and have correct signatures."""

    def test_fetch_mirbase_exists(self):
        from srnatlas.core.references import fetch_mirbase_sequences
        assert callable(fetch_mirbase_sequences)

    def test_fetch_mirgenedb_exists(self):
        from srnatlas.core.references import fetch_mirgenedb_sequences
        assert callable(fetch_mirgenedb_sequences)

    def test_fetch_pmiren_exists(self):
        from srnatlas.core.references import fetch_pmiren_sequences
        assert callable(fetch_pmiren_sequences)

    def test_fetch_rfam_exists(self):
        from srnatlas.core.references import fetch_rfam_sequences
        assert callable(fetch_rfam_sequences)

    def test_fetch_rnacentral_exists(self):
        from srnatlas.core.references import fetch_rnacentral_sequences
        assert callable(fetch_rnacentral_sequences)

    def test_fetch_gtrnadb_exists(self):
        from srnatlas.core.references import fetch_gtrnadb_sequences
        assert callable(fetch_gtrnadb_sequences)

    def test_fetch_pirbase_exists(self):
        from srnatlas.core.references import fetch_pirbase_sequences
        assert callable(fetch_pirbase_sequences)

    def test_fetch_silva_exists(self):
        from srnatlas.core.references import fetch_silva_sequences
        assert callable(fetch_silva_sequences)

    def test_fetch_srnaanno_exists(self):
        from srnatlas.core.references import fetch_srnaanno_sequences
        assert callable(fetch_srnaanno_sequences)


class TestDownloaderReturnFormat:
    """Verify each downloader returns the correct dict format on failure."""

    @patch("srnatlas.core.references.download_with_retry", return_value=None)
    def test_mirgenedb_failure_returns_error_dict(self, mock_dl):
        from srnatlas.core.references import fetch_mirgenedb_sequences
        result = fetch_mirgenedb_sequences("Homo_sapiens")
        assert result["status"] == "error"
        assert "error" in result

    @patch("srnatlas.core.references.download_with_retry", return_value=None)
    def test_pmiren_failure_returns_error_dict(self, mock_dl):
        from srnatlas.core.references import fetch_pmiren_sequences
        result = fetch_pmiren_sequences("Ath")
        assert result["status"] == "error"
        assert "error" in result

    @patch("srnatlas.core.references.download_with_retry", return_value=None)
    def test_gtrnadb_failure_returns_error_dict(self, mock_dl):
        from srnatlas.core.references import fetch_gtrnadb_sequences
        result = fetch_gtrnadb_sequences("Hsapi38")
        assert result["status"] == "error"
        assert "error" in result

    @patch("srnatlas.core.references.download_with_retry", return_value=None)
    def test_pirbase_failure_returns_error_dict(self, mock_dl):
        from srnatlas.core.references import fetch_pirbase_sequences
        result = fetch_pirbase_sequences("hsa")
        assert result["status"] == "error"
        assert "error" in result

    @patch("srnatlas.core.references.download_with_retry", return_value=None)
    def test_silva_failure_returns_error_dict(self, mock_dl):
        from srnatlas.core.references import fetch_silva_sequences
        result = fetch_silva_sequences("SSU")
        assert result["status"] == "error"
        assert "error" in result

    @patch("srnatlas.core.references.download_with_retry", return_value=None)
    def test_srnaanno_failure_returns_error_dict(self, mock_dl):
        from srnatlas.core.references import fetch_srnaanno_sequences
        result = fetch_srnaanno_sequences("ath")
        assert result["status"] == "error"
        assert "error" in result


class TestDownloaderSuccessFormat:
    """Verify each new downloader returns correct provenance on success."""

    def _mock_response(self, text):
        """Create a mock response with FASTA content."""
        resp = MagicMock()
        resp.text = text
        resp.url = "https://example.com/test.fa"
        return resp

    @patch("srnatlas.core.references.download_with_retry")
    def test_mirgenedb_success_has_provenance(self, mock_dl):
        mock_dl.return_value = self._mock_response(">hsa-miR-1\nATCG\n")
        from srnatlas.core.references import fetch_mirgenedb_sequences
        result = fetch_mirgenedb_sequences("Homo_sapiens")
        assert result["status"] == "success"
        assert result["source_database"] == "MirGeneDB"
        assert result["count"] == 1
        assert "download_date" in result

    @patch("srnatlas.core.references.download_with_retry")
    def test_pmiren_success_has_provenance(self, mock_dl):
        mock_dl.return_value = self._mock_response(">ath-miR-1\nATCG\n")
        from srnatlas.core.references import fetch_pmiren_sequences
        result = fetch_pmiren_sequences("Ath")
        assert result["status"] == "success"
        assert result["source_database"] == "PmiREN"
        assert result["count"] == 1

    @patch("srnatlas.core.references.download_with_retry")
    def test_gtrnadb_success_has_provenance(self, mock_dl):
        mock_dl.return_value = self._mock_response(">tRNA-Ala\nATCGATCG\n")
        from srnatlas.core.references import fetch_gtrnadb_sequences
        result = fetch_gtrnadb_sequences("Hsapi38")
        assert result["status"] == "success"
        assert result["source_database"] == "GtRNAdb"

    @patch("srnatlas.core.references.download_with_retry")
    def test_pirbase_success_has_provenance(self, mock_dl):
        resp = self._mock_response(">piR-001\nATCGATCGATCGATCG\n")
        mock_dl.return_value = resp
        from srnatlas.core.references import fetch_pirbase_sequences
        result = fetch_pirbase_sequences("hsa")
        assert result["status"] == "success"
        assert result["source_database"] == "piRBase"

    @patch("srnatlas.core.references.download_with_retry")
    def test_srnaanno_success_has_provenance(self, mock_dl):
        mock_dl.return_value = self._mock_response(">ath-sRNA-1\nATCG\n")
        from srnatlas.core.references import fetch_srnaanno_sequences
        result = fetch_srnaanno_sequences("ath")
        assert result["status"] == "success"
        assert result["source_database"] == "sRNAanno"


class TestTaxonMappings:
    """Test convenience mappings for taxonomy IDs."""

    def test_common_taxon_ids_exist(self):
        from srnatlas.core.references import COMMON_TAXON_IDS
        assert COMMON_TAXON_IDS["hsapiens"] == 9606
        assert COMMON_TAXON_IDS["athaliana"] == 3702
        assert COMMON_TAXON_IDS["mmusculus"] == 10090

    def test_mirbase_species_to_taxon_exist(self):
        from srnatlas.core.references import MIRBASE_SPECIES_TO_TAXON
        assert MIRBASE_SPECIES_TO_TAXON["hsa"] == 9606
        assert MIRBASE_SPECIES_TO_TAXON["ath"] == 3702
        assert MIRBASE_SPECIES_TO_TAXON["mmu"] == 10090
