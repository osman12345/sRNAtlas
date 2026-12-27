"""
Tests for the novel miRNA discovery plugin architecture.

Tests cover:
- Data models (NovelMiRNACandidate, DiscoveryResult)
- Abstract backend interface compliance
- All four backends (MiRDeep2, MiRDeep-P2, ShortStack, BuiltinHeuristic)
- Backend registry and auto-selection
- Organism classification
- Helper functions (FASTQ collapse, output parsing)
- Plugin registration
"""

import json
import tempfile
from pathlib import Path
from unittest.mock import MagicMock, patch, mock_open

import pytest

from srnatlas.core.novel_mirna_plugins import (
    NovelMiRNACandidate,
    DiscoveryResult,
    NovelMiRNABackend,
    MiRDeep2Backend,
    MiRDeepP2Backend,
    ShortStackBackend,
    BuiltinHeuristicBackend,
    BACKEND_REGISTRY,
    PLANT_ORGANISMS,
    ANIMAL_ORGANISMS,
    classify_organism,
    get_available_backends,
    get_discovery_backend,
    register_backend,
    discover_novel_mirnas,
    _collapse_fastq_to_fasta,
    _parse_mirdeep2_output,
    _parse_mirdeep_p2_output,
    _parse_shortstack_output,
)


# ═══════════════════════════════════════════════════════════════════════
# NovelMiRNACandidate Tests
# ═══════════════════════════════════════════════════════════════════════


class TestNovelMiRNACandidate:
    """Tests for the NovelMiRNACandidate dataclass."""

    def test_basic_creation(self):
        """Test basic candidate creation with required fields."""
        c = NovelMiRNACandidate(
            candidate_id="novel_1",
            mature_sequence="UGAGGUAGUAGGUUGUAUAGUU",
        )
        assert c.candidate_id == "novel_1"
        assert c.mature_sequence == "UGAGGUAGUAGGUUGUAUAGUU"
        assert c.classification == "novel_miRNA"
        assert c.source_tool == ""

    def test_auto_computed_fields(self):
        """Test that post_init computes length, first_nt, GC content."""
        c = NovelMiRNACandidate(
            candidate_id="novel_1",
            mature_sequence="UGAGGUAGUAGGUUGUAUAGUU",
        )
        assert c.mature_length == 22
        assert c.first_nucleotide == "U"
        assert c.gc_content > 0

    def test_gc_content_calculation(self):
        """Test GC content calculation accuracy."""
        # 50% GC
        c = NovelMiRNACandidate(
            candidate_id="test_gc",
            mature_sequence="GCGCATATAT",
        )
        assert c.gc_content == 40.0  # 4 GC out of 10

    def test_gc_content_all_gc(self):
        """Test GC content with all GC bases."""
        c = NovelMiRNACandidate(
            candidate_id="test_gc",
            mature_sequence="GCGCGCGCGC",
        )
        assert c.gc_content == 100.0

    def test_gc_content_no_gc(self):
        """Test GC content with no GC bases."""
        c = NovelMiRNACandidate(
            candidate_id="test_gc",
            mature_sequence="ATATATAT",
        )
        assert c.gc_content == 0.0

    def test_explicit_fields_not_overridden(self):
        """Test that explicitly set fields are not overridden by post_init."""
        c = NovelMiRNACandidate(
            candidate_id="novel_1",
            mature_sequence="UGAGGUAGUAGGUUGUAUAGUU",
            mature_length=99,  # Explicit override
            first_nucleotide="A",  # Explicit override
            gc_content=50.0,  # Explicit override
        )
        assert c.mature_length == 99
        assert c.first_nucleotide == "A"
        assert c.gc_content == 50.0

    def test_to_dict(self):
        """Test serialization to dictionary."""
        c = NovelMiRNACandidate(
            candidate_id="novel_1",
            mature_sequence="UGAGGUAGU",
            score=0.85,
            read_count=150,
            source_tool="miRDeep2",
        )
        d = c.to_dict()
        assert d["candidate_id"] == "novel_1"
        assert d["score"] == 0.85
        assert d["read_count"] == 150
        assert d["source_tool"] == "miRDeep2"
        assert isinstance(d["additional_info"], dict)

    def test_to_dict_contains_all_fields(self):
        """Test that to_dict includes all expected fields."""
        c = NovelMiRNACandidate(
            candidate_id="test",
            mature_sequence="UGAGG",
        )
        d = c.to_dict()
        expected_keys = {
            "candidate_id", "mature_sequence", "star_sequence",
            "precursor_sequence", "precursor_structure", "chromosome",
            "start", "end", "strand", "score", "read_count", "mfe",
            "mature_length", "gc_content", "first_nucleotide",
            "source_tool", "classification", "additional_info",
        }
        assert set(d.keys()) == expected_keys

    def test_additional_info_dict(self):
        """Test additional_info field as a dict."""
        c = NovelMiRNACandidate(
            candidate_id="test",
            mature_sequence="UGAGG",
            additional_info={"hairpin_score": 0.9, "phasing": True},
        )
        assert c.additional_info["hairpin_score"] == 0.9
        assert c.additional_info["phasing"] is True

    def test_empty_sequence(self):
        """Test candidate with empty sequence doesn't crash."""
        c = NovelMiRNACandidate(
            candidate_id="empty",
            mature_sequence="",
        )
        assert c.mature_length == 0
        assert c.first_nucleotide == ""
        assert c.gc_content == 0.0  # Would be 0 due to empty sequence check


# ═══════════════════════════════════════════════════════════════════════
# DiscoveryResult Tests
# ═══════════════════════════════════════════════════════════════════════


class TestDiscoveryResult:
    """Tests for the DiscoveryResult dataclass."""

    def test_success_result(self):
        """Test creating a success result."""
        candidates = [
            NovelMiRNACandidate(candidate_id="c1", mature_sequence="UGAGG"),
            NovelMiRNACandidate(candidate_id="c2", mature_sequence="GCUAC"),
        ]
        r = DiscoveryResult(
            status="success",
            backend_name="miRDeep2",
            candidates=candidates,
        )
        assert r.status == "success"
        assert len(r.candidates) == 2

    def test_error_result(self):
        """Test creating an error result."""
        r = DiscoveryResult(
            status="error",
            backend_name="miRDeep2",
            error_message="Tool not found",
        )
        assert r.status == "error"
        assert r.error_message == "Tool not found"
        assert len(r.candidates) == 0

    def test_to_dict(self):
        """Test serialization to dictionary."""
        candidates = [
            NovelMiRNACandidate(candidate_id="c1", mature_sequence="UGAGG"),
        ]
        r = DiscoveryResult(
            status="success",
            backend_name="ShortStack",
            candidates=candidates,
            stats={"total_loci": 50},
            output_files={"results": "/path/Results.txt"},
        )
        d = r.to_dict()
        assert d["status"] == "success"
        assert d["total_candidates"] == 1
        assert d["stats"]["total_loci"] == 50
        assert len(d["candidates"]) == 1

    def test_empty_result(self):
        """Test result with no candidates."""
        r = DiscoveryResult(
            status="success",
            backend_name="builtin",
        )
        d = r.to_dict()
        assert d["total_candidates"] == 0
        assert d["candidates"] == []


# ═══════════════════════════════════════════════════════════════════════
# Backend Interface Tests
# ═══════════════════════════════════════════════════════════════════════


class TestBackendInterface:
    """Tests for the abstract backend interface."""

    def test_cannot_instantiate_abstract(self):
        """Test that NovelMiRNABackend cannot be instantiated directly."""
        with pytest.raises(TypeError):
            NovelMiRNABackend()

    def test_mirdeep2_is_backend(self):
        """Test MiRDeep2Backend is a NovelMiRNABackend."""
        assert isinstance(MiRDeep2Backend(), NovelMiRNABackend)

    def test_mirdeep_p2_is_backend(self):
        """Test MiRDeepP2Backend is a NovelMiRNABackend."""
        assert isinstance(MiRDeepP2Backend(), NovelMiRNABackend)

    def test_shortstack_is_backend(self):
        """Test ShortStackBackend is a NovelMiRNABackend."""
        assert isinstance(ShortStackBackend(), NovelMiRNABackend)

    def test_builtin_is_backend(self):
        """Test BuiltinHeuristicBackend is a NovelMiRNABackend."""
        assert isinstance(BuiltinHeuristicBackend(), NovelMiRNABackend)


# ═══════════════════════════════════════════════════════════════════════
# MiRDeep2Backend Tests
# ═══════════════════════════════════════════════════════════════════════


class TestMiRDeep2Backend:
    """Tests for the MiRDeep2 backend."""

    def test_name(self):
        assert MiRDeep2Backend().name == "miRDeep2"

    def test_version_command(self):
        assert MiRDeep2Backend().version_command == ["miRDeep2.pl"]

    def test_supported_organisms(self):
        assert MiRDeep2Backend().supported_organisms() == ["animal"]

    @patch("shutil.which", return_value=None)
    def test_not_available_when_missing(self, mock_which):
        """Test that backend reports unavailable when tools missing."""
        assert MiRDeep2Backend().is_available() is False

    @patch("shutil.which")
    def test_available_when_all_present(self, mock_which):
        """Test availability when all 4 dependencies present."""
        mock_which.return_value = "/usr/bin/mock"
        assert MiRDeep2Backend().is_available() is True
        # Should check all 4 tools
        assert mock_which.call_count == 4

    @patch("shutil.which", return_value=None)
    def test_discover_returns_error_when_unavailable(self, mock_which):
        """Test discover returns error when tools not installed."""
        result = MiRDeep2Backend().discover(
            unaligned_fastq=[Path("/fake.fq")],
            genome_fasta=Path("/fake.fa"),
        )
        assert result.status == "error"
        assert "not installed" in result.error_message


# ═══════════════════════════════════════════════════════════════════════
# MiRDeep-P2 Backend Tests
# ═══════════════════════════════════════════════════════════════════════


class TestMiRDeepP2Backend:
    """Tests for the miRDeep-P2 backend."""

    def test_name(self):
        assert MiRDeepP2Backend().name == "miRDeep-P2"

    def test_version_command(self):
        assert MiRDeepP2Backend().version_command == ["miRDP2.pl"]

    def test_supported_organisms(self):
        assert MiRDeepP2Backend().supported_organisms() == ["plant"]

    @patch("shutil.which", return_value=None)
    def test_not_available(self, mock_which):
        assert MiRDeepP2Backend().is_available() is False

    @patch("shutil.which")
    def test_available_when_present(self, mock_which):
        mock_which.return_value = "/usr/bin/mock"
        assert MiRDeepP2Backend().is_available() is True

    @patch("shutil.which", return_value=None)
    def test_discover_returns_error_when_unavailable(self, mock_which):
        result = MiRDeepP2Backend().discover(
            unaligned_fastq=[Path("/fake.fq")],
            genome_fasta=Path("/fake.fa"),
        )
        assert result.status == "error"
        assert "not installed" in result.error_message


# ═══════════════════════════════════════════════════════════════════════
# ShortStack Backend Tests
# ═══════════════════════════════════════════════════════════════════════


class TestShortStackBackend:
    """Tests for the ShortStack backend."""

    def test_name(self):
        assert ShortStackBackend().name == "ShortStack"

    def test_version_command(self):
        assert ShortStackBackend().version_command == ["ShortStack", "--version"]

    def test_supported_organisms(self):
        orgs = ShortStackBackend().supported_organisms()
        assert "animal" in orgs
        assert "plant" in orgs
        assert "all" in orgs

    @patch("shutil.which", return_value=None)
    def test_not_available(self, mock_which):
        assert ShortStackBackend().is_available() is False

    @patch("shutil.which", return_value="/usr/bin/ShortStack")
    def test_available(self, mock_which):
        assert ShortStackBackend().is_available() is True

    @patch("shutil.which", return_value=None)
    def test_discover_returns_error_when_unavailable(self, mock_which):
        result = ShortStackBackend().discover(
            unaligned_fastq=[Path("/fake.fq")],
            genome_fasta=Path("/fake.fa"),
        )
        assert result.status == "error"
        assert "not installed" in result.error_message


# ═══════════════════════════════════════════════════════════════════════
# BuiltinHeuristic Backend Tests
# ═══════════════════════════════════════════════════════════════════════


class TestBuiltinHeuristicBackend:
    """Tests for the built-in heuristic backend."""

    def test_name(self):
        assert BuiltinHeuristicBackend().name == "builtin_heuristic"

    def test_version_command_empty(self):
        assert BuiltinHeuristicBackend().version_command == []

    def test_always_available(self):
        """Built-in backend should always be available."""
        assert BuiltinHeuristicBackend().is_available() is True

    def test_supports_all_organisms(self):
        orgs = BuiltinHeuristicBackend().supported_organisms()
        assert "animal" in orgs
        assert "plant" in orgs
        assert "all" in orgs

    def test_discover_with_missing_files(self):
        """Test discover gracefully handles missing input files."""
        result = BuiltinHeuristicBackend().discover(
            unaligned_fastq=[Path("/nonexistent.fq")],
            genome_fasta=Path("/nonexistent.fa"),
        )
        assert result.status == "error"
        assert "No valid input" in result.error_message

    def test_discover_with_valid_fastq(self, tmp_path):
        """Test discover with real FASTQ file delegates to core.novel_mirna."""
        # Create a minimal FASTQ file
        fastq = tmp_path / "test.fq"
        reads = []
        for i in range(50):
            reads.append(f"@read_{i}")
            reads.append("UGAGGUAGUAGGUUGUAUAGUU")
            reads.append("+")
            reads.append("I" * 22)
        fastq.write_text("\n".join(reads) + "\n")

        genome = tmp_path / "genome.fa"
        genome.write_text(">chr1\nACGTACGTACGT\n")

        result = BuiltinHeuristicBackend().discover(
            unaligned_fastq=[fastq],
            genome_fasta=genome,
            min_reads=5,
        )
        # Should succeed (even if no candidates pass filters)
        assert result.status == "success"
        assert result.backend_name == "builtin_heuristic"


# ═══════════════════════════════════════════════════════════════════════
# Organism Classification Tests
# ═══════════════════════════════════════════════════════════════════════


class TestOrganismClassification:
    """Tests for classify_organism()."""

    def test_human(self):
        assert classify_organism("hsapiens") == "animal"

    def test_human_full_name(self):
        assert classify_organism("Homo_sapiens") == "animal"

    def test_mouse(self):
        assert classify_organism("mmusculus") == "animal"

    def test_mouse_common(self):
        assert classify_organism("mouse") == "animal"

    def test_drosophila(self):
        assert classify_organism("dmelanogaster") == "animal"

    def test_arabidopsis(self):
        assert classify_organism("athaliana") == "plant"

    def test_arabidopsis_full(self):
        assert classify_organism("arabidopsis") == "plant"

    def test_rice(self):
        assert classify_organism("oryza") == "plant"

    def test_rice_common(self):
        assert classify_organism("rice") == "plant"

    def test_maize(self):
        assert classify_organism("zmays") == "plant"

    def test_unknown_organism(self):
        assert classify_organism("alien_species_42") == "unknown"

    def test_case_insensitive(self):
        assert classify_organism("HSAPIENS") == "animal"

    def test_spaces_and_underscores_stripped(self):
        assert classify_organism("Homo sapiens") == "animal"
        assert classify_organism("homo_sapiens") == "animal"

    def test_zebrafish(self):
        assert classify_organism("drerio") == "animal"

    def test_soybean(self):
        assert classify_organism("soybean") == "plant"


# ═══════════════════════════════════════════════════════════════════════
# Backend Registry Tests
# ═══════════════════════════════════════════════════════════════════════


class TestBackendRegistry:
    """Tests for the backend registry and selection."""

    def test_registry_has_four_backends(self):
        """All four default backends should be registered."""
        assert "mirdeep2" in BACKEND_REGISTRY
        assert "mirdeep_p2" in BACKEND_REGISTRY
        assert "shortstack" in BACKEND_REGISTRY
        assert "builtin" in BACKEND_REGISTRY

    def test_get_available_backends(self):
        """get_available_backends should return info for all backends."""
        backends = get_available_backends()
        assert len(backends) >= 4
        for key, info in backends.items():
            assert "name" in info
            assert "available" in info
            assert "supported_organisms" in info

    def test_builtin_always_in_available(self):
        """Builtin backend should always show as available."""
        backends = get_available_backends()
        assert backends["builtin"]["available"] is True

    def test_get_discovery_backend_fallback(self):
        """Without external tools, should fall back to builtin."""
        with patch("shutil.which", return_value=None):
            backend = get_discovery_backend(organism="hsapiens")
            assert backend.name == "builtin_heuristic"

    def test_get_discovery_backend_preferred(self):
        """Explicit preferred backend should be used if available."""
        backend = get_discovery_backend(preferred_backend="builtin")
        assert backend.name == "builtin_heuristic"

    def test_get_discovery_backend_preferred_unavailable(self):
        """Unavailable preferred backend should fall back."""
        with patch("shutil.which", return_value=None):
            backend = get_discovery_backend(
                organism="hsapiens",
                preferred_backend="mirdeep2",
            )
            # mirdeep2 unavailable, should fall back
            assert backend.name == "builtin_heuristic"

    def test_get_discovery_backend_unknown_preferred(self):
        """Unknown preferred backend name should fall back."""
        backend = get_discovery_backend(preferred_backend="nonexistent_tool")
        # Should still return a valid backend
        assert isinstance(backend, NovelMiRNABackend)

    @patch("shutil.which")
    def test_animal_selects_mirdeep2_when_available(self, mock_which):
        """For animals, miRDeep2 should be preferred when available."""
        mock_which.return_value = "/usr/bin/mock"
        backend = get_discovery_backend(organism="hsapiens")
        assert backend.name == "miRDeep2"

    @patch("shutil.which")
    def test_plant_selects_mirdeep_p2_when_available(self, mock_which):
        """For plants, miRDeep-P2 should be preferred when available."""
        mock_which.return_value = "/usr/bin/mock"
        backend = get_discovery_backend(organism="athaliana")
        assert backend.name == "miRDeep-P2"

    @patch("shutil.which")
    def test_unknown_selects_shortstack_when_available(self, mock_which):
        """For unknown organisms, ShortStack should be preferred."""
        mock_which.return_value = "/usr/bin/mock"
        backend = get_discovery_backend(organism="alien_species")
        assert backend.name == "ShortStack"


# ═══════════════════════════════════════════════════════════════════════
# Plugin Registration Tests
# ═══════════════════════════════════════════════════════════════════════


class TestPluginRegistration:
    """Tests for register_backend()."""

    def test_register_custom_backend(self):
        """Test registering a custom backend."""
        class CustomBackend(NovelMiRNABackend):
            @property
            def name(self):
                return "custom_tool"
            @property
            def version_command(self):
                return ["custom_tool", "--version"]
            def is_available(self):
                return False
            def supported_organisms(self):
                return ["all"]
            def discover(self, unaligned_fastq, genome_fasta, **kwargs):
                return DiscoveryResult(status="error", backend_name="custom_tool")

        custom = CustomBackend()
        register_backend("custom", custom)
        assert "custom" in BACKEND_REGISTRY
        assert BACKEND_REGISTRY["custom"].name == "custom_tool"

        # Clean up
        del BACKEND_REGISTRY["custom"]

    def test_register_non_backend_raises_error(self):
        """Test that registering a non-backend raises TypeError."""
        with pytest.raises(TypeError):
            register_backend("bad", "not a backend")

    def test_register_overwrites_existing(self):
        """Test that registering with existing key overwrites."""
        original = BACKEND_REGISTRY.get("builtin")
        try:
            class NewBuiltin(NovelMiRNABackend):
                @property
                def name(self):
                    return "new_builtin"
                @property
                def version_command(self):
                    return []
                def is_available(self):
                    return True
                def supported_organisms(self):
                    return ["all"]
                def discover(self, unaligned_fastq, genome_fasta, **kwargs):
                    return DiscoveryResult(status="success", backend_name="new_builtin")

            register_backend("builtin", NewBuiltin())
            assert BACKEND_REGISTRY["builtin"].name == "new_builtin"
        finally:
            # Restore original
            BACKEND_REGISTRY["builtin"] = original


# ═══════════════════════════════════════════════════════════════════════
# High-Level API Tests
# ═══════════════════════════════════════════════════════════════════════


class TestDiscoverNovelMirnas:
    """Tests for the high-level discover_novel_mirnas() function."""

    def test_returns_discovery_result(self, tmp_path):
        """Test that discover_novel_mirnas returns a DiscoveryResult."""
        fastq = tmp_path / "test.fq"
        reads = []
        for i in range(20):
            reads.append(f"@read_{i}")
            reads.append("UGAGGUAGUAGGUUGUAUAGUU")
            reads.append("+")
            reads.append("I" * 22)
        fastq.write_text("\n".join(reads) + "\n")

        genome = tmp_path / "genome.fa"
        genome.write_text(">chr1\nACGT\n")

        result = discover_novel_mirnas(
            unaligned_fastq=[fastq],
            genome_fasta=genome,
            organism="hsapiens",
            min_reads=5,
        )
        assert isinstance(result, DiscoveryResult)
        assert result.backend_name  # Should have a backend name

    def test_candidates_sorted_by_score(self, tmp_path):
        """Test that candidates are sorted by score descending."""
        fastq = tmp_path / "test.fq"
        # Create reads with different sequences for multiple candidates
        reads = []
        for i in range(100):
            reads.append(f"@read_{i}")
            if i < 50:
                reads.append("UGAGGUAGUAGGUUGUAUAGUU")
            else:
                reads.append("AAAAUUUUCCCCGGGGAAAUUU")
            reads.append("+")
            reads.append("I" * 22)
        fastq.write_text("\n".join(reads) + "\n")

        genome = tmp_path / "genome.fa"
        genome.write_text(">chr1\nACGT\n")

        result = discover_novel_mirnas(
            unaligned_fastq=[fastq],
            genome_fasta=genome,
            min_reads=5,
        )
        if len(result.candidates) >= 2:
            for i in range(len(result.candidates) - 1):
                assert result.candidates[i].score >= result.candidates[i + 1].score


# ═══════════════════════════════════════════════════════════════════════
# FASTQ Collapse Helper Tests
# ═══════════════════════════════════════════════════════════════════════


class TestCollapseFastqToFasta:
    """Tests for _collapse_fastq_to_fasta()."""

    def test_basic_collapse(self, tmp_path):
        """Test collapsing FASTQ to FASTA with unique counts."""
        fq = tmp_path / "test.fq"
        reads = []
        # Write 10 copies of seq_A, 5 copies of seq_B
        for i in range(10):
            reads.append(f"@read_A_{i}")
            reads.append("UGAGGUAGUAGGUUGUAUAGUU")
            reads.append("+")
            reads.append("I" * 22)
        for i in range(5):
            reads.append(f"@read_B_{i}")
            reads.append("GCUACUUACGAUUGCACUGUU")
            reads.append("+")
            reads.append("I" * 21)
        fq.write_text("\n".join(reads) + "\n")

        output_fa = tmp_path / "collapsed.fa"
        count = _collapse_fastq_to_fasta([fq], output_fa, min_count=1)

        assert output_fa.exists()
        assert count == 2  # Two unique sequences

        content = output_fa.read_text()
        assert "_x10" in content  # 10 copies of seq_A
        assert "_x5" in content   # 5 copies of seq_B

    def test_min_count_filter(self, tmp_path):
        """Test that sequences below min_count are excluded."""
        fq = tmp_path / "test.fq"
        reads = []
        # 10 copies of one seq, 2 copies of another
        for i in range(10):
            reads.append(f"@read_A_{i}")
            reads.append("UGAGGUAGUAGGUUGUAUAGUU")
            reads.append("+")
            reads.append("I" * 22)
        for i in range(2):
            reads.append(f"@read_B_{i}")
            reads.append("GCUACUUACGAUUGCACUGUU")
            reads.append("+")
            reads.append("I" * 21)
        fq.write_text("\n".join(reads) + "\n")

        output_fa = tmp_path / "collapsed.fa"
        count = _collapse_fastq_to_fasta([fq], output_fa, min_count=5)

        assert count == 1  # Only seq_A passes

    def test_n_containing_reads_excluded(self, tmp_path):
        """Test that reads containing N are excluded."""
        fq = tmp_path / "test.fq"
        reads = [
            "@read_1", "UGAGNGUAGUU", "+", "I" * 11,
            "@read_2", "UGAGGUAGUU", "+", "I" * 10,
        ]
        fq.write_text("\n".join(reads) + "\n")

        output_fa = tmp_path / "collapsed.fa"
        count = _collapse_fastq_to_fasta([fq], output_fa, min_count=1)

        assert count == 1  # Only the non-N read
        content = output_fa.read_text()
        assert "N" not in content.split("\n")[1]

    def test_gzipped_input(self, tmp_path):
        """Test reading gzipped FASTQ."""
        import gzip

        fq_gz = tmp_path / "test.fq.gz"
        reads = "@read_1\nUGAGGUAGUAGGU\n+\nIIIIIIIIIIIII\n"
        with gzip.open(fq_gz, "wt") as f:
            f.write(reads)

        output_fa = tmp_path / "collapsed.fa"
        count = _collapse_fastq_to_fasta([fq_gz], output_fa, min_count=1)
        assert count == 1

    def test_multiple_input_files(self, tmp_path):
        """Test collapsing from multiple FASTQ files."""
        fq1 = tmp_path / "sample1.fq"
        fq2 = tmp_path / "sample2.fq"

        reads1 = "@r1\nUGAGGUAGUAGGUUGUAUAGUU\n+\n" + "I" * 22 + "\n"
        reads2 = "@r2\nUGAGGUAGUAGGUUGUAUAGUU\n+\n" + "I" * 22 + "\n"
        fq1.write_text(reads1)
        fq2.write_text(reads2)

        output_fa = tmp_path / "collapsed.fa"
        count = _collapse_fastq_to_fasta([fq1, fq2], output_fa, min_count=1)

        assert count == 1  # Same sequence, counted twice
        content = output_fa.read_text()
        assert "_x2" in content

    def test_empty_input(self, tmp_path):
        """Test with no existing input files."""
        output_fa = tmp_path / "collapsed.fa"
        count = _collapse_fastq_to_fasta([Path("/nonexistent.fq")], output_fa, min_count=1)
        assert count == 0


# ═══════════════════════════════════════════════════════════════════════
# Output Parser Tests
# ═══════════════════════════════════════════════════════════════════════


class TestParseMiRDeep2Output:
    """Tests for _parse_mirdeep2_output()."""

    def test_parse_empty_dir(self, tmp_path):
        """Test parsing empty directory returns no candidates."""
        candidates = _parse_mirdeep2_output(tmp_path)
        assert candidates == []

    def test_parse_result_csv(self, tmp_path):
        """Test parsing a mock miRDeep2 result CSV."""
        result_csv = tmp_path / "result_01.csv"
        content = """# miRDeep2 results
novel miRNAs predicted by miRDeep2
#provisional_id\tmiRDeep2_score\testimated_probability\trfam_alert\tconsensus_mature\tconsensus_star\tconsensus_precursor\tprecursor_coordinate\textra1\textra2\textra3\n"""
        content += "novel_1\t50.2\t0.99\t-\tUGAGGUAGUAGGUUGUAUAGUU\tCUAUACAACCUACUACCUCA\tACCUGAUGGUAGGUUGUAUAGUU\tchr1:1000\textra\textra\textra\n"
        content += "novel_2\t12.1\t0.85\t-\tGCUACUUACGAUUGCACUGUU\tAGUGCAAUCGUAAGUAGC\tGCUACUUACGAUUGCACUGUUAGCA\tchr2:2000\textra\textra\textra\n"
        content += "\nmature miRBase miRNAs detected\n"
        result_csv.write_text(content)

        candidates = _parse_mirdeep2_output(tmp_path)
        assert len(candidates) == 2
        assert candidates[0].candidate_id == "novel_1"
        assert candidates[0].mature_sequence == "UGAGGUAGUAGGUUGUAUAGUU"
        assert candidates[0].source_tool == "miRDeep2"
        assert candidates[0].star_sequence == "CUAUACAACCUACUACCUCA"

    def test_parse_csv_skips_headers(self, tmp_path):
        """Test that parser correctly skips non-novel sections."""
        result_csv = tmp_path / "result_01.csv"
        content = """# header
Some preamble data
novel miRNAs predicted by miRDeep2
#id\tscore\tprob\talert\tmature\tstar\tprecursor\tcoord\tex1\tex2\tex3
novel_x\t5.0\t0.5\t-\tUGAGGUAGU\tCUAUACAA\tACCUGAU\tchr1:1\tex\tex\tex
mature miRBase miRNAs detected
known_1\t100\t1.0\tblah
"""
        result_csv.write_text(content)

        candidates = _parse_mirdeep2_output(tmp_path)
        assert len(candidates) == 1
        assert candidates[0].candidate_id == "novel_x"


class TestParseMiRDeepP2Output:
    """Tests for _parse_mirdeep_p2_output()."""

    def test_parse_empty_dir(self, tmp_path):
        """Test parsing empty directory."""
        candidates = _parse_mirdeep_p2_output(tmp_path)
        assert candidates == []

    def test_parse_novel_file(self, tmp_path):
        """Test parsing miRDeep-P2 novel miRNA output."""
        novel_file = tmp_path / "novel_miRNAs.txt"
        content = "#id\tmature\tprecursor\tchr\tscore\n"
        content += "plant_novel_1\tUGAGGUAGUAGGUU\tACCUGAUGGUAGGUU\tchr1\t8.5\n"
        content += "plant_novel_2\tGCUACUUACGAUUG\tGCUACUUACGAUUGCA\tchr3\t4.2\n"
        novel_file.write_text(content)

        candidates = _parse_mirdeep_p2_output(tmp_path)
        assert len(candidates) == 2
        assert candidates[0].source_tool == "miRDeep-P2"
        assert candidates[0].chromosome == "chr1"


class TestParseShortStackOutput:
    """Tests for _parse_shortstack_output()."""

    def test_parse_empty_dir(self, tmp_path):
        """Test parsing directory without Results.txt."""
        candidates = _parse_shortstack_output(tmp_path)
        assert candidates == []

    def test_parse_results_txt(self, tmp_path):
        """Test parsing ShortStack Results.txt format."""
        results_file = tmp_path / "Results.txt"
        header = "Locus\tName\tLength\tReads\tUniqueReads\tFracTop\tStrand\tMajorRNA\tMajorRNAReads\tComplexity\tDicerCall\tMIRNA\n"
        row1 = "chr1:1000-1100\tCluster_1\t100\t500\t50\t0.95\t+\tUGAGGUAGUAGGUUGUAUAGUU\t400\t0.1\t21\tY\n"
        row2 = "chr2:2000-2500\tCluster_2\t500\t1000\t200\t0.50\t.\tAAAAUUUUCCCCGGGG\t300\t0.9\t24\tN\n"
        results_file.write_text(header + row1 + row2)

        candidates = _parse_shortstack_output(tmp_path)
        assert len(candidates) == 2

        # First should be classified as MIRNA
        assert candidates[0].classification == "MIRNA"
        assert candidates[0].chromosome == "chr1"
        assert candidates[0].start == 1000
        assert candidates[0].end == 1100
        assert candidates[0].strand == "+"
        assert candidates[0].read_count == 500

        # Second should be hc-siRNA-locus (DicerCall=24)
        assert candidates[1].classification == "hc-siRNA-locus"

    def test_parse_alternative_filename(self, tmp_path):
        """Test that parser tries alternative filenames."""
        results_file = tmp_path / "Results.tsv"
        header = "Locus\tName\tLength\tReads\tUniqueReads\tFracTop\tStrand\tMajorRNA\tMajorRNAReads\tComplexity\tDicerCall\tMIRNA\n"
        row = "chr1:100-200\tC1\t100\t50\t10\t0.9\t+\tUGAGG\t40\t0.2\t21\tY\n"
        results_file.write_text(header + row)

        candidates = _parse_shortstack_output(tmp_path)
        assert len(candidates) == 1

    def test_strand_bias_score(self, tmp_path):
        """Test that strand bias score is computed from FracTop."""
        results_file = tmp_path / "Results.txt"
        header = "Locus\tName\tLength\tReads\tUniqueReads\tFracTop\tStrand\tMajorRNA\tMajorRNAReads\tComplexity\tDicerCall\tMIRNA\n"
        # FracTop=0.95 → strand_bias = |0.95-0.5|*2 = 0.9
        row = "chr1:100-200\tC1\t100\t50\t10\t0.95\t+\tUGAGG\t40\t0.2\t21\tY\n"
        results_file.write_text(header + row)

        candidates = _parse_shortstack_output(tmp_path)
        assert abs(candidates[0].score - 0.9) < 0.01


# ═══════════════════════════════════════════════════════════════════════
# Organism Sets Tests
# ═══════════════════════════════════════════════════════════════════════


class TestOrganismSets:
    """Tests for PLANT_ORGANISMS and ANIMAL_ORGANISMS sets."""

    def test_plant_set_not_empty(self):
        assert len(PLANT_ORGANISMS) > 10

    def test_animal_set_not_empty(self):
        assert len(ANIMAL_ORGANISMS) > 10

    def test_no_overlap(self):
        """Plant and animal sets should not overlap."""
        overlap = PLANT_ORGANISMS & ANIMAL_ORGANISMS
        assert len(overlap) == 0, f"Overlap found: {overlap}"

    def test_common_plants_present(self):
        assert "athaliana" in PLANT_ORGANISMS
        assert "rice" in PLANT_ORGANISMS
        assert "maize" in PLANT_ORGANISMS

    def test_common_animals_present(self):
        assert "hsapiens" in ANIMAL_ORGANISMS
        assert "human" in ANIMAL_ORGANISMS
        assert "mouse" in ANIMAL_ORGANISMS
        assert "drosophila" in ANIMAL_ORGANISMS
