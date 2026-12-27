"""
Tests for counting strategy implementations.

Tests GFF3/GTF annotation parsing, coordinate-based counting,
cluster-based counting (ShortStack-style), isomiR detection, and
mirGFF3 output.
"""

import sys
import tempfile
from pathlib import Path
from collections import defaultdict

import numpy as np
import pandas as pd
import pytest

PROJECT_ROOT = Path(__file__).resolve().parents[3]
sys.path.insert(0, str(PROJECT_ROOT))

from srnatlas.core.counting import (
    # Annotation parsing
    parse_gff3_attributes,
    parse_gtf_attributes,
    load_annotation_file,
    AnnotationFeature,
    _build_interval_index,
    _find_overlapping_features,
    # Coordinate counting
    count_reads_coordinate,
    # Cluster counting
    discover_read_clusters,
    count_reads_cluster,
    export_clusters_to_bed,
    ReadCluster,
    # isomiR detection
    # Existing
    count_reads_from_bam,
    COUNTING_MODE_ALL,
    COUNTING_MODE_FRACTIONAL,
    COUNTING_MODE_UNIQUE,
)


# ═══════════════════════════════════════════════════════════════════════
# Fixtures
# ═══════════════════════════════════════════════════════════════════════


@pytest.fixture
def temp_dir():
    """Temporary directory for test output files."""
    with tempfile.TemporaryDirectory() as tmpdir:
        yield Path(tmpdir)


@pytest.fixture
def sample_gff3_file(temp_dir):
    """Create a sample GFF3 annotation file."""
    gff3_path = temp_dir / "test_annotation.gff3"
    gff3_path.write_text(
        "##gff-version 3\n"
        "# Test GFF3 file\n"
        "chr1\tmiRBase\tmiRNA\t100\t121\t.\t+\t.\tID=hsa-miR-21-5p;Name=hsa-miR-21-5p\n"
        "chr1\tmiRBase\tmiRNA\t200\t222\t.\t+\t.\tID=hsa-miR-155-5p;Name=hsa-miR-155-5p\n"
        "chr1\tmiRBase\tmiRNA\t500\t521\t.\t-\t.\tID=hsa-miR-122-5p;Name=hsa-miR-122-5p\n"
        "chr2\tRfam\trRNA\t1000\t1500\t.\t+\t.\tID=5S_rRNA;Name=5S_rRNA\n"
        "chr2\tRfam\ttRNA\t2000\t2075\t.\t-\t.\tID=tRNA-Ala;Name=tRNA-Ala\n"
        "chr3\tEnsembl\texon\t3000\t3500\t.\t+\t.\tID=exon1;Parent=gene1;gene_id=ENSG0001\n"
    )
    return gff3_path


@pytest.fixture
def sample_gtf_file(temp_dir):
    """Create a sample GTF annotation file."""
    gtf_path = temp_dir / "test_annotation.gtf"
    gtf_path.write_text(
        'chr1\tmiRBase\tmiRNA\t100\t121\t.\t+\t.\tgene_id "hsa-miR-21-5p"; transcript_id "hsa-miR-21-5p";\n'
        'chr1\tmiRBase\tmiRNA\t200\t222\t.\t+\t.\tgene_id "hsa-miR-155-5p"; transcript_id "hsa-miR-155-5p";\n'
        'chr2\tEnsembl\texon\t1000\t1500\t.\t+\t.\tgene_id "ENSG0001"; transcript_id "ENST0001";\n'
    )
    return gtf_path


@pytest.fixture
def sample_gff3_empty(temp_dir):
    """Create an empty GFF3 file (only comments)."""
    path = temp_dir / "empty.gff3"
    path.write_text("##gff-version 3\n# No features\n")
    return path


# ═══════════════════════════════════════════════════════════════════════
# GFF3/GTF Parsing Tests
# ═══════════════════════════════════════════════════════════════════════


class TestParseGFF3Attributes:
    """Test GFF3 attribute column parsing."""

    def test_simple_key_value(self):
        attrs = parse_gff3_attributes("ID=gene1;Name=TP53")
        assert attrs["ID"] == "gene1"
        assert attrs["Name"] == "TP53"

    def test_url_encoded_values(self):
        attrs = parse_gff3_attributes("ID=gene1;Note=semi%3Bcolon%3Dhere")
        assert attrs["Note"] == "semi;colon=here"

    def test_empty_string(self):
        assert parse_gff3_attributes("") == {}

    def test_dot_placeholder(self):
        assert parse_gff3_attributes(".") == {}

    def test_trailing_semicolon(self):
        attrs = parse_gff3_attributes("ID=gene1;Name=TP53;")
        assert len(attrs) == 2

    def test_whitespace_handling(self):
        attrs = parse_gff3_attributes(" ID = gene1 ; Name = TP53 ")
        assert attrs["ID"] == "gene1"


class TestParseGTFAttributes:
    """Test GTF attribute column parsing."""

    def test_standard_gtf(self):
        attrs = parse_gtf_attributes('gene_id "ENSG0001"; transcript_id "ENST0001";')
        assert attrs["gene_id"] == "ENSG0001"
        assert attrs["transcript_id"] == "ENST0001"

    def test_empty_string(self):
        assert parse_gtf_attributes("") == {}

    def test_dot_placeholder(self):
        assert parse_gtf_attributes(".") == {}

    def test_unquoted_values(self):
        attrs = parse_gtf_attributes("gene_id ENSG0001; transcript_id ENST0001;")
        assert attrs["gene_id"] == "ENSG0001"


class TestLoadAnnotationFile:
    """Test annotation file loading."""

    def test_load_gff3(self, sample_gff3_file):
        features = load_annotation_file(sample_gff3_file)
        assert len(features) == 6

    def test_load_gff3_filter_by_type(self, sample_gff3_file):
        features = load_annotation_file(sample_gff3_file, feature_types=["miRNA"])
        assert len(features) == 3
        assert all(f.feature_type == "miRNA" for f in features)

    def test_load_gff3_feature_ids(self, sample_gff3_file):
        features = load_annotation_file(sample_gff3_file, feature_types=["miRNA"])
        ids = {f.feature_id for f in features}
        assert "hsa-miR-21-5p" in ids
        assert "hsa-miR-155-5p" in ids
        assert "hsa-miR-122-5p" in ids

    def test_load_gff3_sorted_by_position(self, sample_gff3_file):
        features = load_annotation_file(sample_gff3_file)
        for i in range(len(features) - 1):
            if features[i].seqid == features[i + 1].seqid:
                assert features[i].start <= features[i + 1].start

    def test_load_gtf(self, sample_gtf_file):
        features = load_annotation_file(sample_gtf_file)
        assert len(features) == 3

    def test_load_gtf_gene_id(self, sample_gtf_file):
        features = load_annotation_file(sample_gtf_file)
        ids = {f.feature_id for f in features}
        assert "hsa-miR-21-5p" in ids
        assert "ENSG0001" in ids

    def test_load_nonexistent_file(self, temp_dir):
        with pytest.raises(FileNotFoundError):
            load_annotation_file(temp_dir / "nonexistent.gff3")

    def test_load_empty_file(self, sample_gff3_empty):
        with pytest.raises(ValueError, match="empty"):
            load_annotation_file(sample_gff3_empty)

    def test_feature_attributes_preserved(self, sample_gff3_file):
        features = load_annotation_file(sample_gff3_file, feature_types=["exon"])
        assert len(features) == 1
        assert features[0].attributes.get("Parent") == "gene1"

    def test_feature_strand(self, sample_gff3_file):
        features = load_annotation_file(sample_gff3_file, feature_types=["miRNA"])
        strands = {f.feature_id: f.strand for f in features}
        assert strands["hsa-miR-21-5p"] == "+"
        assert strands["hsa-miR-122-5p"] == "-"


# ═══════════════════════════════════════════════════════════════════════
# Interval Overlap Tests
# ═══════════════════════════════════════════════════════════════════════


class TestIntervalOverlap:
    """Test interval overlap queries for coordinate counting."""

    def _make_features(self):
        """Create test features for overlap testing."""
        return [
            AnnotationFeature(
                seqid="chr1", source="test", feature_type="gene",
                start=100, end=200, score=0, strand="+", frame=".",
                feature_id="gene1",
            ),
            AnnotationFeature(
                seqid="chr1", source="test", feature_type="gene",
                start=300, end=400, score=0, strand="-", frame=".",
                feature_id="gene2",
            ),
            AnnotationFeature(
                seqid="chr1", source="test", feature_type="gene",
                start=180, end=250, score=0, strand="+", frame=".",
                feature_id="gene3",
            ),
        ]

    def test_build_interval_index(self):
        features = self._make_features()
        index = _build_interval_index(features)
        assert "chr1" in index
        assert len(index["chr1"]) == 3

    def test_find_overlapping_hit(self):
        features = self._make_features()
        index = _build_interval_index(features)
        # Read at chr1:150-170 (0-based) → overlaps gene1 (100-200, 1-based)
        hits = _find_overlapping_features("chr1", 149, 170, "+", index)
        assert any(h.feature_id == "gene1" for h in hits)

    def test_find_overlapping_no_hit(self):
        features = self._make_features()
        index = _build_interval_index(features)
        # Read outside any feature
        hits = _find_overlapping_features("chr1", 50, 70, "+", index)
        assert len(hits) == 0

    def test_find_overlapping_wrong_strand(self):
        features = self._make_features()
        index = _build_interval_index(features)
        # Read at gene2 coordinates but wrong strand
        hits = _find_overlapping_features("chr1", 350, 370, "+", index, strand_specific=True)
        assert not any(h.feature_id == "gene2" for h in hits)

    def test_find_overlapping_ignore_strand(self):
        features = self._make_features()
        index = _build_interval_index(features)
        hits = _find_overlapping_features("chr1", 350, 370, "+", index, strand_specific=False)
        assert any(h.feature_id == "gene2" for h in hits)

    def test_find_overlapping_multiple_features(self):
        features = self._make_features()
        index = _build_interval_index(features)
        # Read at chr1:179-210 (0-based) → 1-based 180-210
        # gene1 is 100-200 (1-based), gene3 is 180-250 (1-based)
        # Both overlap 180-200 region
        hits = _find_overlapping_features("chr1", 179, 210, "+", index)
        hit_ids = {h.feature_id for h in hits}
        assert "gene1" in hit_ids
        assert "gene3" in hit_ids

    def test_find_overlapping_wrong_chrom(self):
        features = self._make_features()
        index = _build_interval_index(features)
        hits = _find_overlapping_features("chrX", 100, 200, "+", index)
        assert len(hits) == 0


# ═══════════════════════════════════════════════════════════════════════
# ReadCluster Tests
# ═══════════════════════════════════════════════════════════════════════


class TestReadCluster:
    """Test ReadCluster dataclass."""

    def test_cluster_length(self):
        cluster = ReadCluster(
            cluster_id="C1", chrom="chr1", start=100, end=200,
            strand="+", read_count=50, unique_reads=30,
            dominant_size=22,
        )
        assert cluster.length == 100

    def test_cluster_to_dict(self):
        cluster = ReadCluster(
            cluster_id="C1", chrom="chr1", start=100, end=200,
            strand="+", read_count=50, unique_reads=30,
            dominant_size=22, size_distribution={21: 10, 22: 20},
        )
        d = cluster.to_dict()
        assert d["cluster_id"] == "C1"
        assert d["length"] == 100
        assert d["dominant_size"] == 22
        assert 22 in d["size_distribution"]


class TestExportClustersToBed:
    """Test BED export for read clusters."""

    def test_export_bed_format(self, temp_dir):
        clusters = [
            ReadCluster(
                cluster_id="C1", chrom="chr1", start=100, end=200,
                strand="+", read_count=50, unique_reads=30, dominant_size=22,
            ),
            ReadCluster(
                cluster_id="C2", chrom="chr2", start=500, end=800,
                strand="-", read_count=100, unique_reads=60, dominant_size=24,
            ),
        ]
        bed_path = temp_dir / "clusters.bed"
        result = export_clusters_to_bed(clusters, bed_path)
        assert result.exists()

        lines = bed_path.read_text().strip().split("\n")
        assert len(lines) == 2

        # Check BED6 format
        fields = lines[0].split("\t")
        assert len(fields) == 6
        assert fields[0] == "chr1"
        assert fields[3] == "C1"
        assert fields[5] == "+"

    def test_export_empty_clusters(self, temp_dir):
        bed_path = temp_dir / "empty.bed"
        export_clusters_to_bed([], bed_path)
        assert bed_path.read_text() == ""


# ═══════════════════════════════════════════════════════════════════════
# isomiR Tests
# ═══════════════════════════════════════════════════════════════════════


# ═══════════════════════════════════════════════════════════════════════
# Integration-style Tests (No pysam/BAM required)
# ═══════════════════════════════════════════════════════════════════════


class TestCountingStrategyConstants:
    """Test that counting strategy constants are properly defined."""

    def test_all_counting_modes_defined(self):
        from srnatlas.core.counting import (
            COUNTING_MODE_ALL, COUNTING_MODE_UNIQUE,
            COUNTING_MODE_FRACTIONAL, COUNTING_MODE_PRIMARY,
            COUNTING_MODES,
        )
        assert COUNTING_MODE_ALL == "all"
        assert COUNTING_MODE_UNIQUE == "unique_only"
        assert COUNTING_MODE_FRACTIONAL == "fractional"
        assert COUNTING_MODE_PRIMARY == "primary_only"
        assert len(COUNTING_MODES) == 4

    def test_coordinate_counting_function_exists(self):
        """Verify coordinate counting function is importable."""
        assert callable(count_reads_coordinate)

    def test_cluster_counting_function_exists(self):
        """Verify cluster counting function is importable."""
        assert callable(count_reads_cluster)
        assert callable(discover_read_clusters)

class TestAnnotationFeatureDataclass:
    """Test AnnotationFeature dataclass behavior."""

    def test_create_feature(self):
        feat = AnnotationFeature(
            seqid="chr1", source="test", feature_type="gene",
            start=100, end=200, score=0.5, strand="+", frame="0",
            attributes={"ID": "gene1"}, feature_id="gene1",
        )
        assert feat.seqid == "chr1"
        assert feat.feature_id == "gene1"
        assert feat.start == 100
        assert feat.end == 200

    def test_default_attributes(self):
        feat = AnnotationFeature(
            seqid="chr1", source="test", feature_type="gene",
            start=100, end=200, score=0, strand="+", frame=".",
        )
        assert feat.attributes == {}
        assert feat.feature_id == ""


class TestCoordinateCountingInputValidation:
    """Test coordinate counting input validation."""

    def test_missing_bam_raises_error(self, sample_gff3_file, temp_dir):
        """Missing BAM file should raise ValueError or ImportError (no pysam)."""
        fake_bam = temp_dir / "nonexistent.bam"
        with pytest.raises((ValueError, FileNotFoundError, ImportError)):
            count_reads_coordinate(fake_bam, sample_gff3_file)

    def test_missing_annotation_raises_error(self, temp_dir):
        """Missing annotation file should raise FileNotFoundError or ImportError."""
        fake_bam = temp_dir / "test.bam"
        fake_bam.touch()
        fake_ann = temp_dir / "nonexistent.gff3"
        with pytest.raises((ValueError, FileNotFoundError, ImportError)):
            count_reads_coordinate(fake_bam, fake_ann)


class TestClusterCountingInputValidation:
    """Test cluster counting input validation."""

    def test_missing_bam_raises_error(self, temp_dir):
        fake_bam = temp_dir / "nonexistent.bam"
        with pytest.raises((ValueError, FileNotFoundError, ImportError)):
            count_reads_cluster(fake_bam)


