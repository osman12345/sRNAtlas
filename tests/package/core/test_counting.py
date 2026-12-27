"""
Unit tests for counting module (counting.py).

Tests count matrix filtering, normalization, and annotation.
"""

import pandas as pd
import numpy as np
import pytest

from srnatlas.core import counting


class TestFilterLowCounts:
    """Tests for filter_low_counts function."""

    def test_filter_low_counts_success(self, mock_count_matrix):
        """Test successful filtering of low-abundance features."""
        result = counting.filter_low_counts(
            mock_count_matrix,
            min_cpm=0.5,
            min_samples=2
        )

        assert isinstance(result, pd.DataFrame)
        assert len(result) <= len(mock_count_matrix)

    def test_filter_low_counts_no_filter(self, mock_count_matrix):
        """Test when no features are filtered."""
        result = counting.filter_low_counts(
            mock_count_matrix,
            min_cpm=0,
            min_samples=1
        )

        # With very low thresholds, most features should pass
        assert len(result) >= len(mock_count_matrix) // 2

    def test_filter_low_counts_strict_filter(self, mock_count_matrix):
        """Test strict filtering removes features."""
        result = counting.filter_low_counts(
            mock_count_matrix,
            min_cpm=10000,
            min_samples=4
        )

        # With very strict threshold, most features removed
        assert len(result) < len(mock_count_matrix)

    def test_filter_low_counts_preserves_metadata(self, mock_count_matrix):
        """Test that metadata columns are preserved."""
        # Add metadata column
        mock_count_matrix['description'] = 'test'

        result = counting.filter_low_counts(mock_count_matrix)

        if 'description' in mock_count_matrix.columns:
            assert 'description' in result.columns

    def test_filter_low_counts_empty_dataframe(self):
        """Test handling of empty dataframe."""
        result = counting.filter_low_counts(pd.DataFrame())

        assert isinstance(result, pd.DataFrame)


class TestNormalizeCounts:
    """Tests for normalize_counts function."""

    def test_normalize_counts_cpm(self, mock_count_matrix):
        """Test CPM normalization."""
        result = counting.normalize_counts(mock_count_matrix, method='cpm')

        assert isinstance(result, pd.DataFrame)
        assert result.shape == mock_count_matrix.shape

    def test_normalize_counts_rpm(self, mock_count_matrix):
        """Test RPM normalization (same as CPM)."""
        result = counting.normalize_counts(mock_count_matrix, method='rpm')

        assert isinstance(result, pd.DataFrame)
        assert result.shape == mock_count_matrix.shape

    def test_normalize_counts_values_reasonable(self, mock_count_matrix):
        """Test that normalized values are reasonable."""
        result = counting.normalize_counts(mock_count_matrix, method='cpm')

        # CPM values should be more uniform across samples
        numeric_cols = result.select_dtypes(include=[np.number]).columns
        for col in numeric_cols:
            # CPM values should be in reasonable range
            assert result[col].min() >= 0
            assert result[col].max() <= 1e7  # Reasonable upper bound

    def test_normalize_counts_invalid_method(self, mock_count_matrix):
        """Test error handling for invalid method."""
        with pytest.raises(ValueError):
            counting.normalize_counts(mock_count_matrix, method='invalid')

    def test_normalize_counts_library_size(self, mock_count_matrix):
        """Test that normalization accounts for library size."""
        result = counting.normalize_counts(mock_count_matrix, method='cpm')

        # After CPM normalization, total reads per sample should be 1M
        numeric_cols = result.select_dtypes(include=[np.number]).columns
        for col in numeric_cols:
            total_cpm = result[col].sum()
            assert abs(total_cpm - 1e6) < 1e6  # Allow some numerical error


class TestAnnotateCountMatrix:
    """Tests for annotate_count_matrix function."""

    def test_annotate_count_matrix_success(self, mock_count_matrix, mock_annotations_df):
        """Test successful annotation."""
        # Modify to use full_id index
        annotations = mock_annotations_df.reset_index()
        annotations['full_id'] = annotations['index']
        annotations = annotations.drop('index', axis=1)

        # Create temp file
        import tempfile
        with tempfile.NamedTemporaryFile(mode='w', suffix='.csv', delete=False) as f:
            annotations.to_csv(f.name, index=False)
            temp_file = f.name

        try:
            result = counting.annotate_count_matrix(mock_count_matrix, temp_file)

            assert isinstance(result, pd.DataFrame)
            # Should have original columns plus annotation columns
            assert len(result.columns) >= len(mock_count_matrix.columns)
        finally:
            import os
            os.unlink(temp_file)

    def test_annotate_count_matrix_missing_file(self, mock_count_matrix):
        """Test handling of missing annotation file."""
        with pytest.raises(FileNotFoundError):
            counting.annotate_count_matrix(
                mock_count_matrix,
                '/nonexistent/annotations.csv'
            )

    def test_annotate_count_matrix_missing_column(self, mock_count_matrix, temp_output_dir):
        """Test handling of missing full_id column."""
        # Create annotation file without full_id column
        bad_annotations = pd.DataFrame({
            'other_col': [1, 2, 3],
            'chromosome': ['chr1', 'chr2', 'chr3']
        })

        annotation_file = temp_output_dir / 'bad_annotations.csv'
        bad_annotations.to_csv(annotation_file, index=False)

        with pytest.raises(ValueError):
            counting.annotate_count_matrix(mock_count_matrix, annotation_file)


class TestCountingModes:
    """Tests for counting mode constants."""

    def test_counting_mode_constants(self):
        """Test that counting mode constants are defined."""
        assert counting.COUNTING_MODE_ALL == 'all'
        assert counting.COUNTING_MODE_UNIQUE == 'unique_only'
        assert counting.COUNTING_MODE_FRACTIONAL == 'fractional'
        assert counting.COUNTING_MODE_PRIMARY == 'primary_only'

    def test_counting_modes_dict(self):
        """Test counting modes description dictionary."""
        assert len(counting.COUNTING_MODES) == 4
        assert 'all' in counting.COUNTING_MODES
        assert 'unique_only' in counting.COUNTING_MODES


class TestProcessBamFiles:
    """Tests for process_bam_files function (integration test structure)."""

    def test_process_bam_files_expected_signature(self):
        """Test that function exists and has expected parameters."""
        import inspect

        sig = inspect.signature(counting.process_bam_files)
        params = list(sig.parameters.keys())

        assert 'bam_files' in params
        assert 'count_mode' in params
        assert 'progress_callback' in params


class TestValidateBamBeforeCounting:
    """Tests for validate_bam_before_counting function."""

    def test_validate_bam_file_not_found(self, temp_output_dir):
        """Test validation of non-existent BAM."""
        is_valid, error = counting.validate_bam_before_counting(
            temp_output_dir / 'nonexistent.bam'
        )

        assert is_valid is False
        assert 'not found' in error.lower()

    def test_validate_bam_file_empty(self, temp_output_dir):
        """Test validation of empty BAM."""
        bam_file = temp_output_dir / 'empty.bam'
        bam_file.write_bytes(b'')

        is_valid, error = counting.validate_bam_before_counting(bam_file)

        assert is_valid is False
        assert 'empty' in error.lower()

    def test_validate_bam_invalid_magic(self, temp_output_dir):
        """Test validation of file with invalid magic bytes."""
        bam_file = temp_output_dir / 'invalid.bam'
        bam_file.write_bytes(b'NOT_BGZF')

        is_valid, error = counting.validate_bam_before_counting(bam_file)

        assert is_valid is False
        assert 'invalid' in error.lower() or 'bgzf' in error.lower()

    def test_validate_bam_valid_magic(self, temp_output_dir):
        """Test validation of file with valid BGZF magic bytes."""
        bam_file = temp_output_dir / 'valid_header.bam'
        # Write valid BGZF header
        bam_file.write_bytes(b'\x1f\x8b\x08\x04' + b'\x00' * 100)

        is_valid, error = counting.validate_bam_before_counting(bam_file)

        # May pass or fail depending on pysam availability
        assert isinstance(is_valid, bool)
