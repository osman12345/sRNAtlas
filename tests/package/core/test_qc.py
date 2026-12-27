"""
Unit tests for QC module (qc.py).

Tests FASTQ analysis, FastQC parsing, size distribution analysis,
and contamination detection without requiring external tools.
"""

import tempfile
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

from srnatlas.core import qc


class TestAnalyzeFastqBasic:
    """Tests for analyze_fastq_basic function."""

    def test_analyze_fastq_basic_success(self, tmp_fastq_file):
        """Test successful FASTQ analysis with known reads."""
        result = qc.analyze_fastq_basic(tmp_fastq_file, max_reads=100)

        assert result['status'] == 'success'
        assert result['total_reads'] == 100
        assert result['mean_length'] > 0
        assert result['median_length'] > 0
        assert 20 <= result['min_length'] <= 25
        assert 20 <= result['max_length'] <= 25
        assert 0 <= result['mean_gc'] <= 100

    def test_analyze_fastq_basic_length_stats(self, tmp_fastq_file):
        """Test that length statistics are correctly computed."""
        result = qc.analyze_fastq_basic(tmp_fastq_file)

        assert result['status'] == 'success'
        # Check length stats are reasonable
        assert result['median_length'] >= result['min_length']
        assert result['max_length'] >= result['median_length']
        assert result['mean_length'] >= result['min_length']
        assert result['mean_length'] <= result['max_length']

    def test_analyze_fastq_basic_quality_scores(self, tmp_fastq_file):
        """Test that quality scores are extracted."""
        result = qc.analyze_fastq_basic(tmp_fastq_file)

        assert result['status'] == 'success'
        assert 'mean_quality' in result
        assert result['mean_quality'] > 0
        assert result['mean_quality'] <= 41  # Phred+33 max is typically 40

    def test_analyze_fastq_basic_nonexistent_file(self):
        """Test handling of non-existent FASTQ file."""
        result = qc.analyze_fastq_basic(Path('/nonexistent/file.fastq'))

        assert result['status'] == 'error'
        assert 'error' in result

    def test_analyze_fastq_basic_limited_reads(self, tmp_fastq_file):
        """Test limiting number of reads analyzed."""
        result = qc.analyze_fastq_basic(tmp_fastq_file, max_reads=50)

        assert result['status'] == 'success'
        assert result['total_reads'] == 50

    def test_analyze_fastq_basic_gc_content(self, tmp_fastq_file):
        """Test GC content calculation."""
        result = qc.analyze_fastq_basic(tmp_fastq_file)

        assert result['status'] == 'success'
        assert 'mean_gc' in result
        assert 0 <= result['mean_gc'] <= 100


class TestParseFastqcData:
    """Tests for parse_fastqc_data function."""

    def test_parse_fastqc_data_success(self, mock_fastqc_data_content, temp_output_dir):
        """Test successful FastQC data parsing."""
        fastqc_file = temp_output_dir / 'fastqc_data.txt'
        fastqc_file.write_text(mock_fastqc_data_content)

        result = qc.parse_fastqc_data(fastqc_file)

        assert 'basic_stats' in result
        assert 'module_status' in result
        assert len(result['module_status']) > 0

    def test_parse_fastqc_data_basic_stats(self, mock_fastqc_data_content, temp_output_dir):
        """Test parsing of basic statistics."""
        fastqc_file = temp_output_dir / 'fastqc_data.txt'
        fastqc_file.write_text(mock_fastqc_data_content)

        result = qc.parse_fastqc_data(fastqc_file)

        assert 'basic_stats' in result
        basic_stats = result['basic_stats']
        assert 'Filename' in basic_stats
        assert 'Total Sequences' in basic_stats

    def test_parse_fastqc_data_nonexistent_file(self, temp_output_dir):
        """Test handling of non-existent file."""
        result = qc.parse_fastqc_data(temp_output_dir / 'nonexistent.txt')

        # Should return empty dict or handle gracefully
        assert isinstance(result, dict)

    def test_parse_fastqc_data_module_status(self, mock_fastqc_data_content, temp_output_dir):
        """Test parsing of module pass/fail status."""
        fastqc_file = temp_output_dir / 'fastqc_data.txt'
        fastqc_file.write_text(mock_fastqc_data_content)

        result = qc.parse_fastqc_data(fastqc_file)

        assert 'module_status' in result
        module_status = result['module_status']
        assert 'basic_statistics' in module_status
        assert module_status['basic_statistics'] == 'pass'


class TestAnalyzeSizeDistribution:
    """Tests for analyze_size_distribution function."""

    def test_analyze_size_distribution_success(self):
        """Test successful size distribution analysis."""
        lengths = [21, 21, 22, 24, 30]
        result = qc.analyze_size_distribution(lengths)

        assert 'categorized' in result
        assert 'length_counts' in result
        assert 'mean_length' in result
        assert result['total_reads'] == 5

    def test_analyze_size_distribution_categorization(self):
        """Test that reads are correctly categorized by RNA type."""
        lengths = [21, 21, 22, 24, 30]
        result = qc.analyze_size_distribution(lengths)

        categorized = result['categorized']
        assert 'miRNA' in categorized
        assert categorized['miRNA']['count'] >= 3  # 21, 21, 22

    def test_analyze_size_distribution_peak_detection(self):
        """Test peak detection in size distribution."""
        # Create distribution with clear peaks
        lengths = [21] * 100 + [24] * 50 + [30] * 30
        result = qc.analyze_size_distribution(lengths)

        peaks = result['peaks']
        assert len(peaks) > 0
        assert peaks[0]['length'] == 21  # Most abundant peak

    def test_analyze_size_distribution_empty_list(self):
        """Test handling of empty length list."""
        result = qc.analyze_size_distribution([])

        assert result['status'] == 'error'
        assert 'error' in result

    def test_analyze_size_distribution_statistics(self):
        """Test statistical calculations."""
        lengths = [20, 21, 22, 23, 24]
        result = qc.analyze_size_distribution(lengths)

        assert result['mean_length'] == 22.0
        assert result['median_length'] == 22.0
        assert result['min_length'] == 20
        assert result['max_length'] == 24


class TestDetectQcOutliers:
    """Tests for detect_qc_outliers function."""

    def test_detect_qc_outliers_iqr_method(self):
        """Test outlier detection using IQR method."""
        values = [1, 2, 3, 4, 5, 100]
        result = qc.detect_qc_outliers(values, method='iqr')

        assert 'outliers' in result
        assert len(result['outliers']) > 0
        assert 100 in result['outlier_values']

    def test_detect_qc_outliers_mad_method(self):
        """Test outlier detection using MAD method."""
        values = [1, 2, 3, 4, 5, 100]
        result = qc.detect_qc_outliers(values, method='mad')

        assert 'outliers' in result
        assert result['method'] == 'mad'
        assert len(result['outliers']) > 0

    def test_detect_qc_outliers_known_outlier(self):
        """Test that known outlier is detected."""
        values = [1, 2, 3, 4, 100]
        result = qc.detect_qc_outliers(values, method='iqr', threshold=1.5)

        # 100 should be detected as an outlier
        assert 100 in result['outlier_values']

    def test_detect_qc_outliers_no_outliers(self):
        """Test when no outliers exist."""
        values = [1, 1, 1, 1, 1]
        result = qc.detect_qc_outliers(values)

        # With identical values, no outliers detected
        assert len(result['outliers']) == 0

    def test_detect_qc_outliers_bounds(self):
        """Test that bounds are correctly calculated."""
        values = [1, 2, 3, 4, 5]
        result = qc.detect_qc_outliers(values, method='iqr', threshold=1.5)

        assert 'lower_bound' in result
        assert 'upper_bound' in result
        assert result['lower_bound'] < result['upper_bound']

    def test_detect_qc_outliers_empty_list(self):
        """Test handling of empty values list."""
        result = qc.detect_qc_outliers([])

        assert len(result['outliers']) == 0


class TestCheckRrnaContamination:
    """Tests for check_rrna_contamination function."""

    def test_check_rrna_contamination_success(self, mock_count_matrix, mock_annotations_df):
        """Test successful rRNA contamination detection."""
        result = qc.check_rrna_contamination(mock_annotations_df, mock_count_matrix)

        assert 'rrna_percentage' in result
        assert 'mean_rrna_pct' in result
        assert 'samples_high_rrna' in result

    def test_check_rrna_contamination_percentages(self, mock_count_matrix, mock_annotations_df):
        """Test that rRNA percentages are calculated correctly."""
        result = qc.check_rrna_contamination(mock_annotations_df, mock_count_matrix)

        rrna_pct = result['rrna_percentage']
        for sample, pct in rrna_pct.items():
            assert 0 <= pct <= 100

    def test_check_rrna_contamination_missing_column(self, mock_count_matrix):
        """Test handling of missing RNA_category column."""
        bad_annotations = pd.DataFrame({'other_col': [1, 2, 3]})
        result = qc.check_rrna_contamination(bad_annotations, mock_count_matrix)

        assert 'error' in result

    def test_check_rrna_contamination_high_samples(self):
        """Test detection of high rRNA samples."""
        # Create count matrix with high rRNA
        counts = pd.DataFrame({
            'S1': [100, 10],
            'S2': [50, 5]
        }, index=['miR_1', 'miR_2'])

        # All features are rRNA in this test
        annotations = pd.DataFrame({
            'RNA_category': ['rRNA', 'rRNA']
        }, index=['miR_1', 'miR_2'])

        result = qc.check_rrna_contamination(annotations, counts)

        # All samples should have 100% rRNA
        assert len(result['samples_high_rrna']) == 2

    def test_check_rrna_contamination_mean_pct(self, mock_count_matrix, mock_annotations_df):
        """Test mean rRNA percentage calculation."""
        result = qc.check_rrna_contamination(mock_annotations_df, mock_count_matrix)

        mean_pct = result['mean_rrna_pct']
        assert 0 <= mean_pct <= 100


class TestAnalyzeFastqContamination:
    """Tests for analyze_fastq_contamination function."""

    def test_analyze_fastq_contamination_success(self, tmp_fastq_file):
        """Test successful contamination analysis."""
        result = qc.analyze_fastq_contamination(tmp_fastq_file, max_reads=100)

        assert result['status'] == 'success'
        assert 'reads_analyzed' in result
        assert 'adapter_content' in result
        assert 'poly_a_reads' in result

    def test_analyze_fastq_contamination_adapter_detection(self, tmp_fastq_file):
        """Test adapter detection."""
        result = qc.analyze_fastq_contamination(tmp_fastq_file)

        assert 'adapter_content' in result
        adapters = result['adapter_content']
        assert isinstance(adapters, dict)
        assert len(adapters) > 0

    def test_analyze_fastq_contamination_poly_a(self, tmp_fastq_file):
        """Test poly-A/T detection."""
        result = qc.analyze_fastq_contamination(tmp_fastq_file)

        assert 'poly_a_pct' in result
        assert 'poly_t_pct' in result
        assert 0 <= result['poly_a_pct'] <= 100
        assert 0 <= result['poly_t_pct'] <= 100

    def test_analyze_fastq_contamination_n_content(self, tmp_fastq_file):
        """Test N content analysis."""
        result = qc.analyze_fastq_contamination(tmp_fastq_file)

        assert 'n_content_pct' in result
        assert 0 <= result['n_content_pct'] <= 100

    def test_analyze_fastq_contamination_kmer_analysis(self, tmp_fastq_file):
        """Test k-mer analysis."""
        result = qc.analyze_fastq_contamination(tmp_fastq_file)

        assert 'overrepresented_kmers' in result
        # May be empty for random sequences
        assert isinstance(result['overrepresented_kmers'], list)
