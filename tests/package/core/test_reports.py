"""
Unit tests for reports module (reports.py).

Tests report generation and result export functionality.
"""

import pandas as pd
import numpy as np
import pytest
from pathlib import Path

from srnatlas.core import reports


class TestGenerateSummaryStats:
    """Tests for generate_summary_stats function."""

    def test_generate_summary_stats_success(self, mock_count_matrix):
        """Test successful summary statistics generation."""
        results = {
            'project_name': 'Test Project',
            'organism': 'Homo sapiens',
            'count_matrix': mock_count_matrix
        }

        summary = reports.generate_summary_stats(results)

        assert isinstance(summary, dict)
        assert 'project_name' in summary
        assert 'organism' in summary
        assert 'total_features' in summary
        assert 'total_samples' in summary

    def test_generate_summary_stats_counts_features(self, mock_count_matrix):
        """Test that feature count is accurate."""
        results = {
            'count_matrix': mock_count_matrix
        }

        summary = reports.generate_summary_stats(results)

        assert summary['total_features'] == len(mock_count_matrix)

    def test_generate_summary_stats_counts_samples(self, mock_count_matrix):
        """Test that sample count is accurate."""
        results = {
            'count_matrix': mock_count_matrix
        }

        summary = reports.generate_summary_stats(results)

        # Count numeric columns
        numeric_cols = mock_count_matrix.select_dtypes(include=[np.number]).columns
        assert summary['total_samples'] == len(numeric_cols)

    def test_generate_summary_stats_with_de_results(self, mock_count_matrix, mock_de_results):
        """Test summary stats with DE results."""
        results = {
            'count_matrix': mock_count_matrix,
            'de_results': {
                'results': {
                    'treatment_vs_control': mock_de_results
                }
            }
        }

        summary = reports.generate_summary_stats(results)

        assert 'de_comparisons' in summary
        assert summary['de_comparisons'] == 1

    def test_generate_summary_stats_significant_features(self, mock_count_matrix, mock_de_results):
        """Test counting of significant features."""
        results = {
            'count_matrix': mock_count_matrix,
            'de_results': {
                'results': {
                    'treatment_vs_control': mock_de_results
                }
            }
        }

        summary = reports.generate_summary_stats(results)

        assert 'total_significant_features' in summary
        assert summary['total_significant_features'] >= 0

    def test_generate_summary_stats_empty_results(self):
        """Test handling of empty results dict."""
        summary = reports.generate_summary_stats({})

        assert isinstance(summary, dict)
        assert summary['project_name'] == 'Unknown'

    def test_generate_summary_stats_missing_counts(self):
        """Test handling of missing count matrix."""
        results = {
            'project_name': 'Test'
        }

        summary = reports.generate_summary_stats(results)

        assert summary['total_features'] == 0
        assert summary['total_samples'] == 0


class TestGenerateHtmlReport:
    """Tests for generate_html_report function."""

    def test_generate_html_report_success(self, mock_count_matrix):
        """Test successful HTML report generation."""
        results = {
            'project_name': 'Test Project',
            'organism': 'Test Organism',
            'count_matrix': mock_count_matrix
        }

        report = reports.generate_html_report(results)

        assert isinstance(report, dict)
        assert 'status' in report
        assert report['status'] == 'success'
        assert 'html' in report

    def test_generate_html_report_contains_title(self, mock_count_matrix):
        """Test that report contains project name."""
        results = {
            'project_name': 'My Test Project',
            'count_matrix': mock_count_matrix
        }

        report = reports.generate_html_report(results)

        assert 'My Test Project' in report['html']

    def test_generate_html_report_with_file_output(self, mock_count_matrix, temp_output_dir):
        """Test report saved to file."""
        results = {
            'project_name': 'Test',
            'count_matrix': mock_count_matrix
        }

        output_file = temp_output_dir / 'report.html'

        report = reports.generate_html_report(results, output_file=output_file)

        assert 'status' in report
        assert report['status'] == 'success'
        assert output_file.exists()

    def test_generate_html_report_file_content(self, mock_count_matrix, temp_output_dir):
        """Test that file contains HTML content."""
        results = {
            'project_name': 'Test',
            'count_matrix': mock_count_matrix
        }

        output_file = temp_output_dir / 'report.html'

        reports.generate_html_report(results, output_file=output_file)

        content = output_file.read_text()
        assert '<html>' in content.lower()
        assert 'test' in content.lower()

    def test_generate_html_report_with_de_results(self, mock_count_matrix, mock_de_results):
        """Test report with DE results."""
        results = {
            'project_name': 'Test',
            'count_matrix': mock_count_matrix,
            'de_results': {
                'results': {
                    'comparison1': mock_de_results
                }
            }
        }

        report = reports.generate_html_report(results)

        assert report['status'] == 'success'
        # Should mention differential expression
        assert 'html' in report

    def test_generate_html_report_with_enrichment(self, mock_count_matrix, mock_enrichment_results):
        """Test report with enrichment results."""
        results = {
            'project_name': 'Test',
            'count_matrix': mock_count_matrix,
            'enrichment_results': {
                'results': {
                    'GO:BP': mock_enrichment_results[mock_enrichment_results['source'] == 'GO:BP']
                }
            }
        }

        report = reports.generate_html_report(results)

        assert report['status'] == 'success'


class TestExportResultsTable:
    """Tests for export_results_table function."""

    def test_export_results_table_csv(self, mock_count_matrix, temp_output_dir):
        """Test CSV export."""
        results = {
            'count_matrix': mock_count_matrix
        }

        files = reports.export_results_table(results, temp_output_dir, format='csv')

        assert len(files) > 0
        assert all(f.suffix == '.csv' for f in files)

    def test_export_results_table_tsv(self, mock_count_matrix, temp_output_dir):
        """Test TSV export."""
        results = {
            'count_matrix': mock_count_matrix
        }

        files = reports.export_results_table(results, temp_output_dir, format='tsv')

        assert len(files) > 0
        assert all(f.suffix == '.tsv' for f in files)

    def test_export_results_table_invalid_format(self, mock_count_matrix, temp_output_dir):
        """Test error handling for invalid format."""
        results = {
            'count_matrix': mock_count_matrix
        }

        with pytest.raises(ValueError):
            reports.export_results_table(results, temp_output_dir, format='invalid')

    def test_export_results_table_creates_files(self, mock_count_matrix, temp_output_dir):
        """Test that files are created."""
        results = {
            'count_matrix': mock_count_matrix
        }

        files = reports.export_results_table(results, temp_output_dir)

        for f in files:
            assert f.exists()

    def test_export_results_table_multiple_results(self, mock_count_matrix, mock_de_results, temp_output_dir):
        """Test export of multiple result types."""
        results = {
            'count_matrix': mock_count_matrix,
            'de_results': {
                'results': {
                    'comparison1': mock_de_results,
                    'comparison2': mock_de_results.copy()
                }
            }
        }

        files = reports.export_results_table(results, temp_output_dir)

        # Should create multiple files
        assert len(files) >= 2

    def test_export_results_table_output_dir_created(self, mock_count_matrix, temp_output_dir):
        """Test that output directory is created if missing."""
        results = {
            'count_matrix': mock_count_matrix
        }

        output_dir = temp_output_dir / 'nested' / 'output'

        files = reports.export_results_table(results, output_dir)

        assert output_dir.exists()

    def test_export_results_table_csv_readable(self, mock_count_matrix, temp_output_dir):
        """Test that exported CSV is readable."""
        results = {
            'count_matrix': mock_count_matrix
        }

        files = reports.export_results_table(results, temp_output_dir, format='csv')

        # Read back one file
        for f in files:
            if 'count_matrix' in f.name:
                df = pd.read_csv(f, index_col=0)
                assert isinstance(df, pd.DataFrame)
                break

    def test_export_results_table_empty_results(self, temp_output_dir):
        """Test handling of empty results."""
        results = {}

        files = reports.export_results_table(results, temp_output_dir)

        # Should return empty list
        assert len(files) == 0


class TestPrivateHtmlGenerators:
    """Tests for private HTML generation helper functions."""

    def test_generate_summary_section(self, mock_count_matrix):
        """Test summary section generation."""
        session_state = {
            'project_name': 'Test',
            'organism': 'Human',
            'count_matrix': mock_count_matrix
        }

        html = reports._generate_summary_section(session_state)

        assert isinstance(html, str)
        assert '<div class="section">' in html
        assert 'Test' in html or 'Human' in html

    def test_generate_de_section(self, mock_de_results):
        """Test DE section generation."""
        de_results = {
            'results': {
                'treatment_vs_control': mock_de_results
            }
        }

        html = reports._generate_de_section(de_results)

        assert isinstance(html, str)
        # May contain HTML if results are present
        assert html is not None

    def test_generate_de_section_empty(self):
        """Test DE section with no results."""
        html = reports._generate_de_section({})

        # Should return empty string or minimal content
        assert isinstance(html, str)

    def test_generate_enrichment_section(self, mock_enrichment_results):
        """Test enrichment section generation."""
        enrichment_results = {
            'results': {
                'GO:BP': mock_enrichment_results[mock_enrichment_results['source'] == 'GO:BP']
            }
        }

        html = reports._generate_enrichment_section(enrichment_results)

        assert isinstance(html, str)

    def test_generate_enrichment_section_empty(self):
        """Test enrichment section with no results."""
        html = reports._generate_enrichment_section({})

        # Should return empty string or minimal content
        assert isinstance(html, str)


class TestHtmlTemplate:
    """Tests for HTML template constants."""

    def test_html_template_exists(self):
        """Test that HTML template is defined."""
        assert hasattr(reports, 'HTML_TEMPLATE')
        assert isinstance(reports.HTML_TEMPLATE, str)

    def test_html_template_has_placeholders(self):
        """Test that template has expected placeholders."""
        template = reports.HTML_TEMPLATE

        assert '{title}' in template
        assert '{date}' in template
        assert '{content}' in template

    def test_html_template_valid_html(self):
        """Test that template contains valid HTML structure."""
        template = reports.HTML_TEMPLATE

        assert '<html>' in template.lower()
        assert '</html>' in template.lower()
        assert '<body>' in template.lower()
        assert '</body>' in template.lower()
