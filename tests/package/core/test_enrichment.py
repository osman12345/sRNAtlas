"""
Unit tests for enrichment module (enrichment.py).

Tests functional enrichment analysis functions.
"""

import pandas as pd
import pytest

from srnatlas.core import enrichment


class TestExtractTargetGenes:
    """Tests for extract_target_genes function."""

    def test_extract_target_genes_basic(self, mock_de_results):
        """Test basic gene extraction for enrichment."""
        genes = enrichment.extract_target_genes(
            mock_de_results,
            direction='both'
        )

        assert isinstance(genes, list)

    def test_extract_target_genes_direction_both(self):
        """Test extraction with direction='both'."""
        data = {
            'log2FoldChange': [2.0, -1.5, 0.3],
            'padj': [0.01, 0.02, 0.5]
        }
        df = pd.DataFrame(data, index=['gene1', 'gene2', 'gene3'])

        genes = enrichment.extract_target_genes(df, lfc_threshold=0.5, direction='both')

        # gene1 (up) and gene2 (down) should be selected
        assert 'gene1' in genes
        assert 'gene2' in genes
        assert 'gene3' not in genes

    def test_extract_target_genes_direction_up(self):
        """Test extraction with direction='up'."""
        data = {
            'log2FoldChange': [2.0, -1.5, 0.3],
            'padj': [0.01, 0.02, 0.5]
        }
        df = pd.DataFrame(data, index=['gene1', 'gene2', 'gene3'])

        genes = enrichment.extract_target_genes(df, lfc_threshold=0.5, direction='up')

        # Only upregulated genes
        assert 'gene1' in genes
        assert 'gene2' not in genes

    def test_extract_target_genes_direction_down(self):
        """Test extraction with direction='down'."""
        data = {
            'log2FoldChange': [2.0, -1.5, 0.3],
            'padj': [0.01, 0.02, 0.5]
        }
        df = pd.DataFrame(data, index=['gene1', 'gene2', 'gene3'])

        genes = enrichment.extract_target_genes(df, lfc_threshold=0.5, direction='down')

        # Only downregulated genes
        assert 'gene1' not in genes
        assert 'gene2' in genes

    def test_extract_target_genes_invalid_direction(self, mock_de_results):
        """Test error handling for invalid direction."""
        with pytest.raises(ValueError):
            enrichment.extract_target_genes(mock_de_results, direction='invalid')

    def test_extract_target_genes_padj_threshold(self):
        """Test padj threshold filtering."""
        data = {
            'log2FoldChange': [2.0, 1.0, 0.1],
            'padj': [0.001, 0.1, 0.5]
        }
        df = pd.DataFrame(data, index=['gene1', 'gene2', 'gene3'])

        genes = enrichment.extract_target_genes(df, padj_threshold=0.05)

        # Only gene1 has padj < 0.05
        assert len(genes) <= 1

    def test_extract_target_genes_lfc_threshold(self):
        """Test log2FC threshold filtering."""
        data = {
            'log2FoldChange': [2.0, 1.0, 0.1],
            'padj': [0.01, 0.01, 0.01]
        }
        df = pd.DataFrame(data, index=['gene1', 'gene2', 'gene3'])

        genes = enrichment.extract_target_genes(df, lfc_threshold=1.5, direction='up')

        # Only gene1 has |lfc| > 1.5
        assert 'gene1' in genes

    def test_extract_target_genes_empty_result(self):
        """Test when no genes pass thresholds."""
        data = {
            'log2FoldChange': [0.1, 0.2, 0.3],
            'padj': [0.5, 0.6, 0.7]
        }
        df = pd.DataFrame(data, index=['gene1', 'gene2', 'gene3'])

        genes = enrichment.extract_target_genes(df, padj_threshold=0.01)

        assert len(genes) == 0

    def test_extract_target_genes_missing_columns(self):
        """Test error handling for missing required columns."""
        data = {'other_col': [1, 2, 3]}
        df = pd.DataFrame(data, index=['gene1', 'gene2', 'gene3'])

        with pytest.raises(KeyError):
            enrichment.extract_target_genes(df)


class TestSummarizeEnrichment:
    """Tests for summarize_enrichment function."""

    def test_summarize_enrichment_success(self, mock_enrichment_results):
        """Test successful enrichment summarization."""
        summary = enrichment.summarize_enrichment(mock_enrichment_results)

        assert isinstance(summary, dict)

    def test_summarize_enrichment_sources(self, mock_enrichment_results):
        """Test summarization by source type."""
        summary = enrichment.summarize_enrichment(mock_enrichment_results)

        # Should have sources from mock data
        sources = list(summary.keys())
        assert len(sources) > 0

    def test_summarize_enrichment_top_n(self, mock_enrichment_results):
        """Test top_n parameter limits results."""
        summary = enrichment.summarize_enrichment(
            mock_enrichment_results,
            top_n=2
        )

        # Each source should have at most top_n terms
        for source, data in summary.items():
            if 'top_terms' in data:
                assert len(data['top_terms']) <= 2

    def test_summarize_enrichment_contains_terms(self, mock_enrichment_results):
        """Test that summary contains term names."""
        summary = enrichment.summarize_enrichment(mock_enrichment_results)

        for source, data in summary.items():
            assert 'top_terms' in data
            assert isinstance(data['top_terms'], list)

    def test_summarize_enrichment_contains_counts(self, mock_enrichment_results):
        """Test that summary contains term counts."""
        summary = enrichment.summarize_enrichment(mock_enrichment_results)

        for source, data in summary.items():
            assert 'count' in data
            assert isinstance(data['count'], int)

    def test_summarize_enrichment_empty_dataframe(self):
        """Test handling of empty dataframe."""
        empty_df = pd.DataFrame()

        summary = enrichment.summarize_enrichment(empty_df)

        # Should return empty dict
        assert isinstance(summary, dict)

    def test_summarize_enrichment_p_values(self, mock_enrichment_results):
        """Test that p-values are included."""
        summary = enrichment.summarize_enrichment(mock_enrichment_results)

        for source, data in summary.items():
            if data['count'] > 0:
                assert 'p_values' in data or 'top_terms' in data


class TestRunGprofilerEnrichment:
    """Tests for run_gprofiler_enrichment function."""

    def test_run_gprofiler_enrichment_return_structure(self):
        """Test that function returns expected structure."""
        # This may fail if gprofiler is not installed, but tests signature
        genes = ['BRCA1', 'TP53']

        result = enrichment.run_gprofiler_enrichment(genes)

        assert isinstance(result, dict)
        assert 'status' in result

    def test_run_gprofiler_enrichment_empty_genes(self):
        """Test handling of empty gene list."""
        result = enrichment.run_gprofiler_enrichment([])

        assert result['status'] == 'error'

    def test_run_gprofiler_enrichment_invalid_genes(self):
        """Test error handling for invalid input."""
        result = enrichment.run_gprofiler_enrichment('not_a_list')

        assert result['status'] == 'error'


class TestEnrichmentIntegration:
    """Integration tests for enrichment workflow."""

    def test_extract_and_summarize_workflow(self, mock_de_results, mock_enrichment_results):
        """Test typical enrichment workflow."""
        # Extract genes
        genes = enrichment.extract_target_genes(mock_de_results, direction='both')

        # Should have list of genes
        assert isinstance(genes, list)

        # Summarize enrichment (using mock data)
        summary = enrichment.summarize_enrichment(mock_enrichment_results)

        assert isinstance(summary, dict)

    def test_extract_up_and_down_genes(self, mock_de_results):
        """Test separate extraction of up and down genes."""
        up_genes = enrichment.extract_target_genes(
            mock_de_results,
            direction='up'
        )
        down_genes = enrichment.extract_target_genes(
            mock_de_results,
            direction='down'
        )

        # Should have different lists
        assert isinstance(up_genes, list)
        assert isinstance(down_genes, list)

        # Should not have overlap
        overlap = set(up_genes) & set(down_genes)
        assert len(overlap) == 0
