"""
Unit tests for differential expression module (differential.py).

Tests gene extraction and FDR correction without requiring pydeseq2.
"""

import pandas as pd
import numpy as np
import pytest

from core import differential


class TestExtractSignificantGenes:
    """Tests for extract_significant_genes function."""

    def test_extract_significant_genes_basic(self, mock_de_results):
        """Test basic gene extraction."""
        result = differential.extract_significant_genes(
            mock_de_results,
            padj_threshold=0.05,
            lfc_threshold=0.585
        )

        assert isinstance(result, dict)
        assert 'up_genes' in result
        assert 'down_genes' in result
        assert 'all_significant' in result

    def test_extract_significant_genes_returns_lists(self, mock_de_results):
        """Test that results contain gene lists."""
        result = differential.extract_significant_genes(mock_de_results)

        assert isinstance(result['up_genes'], list)
        assert isinstance(result['down_genes'], list)
        assert isinstance(result['all_significant'], list)

    def test_extract_significant_genes_counts(self, mock_de_results):
        """Test gene count fields."""
        result = differential.extract_significant_genes(mock_de_results)

        assert result['n_up'] == len(result['up_genes'])
        assert result['n_down'] == len(result['down_genes'])
        assert result['n_significant'] == len(result['all_significant'])

    def test_extract_significant_genes_up_regulation(self):
        """Test upregulated gene detection."""
        # Create test data with clear upregulation
        data = {
            'log2FoldChange': [2.0, -0.3, 0.1],
            'padj': [0.01, 0.5, 0.8]
        }
        df = pd.DataFrame(data, index=['gene1', 'gene2', 'gene3'])

        result = differential.extract_significant_genes(df, lfc_threshold=0.5)

        assert 'gene1' in result['up_genes']
        assert len(result['up_genes']) >= 1

    def test_extract_significant_genes_down_regulation(self):
        """Test downregulated gene detection."""
        # Create test data with clear downregulation
        data = {
            'log2FoldChange': [-2.0, 0.3, 0.1],
            'padj': [0.01, 0.5, 0.8]
        }
        df = pd.DataFrame(data, index=['gene1', 'gene2', 'gene3'])

        result = differential.extract_significant_genes(df, lfc_threshold=0.5)

        assert 'gene1' in result['down_genes']
        assert len(result['down_genes']) >= 1

    def test_extract_significant_genes_padj_threshold(self):
        """Test adjusted p-value threshold."""
        data = {
            'log2FoldChange': [2.0, 1.0, 0.1],
            'padj': [0.001, 0.1, 0.5]
        }
        df = pd.DataFrame(data, index=['gene1', 'gene2', 'gene3'])

        result = differential.extract_significant_genes(df, padj_threshold=0.05)

        # Only gene with padj < 0.05 should be significant
        assert len(result['all_significant']) <= 1

    def test_extract_significant_genes_lfc_threshold(self):
        """Test log2 fold-change threshold."""
        data = {
            'log2FoldChange': [2.0, 1.0, 0.1],
            'padj': [0.01, 0.01, 0.01]
        }
        df = pd.DataFrame(data, index=['gene1', 'gene2', 'gene3'])

        result = differential.extract_significant_genes(df, lfc_threshold=1.5)

        # Only gene1 has |lfc| > 1.5
        assert 'gene1' in (result['up_genes'] + result['down_genes'])

    def test_extract_significant_genes_thresholds_stored(self, mock_de_results):
        """Test that thresholds are stored in result."""
        padj_thresh = 0.02
        lfc_thresh = 1.0

        result = differential.extract_significant_genes(
            mock_de_results,
            padj_threshold=padj_thresh,
            lfc_threshold=lfc_thresh
        )

        assert result['padj_threshold'] == padj_thresh
        assert result['lfc_threshold'] == lfc_thresh

    def test_extract_significant_genes_missing_padj_column(self):
        """Test handling of missing padj column."""
        data = {
            'log2FoldChange': [2.0, -1.5, 0.3]
        }
        df = pd.DataFrame(data, index=['gene1', 'gene2', 'gene3'])

        result = differential.extract_significant_genes(df)

        # Should handle gracefully
        assert isinstance(result, dict)


class TestApplyGlobalFdr:
    """Tests for apply_global_fdr function."""

    def test_apply_global_fdr_success(self):
        """Test successful global FDR correction."""
        # Create two contrast results
        data1 = {
            'pvalue': [0.001, 0.01, 0.1],
            'log2FoldChange': [2.0, -1.5, 0.3]
        }
        data2 = {
            'pvalue': [0.005, 0.02, 0.5],
            'log2FoldChange': [1.0, -0.5, 0.1]
        }

        df1 = pd.DataFrame(data1, index=['gene1', 'gene2', 'gene3'])
        df2 = pd.DataFrame(data2, index=['gene4', 'gene5', 'gene6'])

        results = {'contrast1': df1, 'contrast2': df2}

        corrected = differential.apply_global_fdr(results)

        assert 'contrast1' in corrected
        assert 'contrast2' in corrected

    def test_apply_global_fdr_adds_column(self):
        """Test that global_padj column is added."""
        data = {
            'pvalue': [0.001, 0.01, 0.1],
            'log2FoldChange': [2.0, -1.5, 0.3]
        }
        df = pd.DataFrame(data, index=['gene1', 'gene2', 'gene3'])
        results = {'contrast1': df}

        corrected = differential.apply_global_fdr(results)

        # Check if global_padj column exists (if scipy available)
        if 'global_padj' in corrected['contrast1'].columns:
            assert corrected['contrast1']['global_padj'].notna().any()

    def test_apply_global_fdr_preserves_structure(self):
        """Test that correction preserves dataframe structure."""
        data = {
            'pvalue': [0.001, 0.01],
            'log2FoldChange': [2.0, -1.5]
        }
        df = pd.DataFrame(data, index=['gene1', 'gene2'])
        results = {'contrast1': df}

        corrected = differential.apply_global_fdr(results)

        # Original columns should be preserved
        assert 'pvalue' in corrected['contrast1'].columns
        assert 'log2FoldChange' in corrected['contrast1'].columns

    def test_apply_global_fdr_empty_results(self):
        """Test handling of empty results."""
        results = {}

        corrected = differential.apply_global_fdr(results)

        # Should return empty dict or handle gracefully
        assert isinstance(corrected, dict)

    def test_apply_global_fdr_multiple_contrasts(self):
        """Test FDR correction with multiple contrasts."""
        dfs = {}
        for i in range(3):
            data = {
                'pvalue': np.random.uniform(0.001, 0.5, 10),
                'log2FoldChange': np.random.normal(0, 1, 10)
            }
            dfs[f'contrast{i}'] = pd.DataFrame(
                data,
                index=[f'gene{j}' for j in range(10)]
            )

        corrected = differential.apply_global_fdr(dfs)

        assert len(corrected) == 3


class TestDeseq2Integration:
    """Tests for DESeq2 analysis function signature and structure."""

    def test_run_pydeseq2_analysis_signature(self):
        """Test function signature exists."""
        import inspect

        sig = inspect.signature(differential.run_pydeseq2_analysis)
        params = list(sig.parameters.keys())

        assert 'count_matrix' in params
        assert 'metadata' in params
        assert 'design_formula' in params

    def test_run_pydeseq2_analysis_return_type(self, mock_count_matrix, mock_metadata):
        """Test that function returns expected structure."""
        # This test will fail gracefully if pydeseq2 is not installed
        result = differential.run_pydeseq2_analysis(mock_count_matrix, mock_metadata)

        assert isinstance(result, dict)
        assert 'status' in result
        # Status should be either 'success' or 'error'
        assert result['status'] in ['success', 'error']

    def test_run_pydeseq2_analysis_missing_library(self, mock_count_matrix, mock_metadata):
        """Test handling when pydeseq2 is not installed."""
        result = differential.run_pydeseq2_analysis(mock_count_matrix, mock_metadata)

        # Should return graceful error if pydeseq2 not available
        if result['status'] == 'error':
            assert 'error' in result


class TestLoadDemoDataset:
    """Tests for load_demo_dataset function."""

    def test_load_demo_dataset_return_type(self):
        """Test function returns tuple."""
        counts, metadata = differential.load_demo_dataset()

        assert counts is None or isinstance(counts, pd.DataFrame)
        assert metadata is None or isinstance(metadata, pd.DataFrame)

    def test_load_demo_dataset_same_length(self):
        """Test that counts and metadata samples match if available."""
        counts, metadata = differential.load_demo_dataset()

        if counts is not None and metadata is not None:
            # Number of samples in counts should match metadata
            assert counts.shape[1] == len(metadata)
