"""
Pure business logic for differential expression analysis using pyDESeq2.

This module contains the core DESeq2 pipeline functionality without any UI dependencies.
All functions work with pandas DataFrames and standard Python types.

Dependencies:
    - pandas, numpy, pydeseq2
    - No Streamlit or web framework imports
"""

import logging
from pathlib import Path
from typing import Dict, List, Optional, Tuple, Callable
import numpy as np
import pandas as pd

from .stats import bh_adjust

logger = logging.getLogger(__name__)


def run_pydeseq2_analysis(
    count_matrix: pd.DataFrame,
    metadata: pd.DataFrame,
    design_formula: str = "~condition",
    contrasts: Optional[List[Tuple]] = None,
    progress_callback: Optional[Callable] = None,
    alpha: float = 0.05,
) -> Dict[str, pd.DataFrame]:
    """
    Run full DESeq2 differential expression pipeline using pyDESeq2.

    Performs complete DESeq2 analysis:
    1. Creates DESeqDataSet from count matrix and metadata
    2. Estimates size factors for normalization
    3. Estimates dispersions
    4. Runs Wald test
    5. Extracts results for each contrast
    6. Returns normalized counts and results for all contrasts

    Args:
        count_matrix: Count matrix (genes x samples).
                     Should have gene names as index and sample names as columns.
        metadata: Sample metadata DataFrame with sample information.
                 Must have samples as rows (one row per sample).
                 Design formula will reference columns in this DataFrame.
        design_formula: Design formula string for DESeq2 model (e.g., "~condition", "~condition + batch").
                       Default: "~condition"
        contrasts: Optional list of contrasts to extract results for.
                  Each contrast is a tuple: (factor_name, test_level, reference_level).
                  If None, every level of the last factor in the design is compared
                  with its alphabetically first level.
                  Example: [("condition", "treatment", "control"), ("condition", "knockdown", "control")]
        progress_callback: Optional callback function for progress updates.
                          Signature: callback(percentage: float, message: str) -> None
        alpha: FDR level that independent filtering is optimised for.

    Returns:
        Dict with keys:
            - 'status': 'success' or 'error'
            - 'results': Dict[contrast_name: str -> results_df: pd.DataFrame] with columns:
                         baseMean, log2FoldChange, lfc (alternative name), lfcSE,
                         stat, pvalue, padj, etc.
            - 'normalized_counts': pd.DataFrame with normalized counts (genes x samples)
            - 'error': error message (if status='error')
            - 'traceback': traceback string (if status='error')

    Raises:
        ImportError: If pydeseq2 is not installed.

    Example:
        >>> counts = pd.read_csv('counts.csv', index_col=0)
        >>> metadata = pd.read_csv('metadata.csv', index_col=0)
        >>> result = run_pydeseq2_analysis(
        ...     counts, metadata,
        ...     design_formula="~condition",
        ...     contrasts=[("condition", "treatment", "control")]
        ... )
        >>> if result['status'] == 'success':
        ...     results = result['results']
        ...     norm_counts = result['normalized_counts']
    """
    try:
        from pydeseq2.dds import DeseqDataSet
        from pydeseq2.ds import DeseqStats
    except ImportError as e:
        logger.error("pydeseq2 not installed")
        return {
            "status": "error",
            "error": "pyDESeq2 not installed. Install with: pip install pydeseq2",
            "traceback": str(e),
        }

    def update_progress(pct: float, msg: str) -> None:
        """Helper to safely call progress callback if provided."""
        if progress_callback:
            try:
                progress_callback(pct, msg)
            except Exception as e:
                logger.warning(f"Progress callback error: {e}")

    try:
        update_progress(5, "Preparing count matrix and metadata...")

        # Extract numeric columns from count matrix
        numeric_cols = count_matrix.select_dtypes(include=[np.number]).columns.tolist()
        if not numeric_cols:
            return {
                "status": "error",
                "error": "Count matrix has no numeric columns",
                "traceback": "",
            }

        # Prepare counts: pyDESeq2 expects samples x genes (samples as rows, genes as columns)
        counts = count_matrix[numeric_cols].T
        counts = counts.round().astype(int)

        # Ensure all counts are non-negative
        counts = counts.clip(lower=0)

        logger.info(f"Count matrix shape (samples x genes): {counts.shape}")

        update_progress(10, "Matching sample names between count matrix and metadata...")

        # Prepare metadata - ensure it matches count matrix samples
        if "SampleID" in metadata.columns:
            metadata_indexed = metadata.set_index("SampleID")
        else:
            # Try to use first column or assume index
            if metadata.index.name is None and metadata.shape[0] > 0:
                # If no proper index, use what we have
                metadata_indexed = metadata.copy()
            else:
                metadata_indexed = metadata.copy()

        # Filter to only samples present in both count matrix and metadata
        common_samples = counts.index.intersection(metadata_indexed.index)
        if len(common_samples) == 0:
            return {
                "status": "error",
                "error": "No matching samples between count matrix and metadata. "
                "Check that sample names match.",
                "traceback": "",
            }

        logger.info(f"Matched {len(common_samples)} samples")

        counts = counts.loc[common_samples]
        metadata_indexed = metadata_indexed.loc[common_samples]

        # Extract design formula components to validate metadata
        # Simple regex to find factor names in formula
        import re

        factor_names = re.findall(r"([a-zA-Z_]\w*)", design_formula)
        # Filter out operators like 'c' in interactions
        factor_names = [f for f in factor_names if f not in ["c", "s"]]

        for factor in factor_names:
            if factor not in metadata_indexed.columns:
                return {
                    "status": "error",
                    "error": f'Design factor "{factor}" not found in metadata. '
                    f"Available columns: {list(metadata_indexed.columns)}",
                    "traceback": "",
                }

            # Convert to string for categorical variable
            metadata_indexed[factor] = metadata_indexed[factor].astype(str)

        logger.info(f"Design formula: {design_formula}")
        logger.info(f"Metadata shape: {metadata_indexed.shape}")

        update_progress(15, "Creating DESeqDataSet...")

        # Create DESeqDataSet
        dds = DeseqDataSet(
            counts=counts,
            metadata=metadata_indexed,
            design=design_formula,
            refit_cooks=True,
        )

        logger.info("DESeqDataSet created")

        design_matrix = np.asarray(dds.obsm["design_matrix"], dtype=float)
        n_samples, n_coefficients = design_matrix.shape
        if n_samples <= n_coefficients:
            return {
                "status": "error",
                "error": f"No replicates: {n_samples} samples cannot support the design "
                f"{design_formula}. Each group needs at least two samples, preferably three or more.",
                "traceback": "",
            }
        if np.linalg.matrix_rank(design_matrix) < n_coefficients:
            return {
                "status": "error",
                "error": f"The factors in {design_formula} are confounded: their effects "
                "cannot be separated in these samples (for example, every treated sample is in one batch).",
                "traceback": "",
            }

        update_progress(25, "Estimating size factors...")

        # Run DESeq2 pipeline: size factors, dispersions, Wald test
        dds.deseq2()

        logger.info("DESeq2 pipeline completed")

        update_progress(50, "Extracting results for contrasts...")

        # Determine contrasts to extract
        if contrasts is None:
            # Default: the last factor, so that "~batch + condition" tests condition
            contrasts = []
            for factor in reversed(factor_names):
                levels = metadata_indexed[factor].unique()
                if len(levels) >= 2:
                    # Use the first level as reference
                    ref = sorted(levels)[0]
                    for test in sorted(levels):
                        if test != ref:
                            contrasts.append((factor, test, ref))
                    break

        results = {}
        failed = {}
        n_contrasts = len(contrasts)

        for i, contrast in enumerate(contrasts):
            factor, test_level, ref_level = contrast
            contrast_name = f"{test_level}_vs_{ref_level}"

            current_progress = 50 + int((i / max(n_contrasts, 1)) * 40)
            update_progress(
                current_progress, f"Computing statistics for {contrast_name}..."
            )

            try:
                # Get statistics for this contrast
                # Note: pyDESeq2 DeseqStats contrast parameter format is [factor, test, reference]
                stat_res = DeseqStats(
                    dds, contrast=[factor, test_level, ref_level], alpha=alpha, cooks_filter=True
                )
                stat_res.summary()

                # Get results DataFrame
                res_df = stat_res.results_df.copy()

                # Standardize column names for downstream consistency
                # pyDESeq2 may use 'lfc' instead of 'log2FoldChange'
                if "log2FoldChange" not in res_df.columns and "lfc" in res_df.columns:
                    res_df = res_df.rename(columns={"lfc": "log2FoldChange"})

                if "pvalue" not in res_df.columns and "pval" in res_df.columns:
                    res_df = res_df.rename(columns={"pval": "pvalue"})

                results[contrast_name] = res_df
                logger.info(
                    f"Results for {contrast_name}: {len(res_df)} features, "
                    f"{(res_df['padj'] < 0.05).sum() if 'padj' in res_df.columns else 'N/A'} significant (padj < 0.05)"
                )

            except Exception as e:
                logger.error(f"Error extracting results for {contrast_name}: {e}")
                failed[contrast_name] = str(e)

        if not results:
            return {
                "status": "error",
                "error": f"All contrasts failed: {failed}",
                "traceback": "",
            }

        update_progress(90, "Extracting normalized counts...")

        # Get normalized counts
        norm_counts_df = None
        try:
            # Access normalized counts from DESeqDataSet
            if hasattr(dds, "layers"):
                norm_counts = dds.layers.get("normed_counts")
                if norm_counts is not None:
                    # pyDESeq2 returns samples x genes, we want genes x samples
                    norm_counts_df = pd.DataFrame(
                        norm_counts.T, index=counts.columns, columns=counts.index
                    )
                    logger.info(f"Normalized counts shape (genes x samples): {norm_counts_df.shape}")
            elif hasattr(dds, "normed_counts"):
                norm_counts = dds.normed_counts
                norm_counts_df = pd.DataFrame(
                    norm_counts.T, index=counts.columns, columns=counts.index
                )
                logger.info(f"Normalized counts shape (genes x samples): {norm_counts_df.shape}")
        except Exception as e:
            logger.warning(f"Could not extract normalized counts: {e}")

        # Fallback: simple size factor normalization if DESeqDataSet fails
        if norm_counts_df is None:
            try:
                size_factors = counts.sum(axis=1) / counts.sum(axis=1).median()
                norm_counts = (counts.T / size_factors).T
                norm_counts_df = pd.DataFrame(
                    norm_counts.T.values, index=counts.columns, columns=counts.index
                )
                logger.warning("Using fallback size factor normalization")
            except Exception as e:
                logger.error(f"Could not compute normalized counts: {e}")

        update_progress(98, "Finalizing results...")

        return {
            "status": "success",
            "results": results,
            "normalized_counts": norm_counts_df,
            "failed_contrasts": failed,
        }

    except Exception as e:
        import traceback

        error_msg = str(e)
        tb_str = traceback.format_exc()
        logger.error(f"DESeq2 analysis failed: {error_msg}")
        logger.error(tb_str)

        return {
            "status": "error",
            "error": error_msg,
            "traceback": tb_str,
        }


def apply_global_fdr(results_dict: Dict[str, pd.DataFrame]) -> Dict[str, pd.DataFrame]:
    """
    Benjamini-Hochberg correction across the p-values of all contrasts together.

    Returns new DataFrames with a ``global_padj`` column; the input is not changed.
    Features without a p-value (outliers, all-zero counts) stay NaN.
    """
    if not results_dict:
        return {}
    pvalues = pd.concat({name: df["pvalue"] for name, df in results_dict.items()})
    adjusted = pd.Series(bh_adjust(pvalues), index=pvalues.index)
    return {
        name: df.assign(global_padj=adjusted.loc[name].to_numpy())
        for name, df in results_dict.items()
    }


def significance_column(results: pd.DataFrame) -> Optional[str]:
    """Adjusted p-value that decides significance: across all contrasts when available."""
    return next((c for c in ("global_padj", "padj") if c in results.columns), None)


def extract_significant_genes(
    de_results: pd.DataFrame,
    padj_threshold: float = 0.05,
    lfc_threshold: float = 0.585,
) -> Dict:
    """
    Extract significant genes from differential expression results.

    Identifies upregulated, downregulated, and all significant genes based on
    adjusted p-value and log2 fold-change thresholds.

    Args:
        de_results: DESeq2 results DataFrame with columns:
                   - 'padj' or 'global_padj': adjusted p-values
                   - 'log2FoldChange' or 'lfc': log2 fold changes
        padj_threshold: Adjusted p-value threshold for significance. Default: 0.05
        lfc_threshold: Log2 fold-change threshold (absolute value). Default: 0.585
                      (corresponds to ~1.5-fold change)

    Returns:
        Dict with keys:
            - 'up_genes': List of significantly upregulated gene names (lfc > lfc_threshold)
            - 'down_genes': List of significantly downregulated gene names (lfc < -lfc_threshold)
            - 'all_significant': List of all significant genes (without lfc filter)
            - 'n_up': Count of upregulated genes
            - 'n_down': Count of downregulated genes
            - 'n_significant': Total count of significant genes
            - 'padj_threshold': Threshold used for padj
            - 'lfc_threshold': Threshold used for lfc

    Example:
        >>> result = run_pydeseq2_analysis(counts, metadata)
        >>> sig_genes = extract_significant_genes(
        ...     result['results']['treatment_vs_control'],
        ...     padj_threshold=0.05,
        ...     lfc_threshold=0.585
        ... )
        >>> print(f"Up: {sig_genes['n_up']}, Down: {sig_genes['n_down']}")
    """
    # Determine column names
    padj_col = significance_column(de_results)

    lfc_col = None
    for col in ["log2FoldChange", "lfc"]:
        if col in de_results.columns:
            lfc_col = col
            break

    if padj_col is None:
        logger.warning("No adjusted p-value column found in results")
        return {
            "up_genes": [],
            "down_genes": [],
            "all_significant": [],
            "n_up": 0,
            "n_down": 0,
            "n_significant": 0,
            "padj_threshold": padj_threshold,
            "lfc_threshold": lfc_threshold,
        }

    # Find significant genes (padj threshold only)
    significant_mask = de_results[padj_col] < padj_threshold
    all_significant = de_results[significant_mask].index.tolist()

    n_significant = len(all_significant)
    logger.info(f"Found {n_significant} significant genes (padj < {padj_threshold})")

    # Further filter by fold-change if lfc column exists
    up_genes = []
    down_genes = []

    if lfc_col is not None:
        up_mask = significant_mask & (de_results[lfc_col] > lfc_threshold)
        down_mask = significant_mask & (de_results[lfc_col] < -lfc_threshold)

        up_genes = de_results[up_mask].index.tolist()
        down_genes = de_results[down_mask].index.tolist()

        logger.info(
            f"Up-regulated: {len(up_genes)}, Down-regulated: {len(down_genes)} "
            f"(|lfc| > {lfc_threshold})"
        )
    else:
        logger.warning("No log2FoldChange column found, cannot filter by fold-change")

    return {
        "up_genes": up_genes,
        "down_genes": down_genes,
        "all_significant": all_significant,
        "n_up": len(up_genes),
        "n_down": len(down_genes),
        "n_significant": n_significant,
        "padj_threshold": padj_threshold,
        "lfc_threshold": lfc_threshold,
    }
