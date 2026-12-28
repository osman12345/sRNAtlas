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

logger = logging.getLogger(__name__)


def run_pydeseq2_analysis(
    count_matrix: pd.DataFrame,
    metadata: pd.DataFrame,
    design_formula: str = "~condition",
    contrasts: Optional[List[Tuple]] = None,
    progress_callback: Optional[Callable] = None,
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
                  If None, results will be extracted for the main factor in the design.
                  Example: [("condition", "treatment", "control"), ("condition", "knockdown", "control")]
        progress_callback: Optional callback function for progress updates.
                          Signature: callback(percentage: float, message: str) -> None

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
            design_factors=design_formula,
            refit_cooks=True,
        )

        logger.info("DESeqDataSet created")

        update_progress(25, "Estimating size factors...")

        # Run DESeq2 pipeline: size factors, dispersions, Wald test
        dds.deseq2()

        logger.info("DESeq2 pipeline completed")

        update_progress(50, "Extracting results for contrasts...")

        # Determine contrasts to extract
        if contrasts is None:
            # Default: extract results for the first factor with multiple levels
            contrasts = []
            for factor in factor_names:
                levels = metadata_indexed[factor].unique()
                if len(levels) >= 2:
                    # Use the first level as reference
                    ref = sorted(levels)[0]
                    for test in sorted(levels):
                        if test != ref:
                            contrasts.append((factor, test, ref))
                    break

        results = {}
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
                    dds, contrast=[factor, test_level, ref_level], cooks_filter=True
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

                if "padj" not in res_df.columns and "padj" not in res_df.columns:
                    # Add padj if not present (fallback)
                    if "pvalue" in res_df.columns:
                        from scipy.stats import false_discovery_control

                        padj_vals = false_discovery_control(
                            res_df["pvalue"].fillna(1), method="bh"
                        )
                        res_df["padj"] = padj_vals

                results[contrast_name] = res_df
                logger.info(
                    f"Results for {contrast_name}: {len(res_df)} features, "
                    f"{(res_df['padj'] < 0.05).sum() if 'padj' in res_df.columns else 'N/A'} significant (padj < 0.05)"
                )

            except Exception as e:
                logger.error(f"Error extracting results for {contrast_name}: {e}")
                logger.warning(f"Skipping contrast {contrast_name}")
                continue

        if not results:
            return {
                "status": "error",
                "error": "All contrasts failed to compute",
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


def apply_global_fdr(
    results_dict: Dict[str, pd.DataFrame], method: str = "fdr_bh"
) -> Dict[str, pd.DataFrame]:
    """
    Apply global FDR correction across all contrasts.

    Pools p-values from all contrasts, applies FDR correction globally,
    and redistributes adjusted p-values back to individual contrast results.

    This is useful when you have multiple contrasts and want to control
    the false discovery rate across all tests simultaneously.

    Args:
        results_dict: Dictionary mapping contrast names to results DataFrames.
                     Each DataFrame should have a 'pvalue' column.
        method: FDR correction method. Default: 'fdr_bh' (Benjamini-Hochberg).
               Other options depend on scipy.stats.false_discovery_control:
               'fdr_bh', 'fdr_by', 'fdr_tst'

    Returns:
        Dict with same structure as input, with new 'global_padj' column added
        to each results DataFrame containing globally adjusted p-values.

    Example:
        >>> results = {'contrast1': df1, 'contrast2': df2}
        >>> results_global = apply_global_fdr(results)
        >>> df1_global = results_global['contrast1']
        >>> sig_global = df1_global[df1_global['global_padj'] < 0.05]
    """
    try:
        from scipy.stats import false_discovery_control
    except ImportError:
        logger.error("scipy not installed, cannot apply FDR correction")
        return results_dict

    logger.info(f"Applying global FDR correction ({method}) across all contrasts")

    # Collect all p-values with their locations
    all_pvals = []
    all_info = []  # List of (contrast_name, gene_name)

    for contrast_name, df in results_dict.items():
        # Determine p-value column name
        pval_col = "pvalue" if "pvalue" in df.columns else "pval"
        if pval_col not in df.columns:
            logger.warning(f"No p-value column in contrast {contrast_name}")
            continue

        for gene_idx in df.index:
            pval = df.loc[gene_idx, pval_col]
            # Only include valid p-values
            if not pd.isna(pval) and pval > 0:
                all_pvals.append(pval)
                all_info.append((contrast_name, gene_idx))

    logger.info(
        f"Pooled {len(all_pvals)} p-values from {len(results_dict)} contrasts"
    )

    # Apply FDR correction
    if all_pvals:
        try:
            global_padj = false_discovery_control(all_pvals, method=method)

            # Map back to results DataFrames
            for i, (contrast_name, gene_idx) in enumerate(all_info):
                if "global_padj" not in results_dict[contrast_name].columns:
                    results_dict[contrast_name]["global_padj"] = np.nan

                results_dict[contrast_name].loc[gene_idx, "global_padj"] = global_padj[i]

            logger.info("Global FDR correction applied successfully")

        except Exception as e:
            logger.error(f"Error applying FDR correction: {e}")
            return results_dict
    else:
        logger.warning("No valid p-values found for FDR correction")

    return results_dict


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
    padj_col = None
    for col in ["padj", "global_padj"]:
        if col in de_results.columns:
            padj_col = col
            break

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


def load_demo_dataset() -> Tuple[pd.DataFrame, pd.DataFrame]:
    """
    Load the built-in demo dataset for testing and examples.

    Returns demo count matrix and metadata from:
    - /data/demo/demo_counts.csv
    - /data/demo/demo_metadata.csv

    Returns:
        Tuple of (counts_df, metadata_df):
            - counts_df: pd.DataFrame with genes as index, samples as columns
            - metadata_df: pd.DataFrame with sample information
            Returns (None, None) if files are not found.

    Example:
        >>> counts, metadata = load_demo_dataset()
        >>> if counts is not None:
        ...     result = run_pydeseq2_analysis(counts, metadata)

    Notes:
        The demo dataset contains:
        - 50 miRNAs across 6 samples
        - Control group (n=3) vs Treatment group (n=3)
        - Useful for testing and documentation
    """
    try:
        # Try to find demo data relative to this module
        module_dir = Path(__file__).parent
        repo_root = module_dir.parent.parent
        demo_dir = repo_root / "data" / "demo"

        counts_file = demo_dir / "demo_counts.csv"
        metadata_file = demo_dir / "demo_metadata.csv"

        if counts_file.exists() and metadata_file.exists():
            counts = pd.read_csv(counts_file, index_col=0)
            metadata = pd.read_csv(metadata_file)

            logger.info(
                f"Demo dataset loaded: {counts.shape[0]} features × {counts.shape[1]} samples"
            )
            return counts, metadata
        else:
            logger.warning(f"Demo dataset not found at {demo_dir}")
            return None, None

    except Exception as e:
        logger.error(f"Error loading demo dataset: {e}")
        return None, None
