"""
Pure business logic for functional enrichment analysis.

Core enrichment module providing functions for:
- g:Profiler-based enrichment analysis with support for GO and KEGG databases
- Target gene extraction from differential expression results
- Enrichment results summarization

Dependencies: standard library, pathlib, typing, logging, pandas, gprofiler-official
"""
import logging
from typing import List, Dict, Optional

import pandas as pd

logger = logging.getLogger(__name__)


def run_gprofiler_enrichment(
    genes: List[str],
    organism: str = "hsapiens",
    sources: Optional[List[str]] = None,
    background: Optional[List[str]] = None,
    threshold: float = 0.05
) -> Dict:
    """
    Run functional enrichment analysis using g:Profiler API.

    Queries the g:Profiler API for functional enrichment of input genes against
    specified data sources (GO terms, KEGG pathways, etc.). Results are organized
    by source type and returned as DataFrames.

    Args:
        genes: List of gene identifiers for enrichment analysis.
        organism: Organism identifier for g:Profiler (default: "hsapiens").
                 Examples: "athaliana", "mmusculus", "dmelanogaster", "celegans".
        sources: List of data sources to query (default: ["GO:BP", "GO:MF", "GO:CC", "KEGG"]).
                Available sources: "GO:BP" (biological process), "GO:MF" (molecular function),
                "GO:CC" (cellular component), "KEGG" (KEGG pathways), "REAC" (Reactome),
                "WP" (WikiPathways), "TF" (transcription factors), "MIRNA" (miRNA).
        background: Optional list of background genes for statistical comparison.
                   If provided, enrichment is calculated relative to this background set.
        threshold: Statistical significance threshold for results (default: 0.05).
                  Only terms with adjusted p-value below this threshold are returned.

    Returns:
        Dictionary containing:
            - "status": "success" or "error"
            - "results": Dict mapping source names to pandas DataFrames with columns:
                        [native, name, p_value, term_size, query_size, intersection_size,
                         precision, recall, term_id, source, effective_domain_size]
                        Empty dict if no significant results found.
            - "message": (optional) Additional information if status is "success" and no results.
            - "recognised": Number of input genes g:Profiler knows
            - "error": (optional) Error message if status is "error".

    Raises:
        No exceptions raised; all errors captured in return dict with status="error".

    Examples:
        >>> genes = ["BRCA1", "TP53", "PTEN"]
        >>> result = run_gprofiler_enrichment(
        ...     genes=genes,
        ...     organism="hsapiens",
        ...     sources=["GO:BP", "KEGG"],
        ...     threshold=0.05
        ... )
        >>> if result["status"] == "success":
        ...     for source, df in result["results"].items():
        ...         print(f"{source}: {len(df)} enriched terms")
    """
    try:
        from gprofiler import GProfiler
    except ImportError as e:
        logger.error("gprofiler-official not installed")
        return {
            "status": "error",
            "error": "gprofiler-official not installed. Install with: pip install gprofiler-official",
        }

    if not genes or not isinstance(genes, (list, tuple)):
        logger.error("genes must be a non-empty list or tuple")
        return {
            "status": "error",
            "error": "genes must be a non-empty list or tuple",
        }

    if sources is None:
        sources = ["GO:BP", "GO:MF", "GO:CC", "KEGG"]

    logger.info(
        f"Running g:Profiler enrichment for {len(genes)} genes on organism={organism}, "
        f"sources={sources}, threshold={threshold}"
    )

    try:
        gp = GProfiler(return_dataframe=True)

        results = gp.profile(
            organism=organism,
            query=genes,
            background=background,
            sources=sources,
            user_threshold=threshold,
            all_results=False,
            ordered=False,
            no_iea=False,
            combined=False,
        )

        failed = set(gp.meta["genes_metadata"]["failed"])
        recognised = len(set(genes) - failed)
        data_version = gp.meta.get("version")
        if not recognised:
            return {
                "status": "error",
                "error": f"g:Profiler knows none of these genes in {organism}, for example {genes[0]}. "
                         "Check the organism. miRNA names cannot be used, only their target genes.",
            }

        if results.empty:
            logger.info("No significant enrichment found")
            return {
                "status": "success",
                "results": {},
                "recognised": recognised,
                "data_version": data_version,
                "message": "No significant enrichment found",
            }

        # Organize results by source
        organized = {}
        for source in results["source"].unique():
            source_df = results[results["source"] == source].copy()
            organized[source] = source_df
            logger.info(f"Found {len(source_df)} terms for source={source}")

        logger.info(
            f"Enrichment analysis complete: {len(organized)} sources with results"
        )

        return {
            "status": "success",
            "results": organized,
            "recognised": recognised,
            "data_version": data_version,
        }

    except Exception as e:
        logger.error(f"g:Profiler enrichment analysis failed: {str(e)}")
        return {
            "status": "error",
            "error": str(e),
        }


def extract_target_genes(
    de_results: pd.DataFrame,
    lfc_threshold: float = 0.585,
    padj_threshold: float = 0.05,
    direction: str = "both",
) -> List[str]:
    """
    Extract significant genes from differential expression results for enrichment analysis.

    Filters genes from DE analysis results based on adjusted p-value and log2 fold-change
    thresholds. Supports filtering for up-regulated, down-regulated, or both directions.

    Args:
        de_results: DataFrame from differential expression analysis with columns:
                   - Index: gene identifiers
                   - 'padj' or 'global_FDR': Adjusted p-values (FDR)
                   - 'log2FoldChange' or 'lfc': Log2 fold-change values
        lfc_threshold: Absolute log2 fold-change threshold for significance (default: 0.585).
                      Genes with |log2FC| > lfc_threshold are considered.
                      log2(1.5) ≈ 0.585, a common default threshold.
        padj_threshold: Adjusted p-value (FDR) threshold for significance (default: 0.05).
                       Genes with padj < padj_threshold are considered significant.
        direction: Filter direction for fold-change:
                  - "up": Only up-regulated genes (log2FC > lfc_threshold)
                  - "down": Only down-regulated genes (log2FC < -lfc_threshold)
                  - "both": Both up and down-regulated genes (|log2FC| > lfc_threshold)
                  (default: "both")

    Returns:
        List of gene identifiers (from DataFrame index) meeting the filtering criteria.
        Empty list if no genes pass the thresholds.

    Raises:
        ValueError: If direction is not one of ["up", "down", "both"].
        KeyError: If required columns not found in de_results.

    Examples:
        >>> import pandas as pd
        >>> de_df = pd.DataFrame({
        ...     "log2FoldChange": [2.0, -1.5, 0.3],
        ...     "padj": [0.01, 0.02, 0.5]
        ... }, index=["GENE1", "GENE2", "GENE3"])
        >>> genes_both = extract_target_genes(de_df, direction="both")
        >>> genes_up = extract_target_genes(de_df, direction="up")
        >>> print(genes_both)  # ["GENE1", "GENE2"]
        >>> print(genes_up)    # ["GENE1"]
    """
    if direction not in ("up", "down", "both"):
        logger.error(f"Invalid direction={direction}. Must be 'up', 'down', or 'both'")
        raise ValueError("direction must be 'up', 'down', or 'both'")

    # Determine column names for adjusted p-value and log2 fold-change
    padj_col = "padj" if "padj" in de_results.columns else "global_FDR"
    lfc_col = (
        "log2FoldChange"
        if "log2FoldChange" in de_results.columns
        else "lfc"
    )

    if padj_col not in de_results.columns:
        logger.error(
            f"Adjusted p-value column not found. "
            f"Expected 'padj' or 'global_FDR', found: {de_results.columns.tolist()}"
        )
        raise KeyError(
            "Adjusted p-value column not found. "
            "Expected 'padj' or 'global_FDR'"
        )

    if lfc_col not in de_results.columns:
        logger.error(
            f"Log2 fold-change column not found. "
            f"Expected 'log2FoldChange' or 'lfc', found: {de_results.columns.tolist()}"
        )
        raise KeyError(
            "Log2 fold-change column not found. "
            "Expected 'log2FoldChange' or 'lfc'"
        )

    logger.info(
        f"Extracting target genes: direction={direction}, lfc_threshold={lfc_threshold}, "
        f"padj_threshold={padj_threshold}"
    )

    # Filter by adjusted p-value significance
    sig_mask = de_results[padj_col] < padj_threshold

    # Apply direction-specific fold-change filter
    if direction == "up":
        sig_mask = sig_mask & (de_results[lfc_col] > lfc_threshold)
    elif direction == "down":
        sig_mask = sig_mask & (de_results[lfc_col] < -lfc_threshold)
    else:  # both
        sig_mask = sig_mask & (de_results[lfc_col].abs() > lfc_threshold)

    sig_genes = de_results[sig_mask].index.tolist()

    logger.info(
        f"Extracted {len(sig_genes)} genes meeting criteria "
        f"(padj < {padj_threshold}, {direction} regulation)"
    )

    return sig_genes


def summarize_enrichment(
    enrichment_results: pd.DataFrame,
    top_n: int = 20,
) -> Dict:
    """
    Summarize functional enrichment results into a structured summary.

    Creates a summary of enrichment analysis results organized by source type
    (GO biological process, molecular function, cellular component, KEGG pathways).
    Returns top enriched terms per source ranked by statistical significance.

    Args:
        enrichment_results: DataFrame from g:Profiler enrichment results with columns:
                           [native, name, p_value, term_size, query_size, intersection_size,
                            precision, recall, term_id, source, effective_domain_size]
        top_n: Number of top terms to include per source (default: 20).

    Returns:
        Dictionary with keys for each source found:
            - "GO:BP": {"count": int, "top_terms": [term names]}
            - "GO:MF": {"count": int, "top_terms": [term names]}
            - "GO:CC": {"count": int, "top_terms": [term names]}
            - "KEGG": {"count": int, "top_terms": [term names]}
            Each source dict contains:
                - "count": Total number of enriched terms for that source
                - "top_terms": List of top_n term names sorted by p-value (ascending)
                - "p_values": List of p-values corresponding to top_terms
                - "precisions": List of precision values (% query genes in term)

    Examples:
        >>> import pandas as pd
        >>> results_df = pd.DataFrame({
        ...     "name": ["GO term 1", "GO term 2", "KEGG pathway 1"],
        ...     "p_value": [1e-5, 1e-3, 0.01],
        ...     "precision": [0.8, 0.6, 0.7],
        ...     "source": ["GO:BP", "GO:BP", "KEGG"]
        ... })
        >>> summary = summarize_enrichment(results_df, top_n=2)
        >>> print(summary["GO:BP"]["top_terms"])  # Top 2 BP terms
    """
    if enrichment_results.empty:
        logger.warning("Empty enrichment results provided")
        return {}

    logger.info(f"Summarizing enrichment results ({len(enrichment_results)} total terms)")

    # Expected sources
    expected_sources = ["GO:BP", "GO:MF", "GO:CC", "KEGG"]
    summary = {}

    for source in expected_sources:
        source_df = enrichment_results[
            enrichment_results["source"] == source
        ].copy()

        if source_df.empty:
            logger.debug(f"No enrichment results for source={source}")
            continue

        # Sort by p-value (ascending) to get most significant first
        source_df = source_df.sort_values("p_value")

        total_count = len(source_df)
        top_df = source_df.head(top_n)

        summary[source] = {
            "count": total_count,
            "top_terms": top_df["name"].tolist(),
            "p_values": top_df["p_value"].tolist(),
            "precisions": top_df["precision"].tolist() if "precision" in top_df.columns else [],
        }

        logger.info(
            f"Source={source}: {total_count} total terms, "
            f"top {len(top_df)} terms included in summary"
        )

    return summary
