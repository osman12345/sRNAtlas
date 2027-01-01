"""
GO/Pathway Enrichment Module for sRNAtlas
Functional enrichment analysis using g:Profiler (Python, no R required)
"""
import streamlit as st
import pandas as pd
import numpy as np
from pathlib import Path
from typing import List, Dict, Optional, Tuple

import sys
sys.path.insert(0, str(Path(__file__).parent.parent))

from config import config
from modules import methods_log
from modules.mirna_lookup import choose_significant, sequences_of, targetscan_table
from modules.small_rna_module import only_mirnas
from srnatlas.core import enrichment, targets
from srnatlas.core.mirnas import species_code
from srnatlas.core.reference_sets import supported_species
from utils.plotting import plot_enrichment_dotplot


# Unified organism mapping with codes for different services
# g:Profiler uses longer names (e.g., 'athaliana'), KEGG uses 3-letter codes (e.g., 'ath')
SUPPORTED_ORGANISMS = {
    'Arabidopsis thaliana': {'gprofiler': 'athaliana', 'kegg': 'ath'},
    'Medicago truncatula': {'gprofiler': 'mtruncatula', 'kegg': 'mtr'},
    'Oryza sativa': {'gprofiler': 'osativa', 'kegg': 'osa'},
    'Zea mays': {'gprofiler': 'zmays', 'kegg': 'zma'},
    'Glycine max': {'gprofiler': 'gmax', 'kegg': 'gmx'},
    'Homo sapiens': {'gprofiler': 'hsapiens', 'kegg': 'hsa'},
    'Mus musculus': {'gprofiler': 'mmusculus', 'kegg': 'mmu'},
    'Danio rerio': {'gprofiler': 'drerio', 'kegg': 'dre'},
    'Drosophila melanogaster': {'gprofiler': 'dmelanogaster', 'kegg': 'dme'},
    'Caenorhabditis elegans': {'gprofiler': 'celegans', 'kegg': 'cel'},
}

# Backwards compatibility alias
KEGG_ORGANISMS = {k: v['kegg'] for k, v in SUPPORTED_ORGANISMS.items()}


@st.cache_data(show_spinner="Running g:Profiler enrichment...", ttl=7200)
def _enrichment_cached(genes: tuple, organism: str, sources: tuple, background: Optional[tuple],
                       threshold: float) -> Dict:
    result = enrichment.run_gprofiler_enrichment(
        list(genes), organism, list(sources), list(background) if background else None, threshold)
    if result['status'] != 'success':
        raise RuntimeError(result['error'])  # errors must not be cached
    return result


def render_enrichment_page():
    """Render the enrichment analysis page"""
    st.header("🧬 GO & Pathway Enrichment Analysis")

    # Check requirements
    with st.expander("📦 Check Requirements"):
        try:
            import gprofiler
            st.success("✅ g:Profiler (Python) - Ready for enrichment analysis")
        except ImportError:
            st.error("❌ g:Profiler not installed. Install with: pip install gprofiler-official")

    tab1, tab2, tab3 = st.tabs([
        "📁 Input",
        "▶️ Run Analysis",
        "📊 Results"
    ])

    with tab1:
        render_enrichment_input()

    with tab2:
        render_run_enrichment()

    with tab3:
        render_enrichment_results()


def choose_target_genes(found: pd.DataFrame) -> List[str]:
    """Pick miRNAs and return the genes they target"""
    available = found['miRNA'].unique().tolist()
    chosen = st.multiselect(
        "miRNAs", options=available, default=available[:5],
        help="Many miRNAs together target most genes, and then no pathway stands out. Choose a few.")
    st.session_state.enrichment_mirnas = chosen
    found = found[found['miRNA'].isin(chosen)]
    ids = 'Gene_ID' if 'Gene_ID' in found.columns else 'Target'
    if chosen:
        numbers = found.groupby('miRNA')[ids].nunique().reindex(chosen)
        st.caption("Target genes: " + ", ".join(f"{name} {number}" for name, number in numbers.items()))
        with st.expander("View target genes"):
            st.dataframe(found, hide_index=True, width="stretch")
    return found[ids].astype(str).unique().tolist()


def read_list(uploaded) -> List[str]:
    return [g.strip() for g in uploaded.getvalue().decode('utf-8').splitlines() if g.strip()]


def render_enrichment_input():
    """Choose the genes to test and the genes to compare them with"""
    st.subheader("Input Gene List")
    st.caption("GO and KEGG describe genes, not miRNAs, so the predicted target genes are tested.")

    predicted = st.session_state.get('target_results')
    has_targets = isinstance(predicted, pd.DataFrame) and {'miRNA', 'Target'} <= set(predicted.columns) \
        and len(predicted) > 0
    source = st.radio(
        "Gene List Source",
        options=(["From the Targets page"] if has_targets else [])
        + ["From DE Results", "Upload Gene List", "Manual Entry"])

    genes, code, table = [], None, None
    origin = {'kind': 'list'}
    st.session_state.mirna_selection = None
    if source == "From the Targets page":
        code = st.session_state.get('target_results_species')
        genes = choose_target_genes(predicted)
        origin = {'kind': 'targets', 'step': 'targets'}
        table = targetscan_table(code) if code else None
    elif source == "From DE Results":
        if st.session_state.get('de_results') is None:
            st.warning("No DE results available. Run DE analysis first.")
        elif only_mirnas("This page"):
            names = choose_significant()
            sequences = sequences_of(names)
            code = species_code(sequences)
            if not names:
                st.info("Nothing passes these thresholds.")
            elif code:
                st.info(f"{len(names)} significant miRNAs")
                table = targetscan_table(code)
                if table is not None:
                    max_score = st.slider("Maximum TargetScan score", -1.0, 0.0, -0.2, 0.05,
                                          help="More negative means stronger predicted repression")
                    found = targets.targetscan_targets(sequences, table, max_score)
                    if found.empty:
                        st.warning("TargetScan has no targets for these miRNAs with this score.")
                    else:
                        genes = choose_target_genes(found)
                        origin = {'kind': 'targets', 'step': 'de', 'max_score': max_score}
            elif sequences or any('mir-' in n.lower() or 'let-7' in n.lower() for n in names):
                st.warning("Targets are built in for human, mouse and zebrafish. For other species, "
                           "predict targets on the **Targets** page first.")
            else:
                genes = names
                origin = {'kind': 'de', 'step': 'de'}
    elif source == "Upload Gene List":
        uploaded = st.file_uploader("Upload gene list (one gene per line)", type=['txt', 'csv'])
        genes = read_list(uploaded) if uploaded else []
    else:
        text = st.text_area("Enter genes (one per line)", height=200)
        genes = [g.strip() for g in text.splitlines() if g.strip()]

    if origin['kind'] == 'targets':
        origin['mirnas'] = list(st.session_state.get('enrichment_mirnas') or [])
    st.session_state.enrichment_origin = {**origin, 'selection': st.session_state.mirna_selection}
    st.session_state.enrichment_genes = genes
    if genes:
        st.success(f"{len(genes):,} genes selected")
    if code:
        st.session_state.enrichment_organism = supported_species()[code]['name']

    st.divider()
    st.subheader("Background Genes")
    background = None
    if table is not None:
        background = table['Gene_ID'].unique().tolist()
        st.markdown(f"The genes are compared with all {len(background):,} genes that have a TargetScan prediction. "
                    "Comparing with the whole genome would favour genes with long 3' UTRs.")
        if len(genes) > 0.25 * len(background):
            st.warning("More than a quarter of all these genes are selected. Choose fewer miRNAs or a stricter score.")
    elif st.checkbox("Use custom background"):
        uploaded = st.file_uploader("Upload background gene list", type=['txt', 'csv'], key='bg_upload')
        background = read_list(uploaded) if uploaded else None
    st.session_state.enrichment_background = background
    st.session_state.enrichment_origin['targetscan_background'] = table is not None


def render_run_enrichment():
    """Render run enrichment section"""
    st.subheader("Run Enrichment Analysis")

    genes = st.session_state.get('enrichment_genes')

    if not genes:
        st.warning("Please select genes in the Input tab first.")
        return

    st.success(f"Ready to analyze {len(genes)} genes")

    # Organism selection
    organism = st.selectbox(
        "Organism",
        options=list(KEGG_ORGANISMS),
        index=list(KEGG_ORGANISMS).index(st.session_state.get('enrichment_organism', 'Homo sapiens'))
    )

    # Analysis options
    st.subheader("Analysis Options")

    col1, col2 = st.columns(2)

    with col1:
        run_go_bp = st.checkbox("GO Biological Process", value=True)
        run_go_mf = st.checkbox("GO Molecular Function", value=True)
        run_go_cc = st.checkbox("GO Cellular Component", value=True)

    with col2:
        run_kegg = st.checkbox("KEGG Pathways", value=True)
        pvalue_cutoff = st.slider("P-value cutoff", 0.01, 0.10, 0.05, 0.01)

    # Run analysis
    st.divider()
    if st.button("🚀 Run Enrichment Analysis", type="primary", width="stretch"):
        background = st.session_state.get('enrichment_background')

        with st.spinner("Running enrichment analysis with g:Profiler..."):
            # Get g:Profiler organism code from unified mapping
            org_info = SUPPORTED_ORGANISMS.get(organism, {})
            org_code = org_info.get('gprofiler', 'athaliana')

            # Build sources list
            sources = []
            if run_go_bp:
                sources.append('GO:BP')
            if run_go_mf:
                sources.append('GO:MF')
            if run_go_cc:
                sources.append('GO:CC')
            if run_kegg:
                sources.append('KEGG')

            if not sources:
                st.error("Choose at least one source.")
                return
            try:
                result = _enrichment_cached(
                    tuple(sorted(genes)), org_code, tuple(sources),
                    tuple(sorted(background)) if background else None, pvalue_cutoff)
            except RuntimeError as error:
                result = {'status': 'error', 'error': str(error)}

            if result['status'] == 'success':
                st.session_state.enrichment_results = result
                origin = dict(st.session_state.get('enrichment_origin') or {'kind': 'list'})
                methods_log.record('enrichment', {
                    'input': origin, 'genes': len(genes), 'organism': organism, 'sources': sources,
                    'threshold': pvalue_cutoff, 'recognised': result['recognised'],
                    'background': len(background) if background else None,
                    'targetscan_background': origin.get('targetscan_background', False),
                    'data_version': result.get('data_version'),
                }, ['gprofiler-official'], after=[origin['step']] if 'step' in origin else [])
                st.success(f"Enrichment analysis complete! g:Profiler recognised "
                           f"{result['recognised']:,} of {len(genes):,} genes.")

                # Summary
                if result.get('results'):
                    for source, df in result['results'].items():
                        if isinstance(df, pd.DataFrame) and len(df) > 0:
                            st.metric(source, f"{len(df)} terms")
                else:
                    st.info("No significant enrichment found")
            else:
                st.error(f"Analysis failed: {result.get('error', 'Unknown error')}")


def render_enrichment_results():
    """Render enrichment results section"""
    st.subheader("Enrichment Results")

    if st.session_state.get('enrichment_results') is None:
        st.info("No results yet. Run analysis first.")
        return

    results = st.session_state.enrichment_results.get('results', {})

    if not results:
        st.warning("No significant enrichment found")
        return

    # Select source
    source = st.selectbox(
        "Select Category",
        options=list(results.keys())
    )

    df = results[source]

    if not isinstance(df, pd.DataFrame):
        df = pd.DataFrame(df)

    if df.empty:
        st.warning(f"No results for {source}")
        return

    # Summary metrics
    col1, col2, col3 = st.columns(3)

    with col1:
        st.metric("Total Terms", len(df))

    with col2:
        if 'p_value' in df.columns:
            sig = (df['p_value'] < 0.05).sum()
        elif 'pvalue' in df.columns:
            sig = (df['pvalue'] < 0.05).sum()
        else:
            sig = len(df)
        st.metric("Significant (p<0.05)", sig)

    with col3:
        if 'intersection_size' in df.columns:
            total_genes = df['intersection_size'].sum()
        elif 'Count' in df.columns:
            total_genes = df['Count'].sum()
        else:
            total_genes = "N/A"
        st.metric("Total Gene Hits", total_genes)

    # Visualization
    st.subheader("Visualization")

    viz_type = st.selectbox(
        "Plot Type",
        options=["Dot Plot", "Bar Plot", "Table"]
    )

    # Determine column names (varies by method)
    term_col = next((c for c in ['name', 'Description', 'term_name'] if c in df.columns), df.columns[0])
    pval_col = next((c for c in ['p_value', 'pvalue', 'p.adjust'] if c in df.columns), None)
    count_col = next((c for c in ['intersection_size', 'Count', 'gene_count'] if c in df.columns), None)
    ratio_col = next((c for c in ['precision', 'GeneRatio', 'gene_ratio'] if c in df.columns), None)

    top_n = st.slider("Number of terms to show", 5, 50, 20)

    if viz_type == "Dot Plot" and pval_col and count_col:
        # Sort by p-value
        plot_df = df.nsmallest(top_n, pval_col).copy()

        if ratio_col:
            fig = plot_enrichment_dotplot(
                plot_df,
                term_col=term_col,
                pval_col=pval_col,
                count_col=count_col,
                generatio_col=ratio_col,
                top_n=top_n,
                title=f"{source} Enrichment"
            )
        else:
            # Create simple dot plot with plotly
            import plotly.express as px

            plot_df['neg_log10_p'] = -np.log10(plot_df[pval_col].clip(lower=1e-50))

            fig = px.scatter(
                plot_df,
                x='neg_log10_p',
                y=term_col,
                size=count_col,
                color='neg_log10_p',
                color_continuous_scale='Reds',
                title=f"{source} Enrichment"
            )
            fig.update_layout(
                yaxis=dict(categoryorder='total ascending'),
                height=max(400, top_n * 25)
            )

        st.plotly_chart(fig, width="stretch")

    elif viz_type == "Bar Plot" and pval_col:
        import plotly.express as px

        plot_df = df.nsmallest(top_n, pval_col).copy()
        plot_df['neg_log10_p'] = -np.log10(plot_df[pval_col].clip(lower=1e-50))

        fig = px.bar(
            plot_df,
            x='neg_log10_p',
            y=term_col,
            orientation='h',
            color='neg_log10_p',
            color_continuous_scale='Reds',
            title=f"{source} Enrichment"
        )
        fig.update_layout(
            yaxis=dict(categoryorder='total ascending'),
            height=max(400, top_n * 25)
        )
        st.plotly_chart(fig, width="stretch")

    else:  # Table
        st.dataframe(df.head(top_n), width="stretch")

    # Download
    st.divider()
    csv = df.to_csv(index=False)
    st.download_button(
        f"📥 Download {source} Results",
        csv,
        f"{source}_enrichment.csv",
        "text/csv"
    )

    # Download all results
    if len(results) > 1:
        if st.button("📥 Download All Results"):
            import io
            import zipfile

            buffer = io.BytesIO()
            with zipfile.ZipFile(buffer, 'w', zipfile.ZIP_DEFLATED) as zf:
                for src, src_df in results.items():
                    if isinstance(src_df, pd.DataFrame):
                        zf.writestr(f"{src}_enrichment.csv", src_df.to_csv(index=False))

            st.download_button(
                "📥 Download ZIP",
                buffer.getvalue(),
                "enrichment_results.zip",
                "application/zip"
            )
