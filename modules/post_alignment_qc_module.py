"""
Post-Alignment QC Module for sRNAtlas
Provides comprehensive quality assessment of aligned small RNA reads
"""
import streamlit as st
import pandas as pd
import numpy as np
from pathlib import Path
import subprocess
import tempfile
from collections import Counter
from typing import List

import sys
sys.path.insert(0, str(Path(__file__).parent.parent))

from config import config
from modules import methods_log
from srnatlas.core.post_align_qc import (
    analyze_bam_basic, analyze_rna_type_distribution, check_pysam_installed, get_flagstat,
)


def render_post_alignment_qc_page():
    """Render the post-alignment QC page"""
    st.header("🔬 Post-Alignment QC")

    st.markdown("""
    Comprehensive quality assessment of aligned small RNA reads.
    This analysis helps identify potential issues with alignment and
    provides insights into the composition of your small RNA library.
    """)

    # Check for pysam
    if not check_pysam_installed():
        st.error("""
        ❌ **pysam not installed**. Please install it:
        ```bash
        pip install pysam
        # or
        conda install -c bioconda pysam
        ```
        """)
        return

    st.success("✅ pysam installed")

    # Check for alignment results
    bam_files = st.session_state.get('alignment_bam_files', [])

    tab1, tab2, tab3, tab4 = st.tabs([
        "📁 Input",
        "📊 Summary Statistics",
        "📈 Distributions",
        "🧬 RNA Composition"
    ])

    with tab1:
        render_post_qc_input(bam_files)

    with tab2:
        render_summary_stats()

    with tab3:
        render_distributions()

    with tab4:
        render_rna_composition()


def render_post_qc_input(alignment_bam_files: List):
    """Render input section for post-alignment QC"""
    st.subheader("Select BAM Files")

    st.checkbox(
        "Reference is a genome",
        value=not config.alignment.forward_only,
        key="post_qc_genome_reference",
        help="For RNA references nearly all reads should be on the sense strand. For a genome this check is skipped."
    )

    # Check for files from alignment step
    if alignment_bam_files:
        st.success(f"✅ **{len(alignment_bam_files)} BAM files available from Alignment step**")

        input_source = st.radio(
            "Input Source",
            options=["Use alignment results", "Upload BAM files"],
            index=0,
            horizontal=True
        )

        if input_source == "Use alignment results":
            # Show available files
            file_info = []
            for bam_path in alignment_bam_files:
                bam_path = Path(bam_path)
                if bam_path.exists():
                    size_mb = bam_path.stat().st_size / (1024 * 1024)
                    file_info.append({
                        'File': bam_path.name,
                        'Size (MB)': f"{size_mb:.2f}",
                        'Status': '✅ Ready'
                    })

            if file_info:
                st.dataframe(pd.DataFrame(file_info), width="stretch", hide_index=True)

            st.session_state.post_qc_bam_files = [Path(f) for f in alignment_bam_files if Path(f).exists()]

            if st.button("🔍 Run Post-Alignment QC", type="primary"):
                run_post_alignment_qc()
            return

    # Manual upload
    st.info("Upload sorted, indexed BAM files for QC analysis")

    uploaded_files = st.file_uploader(
        "Upload BAM files",
        type=['bam'],
        accept_multiple_files=True
    )

    if uploaded_files:
        st.success(f"Uploaded {len(uploaded_files)} BAM files")

        # Save to temp directory
        temp_dir = Path(tempfile.mkdtemp())
        saved_files = []

        for uf in uploaded_files:
            file_path = temp_dir / uf.name
            with open(file_path, 'wb') as f:
                f.write(uf.getbuffer())
            saved_files.append(file_path)

            # Try to create index if not present
            try:
                subprocess.run(['samtools', 'index', str(file_path)],
                             capture_output=True, timeout=300)
            except (subprocess.TimeoutExpired, FileNotFoundError, subprocess.CalledProcessError) as e:
                st.warning(f"Could not create BAM index: {e}")

        st.session_state.post_qc_bam_files = saved_files

        if st.button("🔍 Run Post-Alignment QC", type="primary"):
            run_post_alignment_qc()


def run_post_alignment_qc():
    """Run post-alignment QC analysis"""
    bam_files = st.session_state.get('post_qc_bam_files', [])

    if not bam_files:
        st.error("No BAM files available")
        return

    progress = st.progress(0)
    status = st.empty()

    all_results = {}

    for i, bam_file in enumerate(bam_files):
        bam_file = Path(bam_file)
        status.text(f"Analyzing {bam_file.name}...")
        progress.progress((i + 1) / len(bam_files))

        # Basic BAM analysis
        result = analyze_bam_basic(
            bam_file, stranded_reference=not st.session_state.get('post_qc_genome_reference', False)
        )
        # One entry per read is too much to keep for a whole library; the
        # distributions hold the same information.
        result.pop('lengths', None)
        result.pop('mapq_scores', None)
        result['filename'] = bam_file.name

        # Flagstat
        flagstat = get_flagstat(bam_file)
        result['flagstat'] = flagstat

        # RNA type distribution
        rna_dist = analyze_rna_type_distribution(bam_file)
        result['rna_distribution'] = rna_dist

        all_results[bam_file.name] = result

    progress.progress(1.0)
    status.text("Analysis complete!")

    st.session_state.post_qc_results = all_results
    methods_log.record('post_qc', {'files': len(all_results)}, ['samtools', 'pysam'])
    st.success(f"✅ Analyzed {len(all_results)} BAM files")
    st.rerun()


def render_summary_stats():
    """Render summary statistics section"""
    st.subheader("📊 Summary Statistics")

    results = st.session_state.get('post_qc_results')

    if not results:
        st.info("Run Post-Alignment QC first to see results.")
        return

    # Summary table
    summary_data = []
    for name, result in results.items():
        if result.get('status') == 'success':
            summary_data.append({
                'Sample': name,
                'Total Reads': f"{result.get('total_reads', 0):,}",
                'Mapped': f"{result.get('mapped_reads', 0):,}",
                'Mapping %': f"{result.get('mapping_rate', 0):.1f}%",
                'Unique %': f"{result.get('unique_rate', 0):.1f}%",
                'Mean Length': f"{result.get('mean_length', 0):.1f}",
                'Mean MAPQ': f"{result.get('mean_mapq', 0):.1f}",
            })

    if summary_data:
        st.dataframe(pd.DataFrame(summary_data), width="stretch", hide_index=True)

    # Aggregate metrics
    if results:
        col1, col2, col3, col4 = st.columns(4)

        successful = [r for r in results.values() if r.get('status') == 'success']

        if successful:
            total_mapped = sum(r.get('mapped_reads', 0) for r in successful)
            avg_mapping = np.mean([r.get('mapping_rate', 0) for r in successful])
            avg_unique = np.mean([r.get('unique_rate', 0) for r in successful])
            avg_length = np.mean([r.get('mean_length', 0) for r in successful])

            with col1:
                st.metric("Total Mapped Reads", f"{total_mapped:,}")
            with col2:
                st.metric("Avg Mapping Rate", f"{avg_mapping:.1f}%")
            with col3:
                st.metric("Avg Unique Rate", f"{avg_unique:.1f}%")
            with col4:
                st.metric("Avg Read Length", f"{avg_length:.1f} nt")

    # Strand distribution
    st.subheader("Strand Distribution")

    strand_data = []
    for name, result in results.items():
        if result.get('status') == 'success':
            total = result.get('forward_strand', 0) + result.get('reverse_strand', 0)
            if total > 0:
                strand_data.append({
                    'Sample': name,
                    'Forward': result.get('forward_strand', 0),
                    'Reverse': result.get('reverse_strand', 0),
                    'Forward %': f"{100 * result.get('forward_strand', 0) / total:.1f}%",
                    'Reverse %': f"{100 * result.get('reverse_strand', 0) / total:.1f}%",
                    'Strand check': result.get('strand_qc', 'N/A'),
                })

    if strand_data:
        st.dataframe(pd.DataFrame(strand_data), width="stretch", hide_index=True)


def sum_distributions(results: dict, key: str) -> dict:
    """Add up a value -> read count distribution over all samples"""
    total = Counter()
    for result in results.values():
        if result.get('status') == 'success':
            total.update(result.get(key, {}))
    return dict(sorted(total.items()))


def render_distributions():
    """Render distribution plots"""
    st.subheader("📈 Distributions")

    results = st.session_state.get('post_qc_results')

    if not results:
        st.info("Run Post-Alignment QC first to see results.")
        return

    import plotly.express as px
    import plotly.graph_objects as go

    # Collect all lengths for histogram
    all_lengths = sum_distributions(results, 'length_distribution')

    if all_lengths:
        # Length distribution
        st.markdown("### Read Length Distribution (Aligned Reads)")

        fig = go.Figure()
        fig.add_trace(go.Bar(
            x=list(all_lengths),
            y=list(all_lengths.values()),
            name="All Samples",
            marker_color='#3498db'
        ))

        # Add RNA type reference regions
        fig.add_vrect(x0=18, x1=25, fillcolor='green', opacity=0.1,
                     annotation_text="miRNA", annotation_position="top left")
        fig.add_vrect(x0=24, x1=32, fillcolor='red', opacity=0.1,
                     annotation_text="piRNA", annotation_position="top right")

        fig.update_layout(
            title="Aligned Read Length Distribution",
            xaxis_title="Read Length (nt)",
            yaxis_title="Count",
            showlegend=False
        )
        st.plotly_chart(fig, width="stretch")

    # 5' Nucleotide bias (important for miRNA - should be enriched for U)
    st.markdown("### 5' Nucleotide Bias")
    st.caption("miRNAs typically show enrichment for Uracil (T in DNA) at the 5' end")

    five_prime_data = []
    for name, result in results.items():
        if result.get('status') == 'success' and result.get('five_prime_nt'):
            total = sum(result['five_prime_nt'].values())
            if total > 0:
                for nt, count in result['five_prime_nt'].items():
                    five_prime_data.append({
                        'Sample': name,
                        'Nucleotide': nt,
                        'Percentage': 100 * count / total
                    })

    if five_prime_data:
        df = pd.DataFrame(five_prime_data)
        fig = px.bar(df, x='Sample', y='Percentage', color='Nucleotide',
                    title="5' Nucleotide Distribution",
                    barmode='group')
        fig.update_layout(xaxis_tickangle=-45)
        st.plotly_chart(fig, width="stretch")

    # MAPQ distribution
    st.markdown("### Mapping Quality Distribution")

    st.caption("Bowtie 1 gives every aligned read the quality 255, so this is only informative for other aligners.")
    all_mapq = sum_distributions(results, 'mapq_distribution')

    if all_mapq:
        fig = px.bar(x=list(all_mapq), y=list(all_mapq.values()),
                     title="Mapping Quality Score Distribution",
                     labels={'x': 'MAPQ Score', 'y': 'Count'})
        st.plotly_chart(fig, width="stretch")


def render_rna_composition():
    """Render RNA composition analysis"""
    st.subheader("🧬 RNA Type Composition")

    results = st.session_state.get('post_qc_results')

    if not results:
        st.info("Run Post-Alignment QC first to see results.")
        return

    st.markdown("""
    RNA type classification based on read length. This is an approximation -
    for accurate classification, alignment to specific RNA databases is recommended.
    """)

    import plotly.express as px

    # Collect RNA distribution data
    rna_data = []
    for name, result in results.items():
        if result.get('status') == 'success':
            rna_dist = result.get('rna_distribution', {})
            if rna_dist.get('status') == 'success':
                categories = rna_dist.get('categories', {})
                for rna_type, count in categories.items():
                    rna_data.append({
                        'Sample': name,
                        'RNA Type': rna_type,
                        'Count': count
                    })

    if rna_data:
        df = pd.DataFrame(rna_data)

        # Stacked bar chart
        fig = px.bar(df, x='Sample', y='Count', color='RNA Type',
                    title="RNA Type Distribution by Sample",
                    barmode='stack')
        fig.update_layout(xaxis_tickangle=-45)
        st.plotly_chart(fig, width="stretch")

        # Pie chart for combined data
        combined = df.groupby('RNA Type')['Count'].sum().reset_index()
        fig2 = px.pie(combined, values='Count', names='RNA Type',
                     title="Overall RNA Type Composition")
        st.plotly_chart(fig2, width="stretch")

    # Reference distribution
    st.markdown("### Reference/Chromosome Distribution")

    ref_data = []
    for name, result in results.items():
        if result.get('status') == 'success' and result.get('references'):
            refs = result['references']
            total = sum(refs.values())
            # Top 10 references
            for ref, count in sorted(refs.items(), key=lambda x: x[1], reverse=True)[:10]:
                ref_data.append({
                    'Sample': name,
                    'Reference': ref,
                    'Reads': count,
                    'Percentage': 100 * count / total if total > 0 else 0
                })

    if ref_data:
        df = pd.DataFrame(ref_data)
        st.dataframe(df, width="stretch", hide_index=True)
