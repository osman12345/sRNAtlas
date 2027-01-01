"""
Counting Module for sRNAtlas
Extracts read counts from BAM files and annotates with RNAcentral data
"""
import streamlit as st
import pandas as pd
import numpy as np
from pathlib import Path
from typing import List, Optional
import tempfile

import sys
sys.path.insert(0, str(Path(__file__).parent.parent))

from config import config
from utils.file_handlers import parse_fasta_annotations
from utils.plotting import plot_rna_type_distribution
from utils.error_handling import ErrorClassifier, format_error_for_streamlit
from modules import methods_log, small_rna_module
from modules.mirna_lookup import reference_directory
from srnatlas.core.mirnas import annotate_mirnas
from srnatlas.core.composition import HAIRPIN_REST, UNASSIGNED, rna_composition
from srnatlas.core.isomirs import isomir_matrix, mirna_matrix
from srnatlas.core.methods import pirna_settings, trna_settings
from srnatlas.core.pirnas import has_pirnas, pirna_check, pirna_matrix
from srnatlas.core.reference_sets import load_reference_set
from srnatlas.core.trna_fragments import fragment_matrix
from srnatlas.results import ISOMIR_LIMITS
from srnatlas.core.counting import (
    COUNTING_MODES, COUNTING_MODE_FRACTIONAL, COUNTING_MODE_PRIMARY, COUNTING_MODE_UNIQUE,
    filter_low_counts, process_bam_files_with_stats, sample_name_from_bam, validate_bam_before_counting,
)

# Colours of the RNA types. The table below the chart has all types
OTHER_TYPES = "other RNA"
TYPE_COLORS = {
    'miRNA': '#257de0', HAIRPIN_REST: '#f47230', 'tRNA': '#00b894', 'rRNA': '#f2a600', 'Mt_tRNA': '#ee7fac',
    'snoRNA': '#008a17', 'piRNA': '#6a4ce2', 'Y_RNA': '#ec4647', OTHER_TYPES: '#7f7f7f', UNASSIGNED: '#d0d0d0',
}


def sample_columns(counts: pd.DataFrame) -> List[str]:
    """Sample columns of a count table, leaving out numeric annotations such as sequence_length"""
    annotations = st.session_state.get('annotations')
    known = set() if annotations is None else set(annotations.columns)
    return [c for c in counts.select_dtypes(include=[np.number]).columns if c not in known]


def set_count_matrix(counts: pd.DataFrame, sample_stats: Optional[pd.DataFrame] = None, source: str = 'upload',
                     after=(), **settings) -> None:
    """Store new counts and drop everything derived from the previous ones"""
    st.session_state.count_matrix = counts
    st.session_state.sample_stats = sample_stats
    st.session_state.annotated_counts = None
    st.session_state.de_results = None
    st.session_state.isomir_counts = None
    st.session_state.rna_composition = None
    small_rna_module.keep_counts(None)
    st.session_state.target_results = None
    st.session_state.enrichment_results = None
    methods_log.forget('counting', 'filtering', 'de', 'targets', 'enrichment', 'arms')
    if counts is not None:
        methods_log.record('counting', {
            'source': source, 'features': len(counts), 'samples': len(sample_columns(counts)), **settings,
        }, [] if source in ('upload', 'demo') else ['pysam', 'pandas', 'numpy'], after=after)


def annotate_count_matrix(count_matrix: pd.DataFrame, annotations: pd.DataFrame) -> pd.DataFrame:
    """Add annotation columns to a count matrix, one row per RNA"""
    unique = annotations.drop_duplicates('full_id').set_index('full_id')
    unique = unique.drop(columns=[c for c in unique.columns if c in count_matrix.columns])
    annotated = count_matrix.join(unique)
    annotated.index.name = 'full_id'
    return annotated


def count_with_set(bam_files: List[Path], reference_path: str) -> None:
    """Count all small RNAs of samples aligned to a reference set"""
    reference = load_reference_set(reference_path)
    bams = {sample_name_from_bam(b): Path(b) for b in bam_files}
    isomirs = isomir_matrix(bams, reference.hairpin, reference.mature)
    counts = mirna_matrix(isomirs)
    counts = counts.loc[counts.sum(axis=1).sort_values(ascending=False).index]
    composition = rna_composition(bams, counts)
    fragments = fragment_matrix(bams, reference.other) if reference.other else None
    pirnas = check = None
    if any(has_pirnas(b) for b in bams.values()):
        pirnas, check = pirna_matrix(bams), pirna_check(bams)
    set_count_matrix(counts, source='reference set', after=['alignment'], **ISOMIR_LIMITS,
                     **trna_settings(fragments), **pirna_settings(pirnas, check))
    small_rna_module.keep_counts(counts, fragments, pirnas, check)
    st.session_state.isomir_counts = isomirs
    st.session_state.rna_composition = composition


def render_set_counting(bam_files: List[Path], reference_path: str) -> None:
    """Counting for samples aligned to a reference set"""
    st.info("These samples were aligned to a **reference set**. Reads are counted per mature miRNA, isomiRs included. "
            "miRNAs with identical sequences are reported together, for example `miR-1-1/miR-1-2`. "
            "tRNA fragments, and piRNAs if you looked for them, are counted too.")
    if st.button("🔢 Count small RNAs", type="primary"):
        with st.spinner("Counting..."):
            try:
                count_with_set(bam_files, reference_path)
            except (ValueError, OSError) as e:
                st.error(f"Counting failed: {e}")
                return
        counts = st.session_state.count_matrix
        st.success(f"Counted {counts.shape[0]} miRNAs in {counts.shape[1]} samples. See the Count Matrix tab.")


def render_composition() -> None:
    """RNA types of each library"""
    table = st.session_state.get('rna_composition')
    if table is None:
        return
    import plotly.express as px

    st.subheader("RNA types")
    shown = table.groupby([t if t in TYPE_COLORS else OTHER_TYPES for t in table.index]).sum()
    shown = shown.loc[[t for t in TYPE_COLORS if t in shown.index]].rename_axis('rna_type')
    share = (100 * shown / shown.sum()).reset_index().melt('rna_type', var_name='Sample', value_name='Reads (%)')
    st.plotly_chart(px.bar(share, x='Sample', y='Reads (%)', color='rna_type', color_discrete_map=TYPE_COLORS,
                           labels={'rna_type': 'RNA type'}), width="stretch")
    st.dataframe(table, width="stretch")
    col1, col2 = st.columns(2)
    col1.download_button("📥 Download RNA types", table.to_csv(), "rna_types.csv", "text/csv")
    if st.session_state.get('isomir_counts') is not None:
        col2.download_button("📥 Download isomiR counts", st.session_state.isomir_counts.to_csv(),
                             "isomirs.csv", "text/csv")


def render_counting_page():
    """Render the counting page"""
    st.header("📈 Read Counting & Annotation")

    tab1, tab2, tab5, tab3, tab4 = st.tabs([
        "📁 Input Data",
        "🔢 Count Matrix",
        "🧩 tRNA fragments & piRNAs",
        "🏷️ Annotation",
        "🔍 Filtering"
    ])

    with tab1:
        render_counting_input()

    with tab2:
        render_count_matrix()

    with tab3:
        render_annotation()

    with tab4:
        render_filtering()

    with tab5:
        small_rna_module.render_trna_fragments()
        st.divider()
        small_rna_module.render_pirnas()


def render_counting_input():
    """Render input data section"""
    st.subheader("Input Data")

    input_type = st.radio(
        "Input Type",
        options=["BAM files", "Count matrix (CSV)"]
    )

    if input_type == "BAM files":
        # Check for pysam
        try:
            import pysam
            st.success("✅ pysam available")
        except ImportError:
            st.error("❌ pysam not installed. Install with: pip install pysam")
            return

        # Check if BAM files are available from alignment step
        alignment_bams = st.session_state.get('alignment_bam_files')
        alignment_dir = st.session_state.get('alignment_output_dir')
        bams_from_alignment = alignment_bams and len(alignment_bams) > 0

        bam_files = None
        use_alignment_bams = False

        if bams_from_alignment:
            st.success(f"✅ {len(alignment_bams)} BAM files available from Alignment step")

            input_source = st.radio(
                "Input Source",
                options=["Use BAMs from Alignment", "Upload new BAM files"],
                index=0,
                help="Use BAM files from previous alignment, or upload new ones"
            )

            if input_source == "Use BAMs from Alignment":
                st.info(f"Using BAM files from: {alignment_dir or 'alignment output'}")

                # Show file list
                file_info = [{'Filename': Path(f).name, 'Source': 'Alignment Step'} for f in alignment_bams]
                st.dataframe(pd.DataFrame(file_info), width="stretch")

                use_alignment_bams = True
            else:
                bam_files = st.file_uploader(
                    "Upload BAM files",
                    type=['bam'],
                    accept_multiple_files=True
                )
        else:
            bam_files = st.file_uploader(
                "Upload BAM files",
                type=['bam'],
                accept_multiple_files=True
            )

        if bam_files:
            st.info(f"Uploaded {len(bam_files)} BAM files")

        reference_set = st.session_state.get('alignment_reference_set')
        if use_alignment_bams and reference_set:
            render_set_counting(alignment_bams, reference_set)
            return

        has_bams = bam_files or use_alignment_bams

        if has_bams:
            st.subheader("⚙️ Counting Settings")

            # Counting mode selector
            counting_mode = st.selectbox(
                "Multi-mapper Handling",
                options=list(COUNTING_MODES.keys()),
                format_func=lambda x: COUNTING_MODES[x],
                index=list(COUNTING_MODES).index(COUNTING_MODE_FRACTIONAL),
                help="""
                **All alignments**: Count every alignment (counts multi-mapped reads several times)

                **Unique only**: Only count reads with a single hit (loses most miRNA families)

                **Fractional**: Each read contributes 1/n to each of its n alignments (recommended for miRNA families)

                **Primary only**: Count one hit per read, chosen arbitrarily among equally good ones
                """
            )

            # Store in session state for reports
            st.session_state.counting_mode = counting_mode

            min_mapq = st.slider(
                "Minimum Mapping Quality",
                0, 60, config.counting.min_mapq,
                help="Keep 0 for Bowtie 1 alignments: it gives every read the same quality (255)"
            )
            st.caption("Only reads on the sense strand of each reference RNA are counted.")

            # Show mode-specific info
            if counting_mode == COUNTING_MODE_UNIQUE:
                st.info("💡 **Unique mode**: Reads that match several RNAs, such as miRNA family members, are excluded.")
            elif counting_mode == COUNTING_MODE_FRACTIONAL:
                st.info("💡 **Fractional mode**: A read mapping to 3 locations will contribute 0.33 counts to each.")
            elif counting_mode == COUNTING_MODE_PRIMARY:
                st.info("💡 **Primary mode**: Each read is counted once; for identical RNAs the choice of copy is arbitrary.")

            if st.button("🔢 Generate Count Matrix", type="primary"):
                # Get BAM file paths
                bam_paths = []

                if use_alignment_bams:
                    # Use BAMs from alignment step
                    bam_paths = [Path(f) for f in alignment_bams]
                else:
                    # Save uploaded files temporarily
                    temp_dir = Path(tempfile.mkdtemp())
                    for bf in bam_files:
                        file_path = temp_dir / bf.name
                        with open(file_path, 'wb') as f:
                            f.write(bf.getbuffer())
                        bam_paths.append(file_path)

                # Process BAM files
                progress_bar = st.progress(0)
                status_text = st.empty()

                def update_progress(progress, message):
                    progress_bar.progress(progress)
                    status_text.text(message)

                with st.spinner("Counting reads..."):
                    count_matrix, count_error = None, None
                    try:
                        count_matrix, sample_stats = process_bam_files_with_stats(
                            bam_paths,
                            count_mode=counting_mode,
                            min_mapq=min_mapq,
                            progress_callback=update_progress
                        )
                    except ValueError as e:
                        count_error = str(e)
                progress_bar.progress(1.0)
                status_text.empty()

                if count_matrix is not None:
                    set_count_matrix(count_matrix, sample_stats, source='BAM files', mode=counting_mode,
                                     min_mapq=min_mapq, after=['alignment'] if use_alignment_bams else [])

                    # Show mode-specific success message
                    mode_msg = COUNTING_MODES.get(counting_mode, counting_mode)
                    st.success(f"Generated count matrix: {count_matrix.shape[0]} RNAs × {count_matrix.shape[1]} samples")
                    st.caption(f"Counting mode: {mode_msg}")
                else:
                    st.error(f"No count matrix was made, because a sample could not be counted. {count_error}")

                    # Try to show specific errors for each BAM with actionable diagnostics
                    st.markdown("**BAM file status:**")
                    for bam_path in bam_paths:
                        is_valid, error_msg = validate_bam_before_counting(bam_path)
                        if is_valid:
                            st.markdown(f"- ✅ {bam_path.name}: OK")
                        else:
                            st.markdown(f"- ❌ **{bam_path.name}**")
                            # Get actionable error info
                            diag_error = ErrorClassifier.classify_bam_error(error_msg, bam_path)
                            st.markdown(format_error_for_streamlit(diag_error))

    else:  # Count matrix
        count_file = st.file_uploader(
            "Upload count matrix (CSV)",
            type=['csv', 'tsv', 'txt']
        )

        if count_file:
            # Detect delimiter
            content = count_file.getvalue().decode('utf-8')
            sep = '\t' if '\t' in content.split('\n')[0] else ','

            count_file.seek(0)
            try:
                counts = pd.read_csv(count_file, sep=sep, index_col=0)
                # The uploader keeps its file on every rerun; load each file once
                # so that filtering or annotating is not undone.
                if st.session_state.get('_count_upload_id') != count_file.file_id:
                    set_count_matrix(counts)
                    st.session_state._count_upload_id = count_file.file_id
                st.success(f"Loaded count matrix: {counts.shape[0]} features × {counts.shape[1]} columns")

                # Show preview
                st.dataframe(counts.head(10), width="stretch")

            except Exception as e:
                st.error(f"Error loading file: {e}")


def render_count_matrix():
    """Render count matrix visualization"""
    st.subheader("Count Matrix")

    if st.session_state.get('count_matrix') is None:
        st.info("Please load data in the 'Input Data' tab first.")
        return

    small_rna_module.render_choice()
    counts = st.session_state.count_matrix

    # Identify sample columns
    sample_cols = sample_columns(counts)

    # Summary stats
    col1, col2, col3, col4 = st.columns(4)

    with col1:
        st.metric("Total Features", f"{len(counts):,}")

    with col2:
        st.metric("Samples", len(sample_cols))

    with col3:
        total_reads = counts[sample_cols].sum().sum()
        st.metric("Total Reads", f"{total_reads:,.0f}")

    with col4:
        detected = (counts[sample_cols].sum(axis=1) > 0).sum()
        st.metric("Detected Features", f"{detected:,}")

    # Sample statistics
    if st.session_state.get('sample_stats') is not None:
        st.subheader("Sample Statistics")
        st.dataframe(st.session_state.sample_stats, width="stretch")

    render_composition()

    # Top features
    st.subheader("Top Abundant Features")

    top_n = st.slider("Number of features to show", 10, 100, 20)
    top_features = counts[sample_cols].sum(axis=1).nlargest(top_n)

    import plotly.express as px

    fig = px.bar(
        x=top_features.values[::-1],
        y=top_features.index[::-1],
        orientation='h',
        title=f"Top {top_n} Most Abundant Features",
        labels={'x': 'Total Reads', 'y': 'RNA ID'}
    )
    fig.update_layout(height=150 + 22 * len(top_features))
    fig.update_yaxes(dtick=1)  # every name
    st.plotly_chart(fig, width="stretch")

    # Download
    st.divider()
    csv = counts.to_csv()
    st.download_button(
        "📥 Download Count Matrix",
        csv,
        "count_matrix.csv",
        "text/csv"
    )


@st.cache_data(show_spinner=False, max_entries=8)
def known_mirnas(names: tuple, reference: Optional[Path]) -> pd.DataFrame:
    """Annotation of the miRNAs from the reference set in use, or else from miRBase"""
    found = annotate_mirnas(names, reference)
    return found if len(found) else annotate_mirnas(names)


def render_annotation():
    """Render annotation section"""
    st.subheader("RNA Annotation")

    if st.session_state.get('count_matrix') is None:
        st.info("Please load count data first.")
        return

    counts = st.session_state.count_matrix

    known = known_mirnas(tuple(counts.index.astype(str)), reference_directory())
    if len(known):
        st.success(f"{len(known):,} of {len(counts):,} rows are known miRNAs and are annotated automatically. "
                   "There is nothing to upload.")
        st.dataframe(known, hide_index=True, width="stretch")
        st.download_button("📥 Download counts with annotation", annotate_count_matrix(counts, known).to_csv(),
                           "annotated_mirna_counts.csv", "text/csv")
        if not st.checkbox("Use my own annotation file instead"):
            return

    annotation_option = st.radio(
        "Annotation Source",
        options=["Upload annotation file", "Parse from FASTA headers"]
    )

    if annotation_option == "Upload annotation file":
        annot_file = st.file_uploader(
            "Upload annotation CSV",
            type=['csv', 'tsv', 'txt']
        )

        if annot_file:
            # Detect delimiter
            content = annot_file.getvalue().decode('utf-8')
            sep = '\t' if '\t' in content.split('\n')[0] else ','

            annot_file.seek(0)
            try:
                annotations = pd.read_csv(annot_file, sep=sep)

                if 'full_id' not in annotations.columns:
                    # Take the first column as the RNA name
                    annotations = annotations.rename(columns={annotations.columns[0]: 'full_id'})

                st.session_state.annotations = annotations
                st.success(f"Loaded {len(annotations)} annotations")

                # Preview
                st.dataframe(annotations.head(10), width="stretch")

            except Exception as e:
                st.error(f"Error loading annotations: {e}")

    else:  # Parse from FASTA headers
        fasta_file = st.file_uploader(
            "Upload Reference FASTA",
            type=['fasta', 'fa', 'fna', 'gz']
        )

        if fasta_file:
            if st.button("🏷️ Parse Annotations"):
                with st.spinner("Parsing FASTA headers..."):
                    # Save temporarily
                    temp_dir = Path(tempfile.mkdtemp())
                    fasta_path = temp_dir / fasta_file.name
                    with open(fasta_path, 'wb') as f:
                        f.write(fasta_file.getbuffer())

                    # Parse
                    annotations = parse_fasta_annotations(fasta_path)

                    st.session_state.annotations = annotations
                    st.success(f"Parsed {len(annotations)} annotations")

    # Merge annotations with counts
    if st.session_state.get('annotations') is not None:
        annotations = st.session_state.annotations

        st.divider()
        st.subheader("Merge Annotations with Counts")

        if st.button("🔗 Merge"):
            with st.spinner("Merging..."):
                annotated = annotate_count_matrix(counts, annotations)
                st.session_state.annotated_counts = annotated
                st.success(f"Created annotated matrix: {annotated.shape}")

        if st.session_state.get('annotated_counts') is not None:
            annotated = st.session_state.annotated_counts

            # Show RNA type distribution
            if 'RNA_category' in annotated.columns:
                st.subheader("RNA Type Distribution")

                sample_cols = sample_columns(annotated)
                fig = plot_rna_type_distribution(annotated, annotated[sample_cols])
                st.plotly_chart(fig, width="stretch")

                # Type counts table
                type_counts = annotated['RNA_category'].value_counts()
                st.dataframe(type_counts, width="stretch")

            # Download
            csv = annotated.to_csv()
            st.download_button(
                "📥 Download Annotated Counts",
                csv,
                "annotated_counts.csv",
                "text/csv"
            )


def render_filtering():
    """Render filtering section"""
    st.subheader("Low-Count Filtering")

    counts = st.session_state.get('annotated_counts')
    if counts is None:
        counts = st.session_state.get('count_matrix')

    if counts is None:
        st.info("Please load count data first.")
        return

    sample_cols = sample_columns(counts)

    st.markdown("""
    Filter out lowly-expressed features to improve statistical power in downstream analysis.
    The default settings require at least 0.5 CPM in at least 2 samples.
    """)

    col1, col2 = st.columns(2)

    with col1:
        min_cpm = st.slider(
            "Minimum CPM",
            0.0, 10.0, config.counting.min_cpm,
            step=0.1,
            help="Minimum counts per million threshold"
        )

    with col2:
        # Handle edge case when there's only 1 sample
        if len(sample_cols) <= 1:
            min_samples = 1
            st.info("Only 1 sample - minimum samples set to 1")
        else:
            min_samples = st.slider(
                "Minimum Samples",
                1, len(sample_cols), min(config.counting.min_samples_detected, len(sample_cols)),
                help="Feature must pass threshold in at least this many samples"
            )

    # Preview filter effect
    st.subheader("Filter Preview")

    keep = counts.index.isin(filter_low_counts(counts[sample_cols], min_cpm, min_samples).index)

    col1, col2, col3 = st.columns(3)

    with col1:
        st.metric("Before Filtering", len(counts))

    with col2:
        st.metric("After Filtering", keep.sum())

    with col3:
        removed = len(counts) - keep.sum()
        st.metric("Removed", removed, delta=f"-{100*removed/len(counts):.1f}%")

    # Show distribution of features being removed
    import plotly.express as px

    kept_total = counts.loc[keep, sample_cols].sum(axis=1)
    removed_total = counts.loc[~keep, sample_cols].sum(axis=1)

    col1, col2 = st.columns(2)

    with col1:
        st.markdown("**Kept Features**")
        if len(kept_total) > 0:
            fig = px.histogram(kept_total, nbins=50, title="Total counts distribution (kept)")
            fig.update_layout(showlegend=False)
            st.plotly_chart(fig, width="stretch")

    with col2:
        st.markdown("**Removed Features**")
        if len(removed_total) > 0:
            fig = px.histogram(removed_total, nbins=50, title="Total counts distribution (removed)")
            fig.update_layout(showlegend=False)
            st.plotly_chart(fig, width="stretch")

    # Apply filter
    st.divider()
    if st.button("✅ Apply Filter", type="primary"):
        filtered_counts = counts[keep].copy()

        if st.session_state.get('annotated_counts') is not None:
            st.session_state.annotated_counts = filtered_counts
        else:
            st.session_state.count_matrix = filtered_counts
        log = st.session_state.get('methods_log') or {}
        earlier = log['filtering']['record']['settings']['filters'] if 'filtering' in log else []
        methods_log.record('filtering', {'filters': [*earlier, {
            'min_cpm': min_cpm, 'min_samples': min_samples, 'before': len(counts), 'after': len(filtered_counts),
        }]}, after=['counting'])

        st.success(f"Filter applied! {len(filtered_counts)} features remaining.")

        # Download
        csv = filtered_counts.to_csv()
        st.download_button(
            "📥 Download Filtered Counts",
            csv,
            "filtered_counts.csv",
            "text/csv"
        )
