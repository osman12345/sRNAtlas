"""
Alignment Module for sRNAtlas
Handles Bowtie alignment optimized for small RNA sequences
"""
import streamlit as st
import pandas as pd
from pathlib import Path
import tempfile
from typing import Dict

import sys
sys.path.insert(0, str(Path(__file__).parent.parent))

from config import config
from utils.error_handling import ErrorClassifier, format_error_for_streamlit
from utils.file_handlers import validate_safe_path
from modules import methods_log
from modules.demo_module import demo_reads_loaded
from srnatlas.core import demo
from srnatlas.core import alignment as core_alignment
from srnatlas.core.composition import align_by_priority
from srnatlas.core.methods import logged_commands
from srnatlas.core.reference_sets import ReferenceSet, list_reference_sets, load_reference_set
from srnatlas.core.alignment import (
    check_bowtie_installed, check_samtools_installed, prepare_reference, sample_name_from_fastq,
)


def build_bowtie_index(fasta_file: Path, output_prefix: Path) -> Dict:
    """Build a Bowtie index from a DNA-alphabet copy of a FASTA file"""
    try:
        fasta_file = validate_safe_path(fasta_file, must_exist=True)
        output_prefix = validate_safe_path(output_prefix.parent) / output_prefix.name
        with tempfile.TemporaryDirectory() as temp_dir:
            dna_fasta = Path(temp_dir) / "reference.fa"
            prepare_reference(fasta_file, dna_fasta)
            return core_alignment.build_bowtie_index(
                dna_fasta, output_prefix, threads=config.alignment.threads
            )
    except (ValueError, OSError) as e:
        return {'status': 'error', 'error': str(e)}


def run_alignment(fastq_file: Path, index_prefix: Path, output_dir: Path, settings=None) -> Dict:
    """Align one sample with the settings chosen on this page"""
    settings = settings or config.alignment
    return core_alignment.run_alignment(
        validate_safe_path(fastq_file, must_exist=True),
        validate_safe_path(index_prefix),
        validate_safe_path(output_dir),
        threads=settings.threads,
        mismatches=settings.mismatches,
        max_alignments=settings.max_alignments,
        suppress_multi=settings.suppress_multi,
        report_all=settings.report_all,
        best_mode=settings.best_mode,
        strata=settings.strata,
        forward_only=settings.forward_only,
    )


def align_to_set(fastq_file: Path, reference: ReferenceSet, output_dir: Path, pirnas: bool = False) -> Dict:
    """Align one sample to a reference set: miRNAs first, then other RNAs, then piRNAs"""
    fastq_file = validate_safe_path(fastq_file, must_exist=True)
    output_dir = validate_safe_path(output_dir)
    settings = config.alignment
    hairpins = reference.path / "hairpin"
    if reference.other is None:
        return core_alignment.run_alignment(
            fastq_file, hairpins, output_dir, threads=settings.threads,
            mismatches=settings.mismatches, max_alignments=settings.max_alignments)
    return align_by_priority(
        fastq_file, hairpins, reference.path / "other_rna", output_dir, threads=settings.threads,
        mismatches=settings.mismatches, max_alignments=settings.max_alignments,
        pirna_index=reference.path / "pirna" if pirnas else None)


def pirna_option(reference: ReferenceSet, key: str) -> bool:
    """Ask whether to look for piRNAs"""
    if reference.pirna is None or reference.other is None:
        st.caption("To look for piRNAs, first add them to this reference set on the **Databases** page. They are found in "
                   "ovary and testis.")
        return False
    return st.checkbox(
        "Also look for piRNAs", value=False, key=key,
        help="For ovary and testis. Elsewhere, reads that match an annotated piRNA are nearly always fragments of other RNAs. "
             "piRNAs are matched last, and the result tells whether the samples show signs of real piRNAs.")


def alignment_signature(index_prefix: str, settings, pirnas: bool = False) -> Dict:
    """What a finished sample depends on besides its reads; used to decide on resuming"""
    index_files = sorted(Path(index_prefix).parent.glob(f"{Path(index_prefix).name}.*ebwt*"))
    return {
        'index': str(index_prefix),
        'index_built': [f.stat().st_mtime for f in index_files],
        'pirnas': pirnas,
        **{name: getattr(settings, name) for name in (
            'mismatches', 'max_alignments', 'suppress_multi', 'report_all',
            'best_mode', 'strata', 'forward_only')},
    }


def reads_identity(fastq: Path, uploaded: bool) -> str:
    """Tells whether a finished sample was made from these reads"""
    # Uploads are saved to a new directory on every run.
    return f"{Path(fastq).name}, {Path(fastq).stat().st_size} bytes" if uploaded else str(fastq)


def record_alignment(results: Dict, reference_set, input_source: str) -> None:
    """Keep the settings for the Methods section"""
    done = [r for r in results.values() if r.get('status') == 'success']
    if not done:
        return
    # align_to_set leaves these options at the defaults of the package
    settings = config.alignment
    first = done[0]
    methods_log.record('alignment', {
        'reference_set': reference_set.info if reference_set else None,
        'reference': reference_name(st.session_state.reference_index),
        'mismatches': config.alignment.mismatches, 'max_alignments': config.alignment.max_alignments,
        'pirna': bool(reference_set and st.session_state.get('alignment_pirnas')),
        'suppress_multi': 0 if reference_set else settings.suppress_multi,
        'report_all': False if reference_set else settings.report_all,
        'best_mode': True if reference_set else settings.best_mode,
        'strata': True if reference_set else settings.strata,
        'forward_only': True if reference_set else settings.forward_only,
        'samples': len(done), 'reads_in': sum(r['stats']['total_reads'] for r in done),
        'reads_aligned': sum(r['stats']['aligned_reads'] for r in done),
        'commands': logged_commands(Path(first['bam_file']).with_name(f"{first['sample']}_alignment.log")),
    }, ['bowtie', 'samtools'], after={'trimming': ['trimming'], 'project': ['data']}.get(input_source, []))


def reference_name(index_prefix: str) -> str:
    """Name of a reference that is not a reference set"""
    chosen = st.session_state.get('selected_reference') or {}
    if chosen.get('path') and str(Path(chosen['path']).with_suffix('')) == str(index_prefix):
        return f"{chosen['name']} ({chosen['source']}, {chosen['sequences']:,} sequences)"
    return f"the reference '{Path(index_prefix).name}'"


def successful_bams(results: Dict) -> list:
    return sorted(r['bam_file'] for r in results.values() if r.get('status') == 'success')


def render_alignment_page():
    """Render the alignment page"""
    st.header("🔗 Alignment")

    st.info("""
    **Bowtie Aligner** - Optimized for small RNA sequences (18-35 nt)

    Bowtie is preferred over Bowtie2 for small RNA because:
    - Designed for short reads (<50 bp)
    - Exact mismatch control with `-v` mode
    - No gap alignment (appropriate for miRNA/siRNA)
    - Faster for very short sequences
    """)

    # Check dependencies
    col1, col2 = st.columns(2)

    with col1:
        bowtie_ok = check_bowtie_installed()
        if bowtie_ok:
            st.success("✅ Bowtie installed")
        else:
            st.error("❌ Bowtie not found")
            diag = ErrorClassifier.classify_tool_error('bowtie')
            with st.expander("Installation instructions"):
                st.markdown(format_error_for_streamlit(diag))

    with col2:
        samtools_ok = check_samtools_installed()
        if samtools_ok:
            st.success("✅ Samtools installed")
        else:
            st.error("❌ Samtools not found")
            diag = ErrorClassifier.classify_tool_error('samtools')
            with st.expander("Installation instructions"):
                st.markdown(format_error_for_streamlit(diag))

    if not (bowtie_ok and samtools_ok):
        st.warning("Please install the required tools to use the alignment module.")
        st.code("""
# Install with conda (recommended)
conda install -c bioconda bowtie samtools

# Or with apt (Ubuntu/Debian)
sudo apt-get install bowtie samtools

# Or with Homebrew (macOS)
brew install bowtie samtools
        """)
        return

    tab1, tab2, tab3 = st.tabs(["📁 Setup", "▶️ Run Alignment", "📊 Results"])

    with tab1:
        render_alignment_setup()

    with tab2:
        render_run_alignment()

    with tab3:
        render_alignment_results()


def species_index(sets: dict) -> int:
    """Position of the set to preselect: the demo is human"""
    codes = [s.info['code'] for s in sets.values()]
    return codes.index(demo.SPECIES) if demo_reads_loaded() and demo.SPECIES in codes else 0


def render_alignment_setup():
    """Render alignment setup section"""
    st.subheader("Reference Setup")

    # Refresh button to rescan databases
    col_refresh, col_spacer = st.columns([1, 4])
    with col_refresh:
        if st.button("🔄 Refresh", help="Rescan reference directories"):
            from utils.reference_manager import get_reference_manager
            ref_manager = get_reference_manager()
            ref_manager.refresh()
            st.rerun()

    ref_option = st.radio(
        "Reference Source",
        options=["Reference set (recommended)", "Single FASTA", "Use existing index", "Build from FASTA"]
    )

    if ref_option != "Reference set (recommended)":
        st.session_state.reference_set = None
        st.session_state.alignment_pirnas = False

    if ref_option == "Reference set (recommended)":
        sets = {str(s.path): s for s in list_reference_sets(Path(config.paths.reference_dir) / "sets")}
        if not sets:
            st.session_state.reference_set = None
            st.session_state.reference_index = None
            st.warning("No reference set yet. Add a species on the **🗄️ Databases** page.")
        else:
            chosen = st.selectbox("Species", options=list(sets), index=species_index(sets), format_func=lambda p: sets[p].label)
            st.session_state.reference_set = chosen
            st.session_state.reference_index = str(Path(chosen) / "hairpin")
            st.session_state.reference_fasta = str(sets[chosen].mature)
            if sets[chosen].other is None:
                st.warning("This set has no other RNAs, so tRNA or rRNA fragments that resemble miRNAs are not removed.")
            st.session_state.alignment_pirnas = pirna_option(sets[chosen], "alignment_pirna_option")
            st.caption("Reads are matched exactly to miRNA hairpins, then exactly to other RNAs, and only then "
                       "with mismatches. Of the settings below, threads, mismatches and max alignments apply.")

    elif ref_option == "Single FASTA":
        # Get reference manager
        from utils.reference_manager import get_reference_manager
        ref_manager = get_reference_manager()
        ref_manager._auto_detect_references()  # Rescan for new files
        references = ref_manager.list_references()

        if not references:
            st.warning("""
            No reference databases found.

            **To add references:**
            1. Go to **🗄️ Databases** in the sidebar
            2. Download from miRBase or RNAcentral
            3. Return here and click 'Refresh'
            """)
            return

        # Show available references with index status
        st.markdown("**Available Reference Databases:**")

        # Create a nice display
        ref_data = []
        for ref in references:
            ref_path = ref_manager.get_reference_path(ref['id'])
            has_index = False
            if ref_path:
                index_prefix = ref_path.with_suffix('')
                has_index = (index_prefix.parent / f"{index_prefix.name}.1.ebwt").exists()

            ref_data.append({
                'id': ref['id'],
                'name': ref.get('name', ref['id']),
                'species': ref.get('species', 'Unknown'),
                'source': ref.get('source', 'Custom'),
                'sequences': ref.get('sequences', 0),
                'has_index': has_index,
                'path': str(ref_path) if ref_path else None
            })

        # Create selectbox with descriptive options
        ref_options = {
            r['id']: f"{'✅' if r['has_index'] else '⚠️'} {r['name']} ({r['species']}, {r['sequences']:,} seqs)"
            for r in ref_data
        }

        selected_id = st.selectbox(
            "Select Reference",
            options=list(ref_options.keys()),
            format_func=lambda x: ref_options[x],
            key="alignment_ref_selector",
            help="✅ = Index ready, ⚠️ = Index needs to be built"
        )

        if selected_id:
            selected_ref = next((r for r in ref_data if r['id'] == selected_id), None)

            if selected_ref:
                # Show details
                with st.expander("📋 Reference Details", expanded=False):
                    col1, col2 = st.columns(2)
                    with col1:
                        st.markdown(f"**Name:** {selected_ref['name']}")
                        st.markdown(f"**Species:** {selected_ref['species']}")
                        st.markdown(f"**Source:** {selected_ref['source']}")
                    with col2:
                        st.markdown(f"**Sequences:** {selected_ref['sequences']:,}")
                        st.markdown(f"**Index Ready:** {'Yes ✅' if selected_ref['has_index'] else 'No ⚠️'}")
                    if selected_ref['path']:
                        st.caption(f"Path: {selected_ref['path']}")

                # Store in session state
                st.session_state.selected_reference = selected_ref
                st.session_state.reference_fasta = selected_ref['path']

                if selected_ref['has_index']:
                    index_prefix = Path(selected_ref['path']).with_suffix('')
                    st.success(f"✅ Ready for alignment! Index exists for {selected_ref['name']}")
                    st.session_state.reference_index = str(index_prefix)
                else:
                    st.warning(f"⚠️ Bowtie index not found. Please build the index first.")

                    if st.button("🔨 Build Bowtie Index", type="primary", key="build_idx_btn"):
                        with st.spinner(f"Building index for {selected_ref['name']}... This may take a while."):
                            ref_path = Path(selected_ref['path'])
                            index_prefix = ref_path.with_suffix('')
                            result = build_bowtie_index(ref_path, index_prefix)

                            if result['status'] == 'success':
                                st.success("✅ Bowtie index built successfully!")
                                st.session_state.reference_index = str(index_prefix)
                                st.rerun()
                            else:
                                st.error(f"Error building index: {result['error']}")

    elif ref_option == "Use existing index":
        index_path = st.text_input(
            "Bowtie Index Prefix",
            placeholder="/path/to/index/reference",
            help="Path to existing Bowtie index (without .ebwt extension)"
        )

        if index_path:
            # Check if index exists (Bowtie uses .ebwt extension)
            if Path(f"{index_path}.1.ebwt").exists():
                st.success("✅ Bowtie index found")
                st.session_state.reference_index = index_path
            elif Path(f"{index_path}.1.ebwtl").exists():
                st.success("✅ Bowtie large index found")
                st.session_state.reference_index = index_path
            else:
                st.error("Index files not found at this location")

    elif ref_option == "Build from FASTA":
        fasta_file = st.file_uploader(
            "Upload Reference FASTA",
            type=['fasta', 'fa', 'fna', 'gz']
        )

        if fasta_file:
            output_name = st.text_input(
                "Index Name",
                value=fasta_file.name.replace('.fasta', '').replace('.fa', '').replace('.gz', '')
            )

            if st.button("🔨 Build Index", type="primary"):
                with st.spinner("Building Bowtie index... This may take a while."):
                    # Save FASTA file
                    temp_dir = Path(tempfile.mkdtemp())
                    fasta_path = temp_dir / fasta_file.name
                    with open(fasta_path, 'wb') as f:
                        f.write(fasta_file.getbuffer())

                    # Build index
                    index_prefix = temp_dir / output_name
                    result = build_bowtie_index(fasta_path, index_prefix)

                    if result['status'] == 'success':
                        st.success("Index built successfully!")
                        st.session_state.reference_index = str(index_prefix)
                    else:
                        st.error(f"Error building index: {result['error']}")

    # Alignment Settings
    st.divider()
    st.subheader("⚙️ Alignment Settings (Bowtie)")

    col1, col2 = st.columns(2)

    with col1:
        threads = st.slider("Threads", 1, 32, config.alignment.threads)

        mismatches = st.selectbox(
            "Mismatches Allowed (-v)",
            options=[0, 1, 2, 3],
            index=1,
            help="Number of mismatches allowed in the entire read. For small RNA, 0-1 is recommended."
        )

        max_alignments = st.slider(
            "Max Alignments (-k)",
            1, 100, config.alignment.max_alignments,
            help="Report up to k alignments per read. A low value hides some copies of large miRNA families."
        )

    with col2:
        best_mode = st.checkbox(
            "Best mode (--best)",
            value=config.alignment.best_mode,
            help="Report alignments in best-to-worst order"
        )

        strata = st.checkbox(
            "Strata mode (--strata)",
            value=config.alignment.strata,
            help="Only report alignments in the best stratum (requires --best)"
        )

        suppress_multi = st.number_input(
            "Suppress if >m alignments (-m)",
            min_value=0, max_value=100, value=0,
            help="Suppress reads with more than m alignments (0=disabled)"
        )

        genome_reference = st.checkbox(
            "Reference is a genome (align to both strands)",
            value=not config.alignment.forward_only,
            help="Leave off for RNA references such as miRBase or RNAcentral, where a "
                 "reverse-strand hit is not expression of that RNA"
        )

    # Save settings
    if st.button("💾 Save Settings"):
        config.alignment.threads = threads
        config.alignment.mismatches = mismatches
        config.alignment.max_alignments = max_alignments
        config.alignment.best_mode = best_mode
        config.alignment.strata = strata
        config.alignment.suppress_multi = suppress_multi
        config.alignment.forward_only = not genome_reference

        st.session_state.alignment_settings = config.alignment
        st.success("Settings saved!")


def render_run_alignment():
    """Render alignment execution section"""
    st.subheader("Run Alignment")

    # Check prerequisites
    if not st.session_state.get('reference_index'):
        st.warning("Please set up a reference index in the Setup tab first.")
        return

    st.success(f"Reference: {st.session_state.reference_index}")

    # Check if trimmed files are available from previous step
    trim_output_files = st.session_state.get('trim_output_files')
    trim_output_dir = st.session_state.get('trim_output_dir')
    trimmed_files_available = trim_output_files and len(trim_output_files) > 0

    # Check if project files (untrimmed) are available
    project_files = st.session_state.get('project_fastq_files', [])
    project_files_available = project_files and len(project_files) > 0

    # Build input source options
    input_options = []
    if trimmed_files_available:
        input_options.append("Use trimmed files")
    if project_files_available:
        input_options.append("Use untrimmed files (from Project)")
    input_options.append("Upload new files")

    if trimmed_files_available:
        st.success(f"✅ {len(trim_output_files)} trimmed files available from Trimming step")
    if project_files_available:
        st.info(f"📁 {len(project_files)} untrimmed files available from Project")

    input_source = st.radio(
        "Input Source",
        options=input_options,
        index=0,
        help="Use trimmed files, untrimmed project files, or upload new FASTQ files"
    )

    if input_source == "Use trimmed files":
        st.info(f"Using trimmed files from: {trim_output_dir or 'trimming output'}")

        # Show file list
        file_info = [{'Filename': Path(f).name, 'Source': 'Trimming Step'} for f in trim_output_files]
        st.dataframe(pd.DataFrame(file_info), width="stretch")

        st.session_state.alignment_input_files = [Path(f) for f in trim_output_files]
        st.session_state.alignment_input_source = 'trimming'

    elif input_source == "Use untrimmed files (from Project)":
        st.warning("⚠️ Using untrimmed files - adapters may affect alignment quality")

        # Show file list
        project_names = st.session_state.get('project_fastq_names', [])
        file_info = [{'Filename': Path(f).name, 'Original': project_names[i] if i < len(project_names) else 'N/A', 'Source': 'Project'}
                     for i, f in enumerate(project_files)]
        st.dataframe(pd.DataFrame(file_info), width="stretch")

        st.session_state.alignment_input_files = [Path(f) for f in project_files]
        st.session_state.alignment_input_source = 'project'

    else:
        st.session_state.alignment_input_source = 'upload'

    # Upload FASTQ files (if not using trimmed)
    uploaded_files = None
    if st.session_state.get('alignment_input_source') == 'upload':
        uploaded_files = st.file_uploader(
            "Upload FASTQ files",
            type=['fastq', 'fq', 'gz'],
            accept_multiple_files=True
        )

    if uploaded_files:
        st.info(f"Selected {len(uploaded_files)} files for alignment")

        # Show file list
        with st.expander("View files"):
            for f in uploaded_files:
                st.text(f.name)

    # Determine if we have files to align
    input_source = st.session_state.get('alignment_input_source')
    has_files = uploaded_files or input_source in ['trimming', 'project']

    # Output directory (always show when we have files)
    if has_files:
        output_dir = st.text_input(
            "Output Directory",
            value="./output/alignment",
            help="Directory to save BAM files",
            key="alignment_output_dir_input"
        )

    if has_files:
        # ── Resume detection: show status if alignment is already running ──
        is_running = st.session_state.get('_alignment_running', False)

        # Show completed-so-far results even while running
        partial_results = st.session_state.get('alignment_results', {})
        if partial_results and is_running:
            n_done = len(partial_results)
            n_ok = sum(1 for r in partial_results.values() if r.get('status') == 'success')
            st.info(f"⏳ Alignment in progress — {n_done} samples done ({n_ok} successful). "
                    f"If interrupted, click **Start Alignment** again to resume from where it left off.")

        col_btn1, col_btn2 = st.columns([1, 1])
        with col_btn1:
            start_btn = st.button("🚀 Start Alignment", type="primary")
        with col_btn2:
            if partial_results:
                reset_btn = st.button("🔄 Reset & Re-align All")
            else:
                reset_btn = False

        if reset_btn:
            st.session_state.alignment_results = {}
            st.session_state.alignment_bam_files = []
            st.session_state.pop('_alignment_running', None)
            st.rerun()

        if start_btn:
            # Create progress tracking
            progress_bar = st.progress(0)
            status_text = st.empty()

            # Get input files based on source
            fastq_files = []

            if input_source == 'trimming':
                fastq_files = st.session_state.get('alignment_input_files', [])
                status_text.text("Using trimmed files from previous step...")
            elif input_source == 'project':
                fastq_files = st.session_state.get('alignment_input_files', [])
                status_text.text("Using untrimmed files from project...")
            else:
                # Save uploaded files temporarily
                temp_dir = Path(tempfile.mkdtemp())
                for uf in uploaded_files:
                    file_path = temp_dir / uf.name
                    with open(file_path, 'wb') as f:
                        f.write(uf.getbuffer())
                    fastq_files.append(file_path)

            if not fastq_files:
                st.error("No input files found!")
                return

            # Run alignment
            output_path = Path(output_dir)
            output_path.mkdir(parents=True, exist_ok=True)

            # ── Load any previously completed results (resume support) ──
            # Results made with another reference or other settings must not be mixed in.
            signature = alignment_signature(
                st.session_state.reference_index, config.alignment, bool(st.session_state.get('alignment_pirnas')))
            results = {}
            if st.session_state.get('alignment_signature') == signature:
                results = dict(st.session_state.get('alignment_results') or {})
            st.session_state.alignment_signature = signature
            set_path = st.session_state.get('reference_set')
            reference_set = load_reference_set(set_path) if set_path else None
            st.session_state.alignment_reference_set = set_path
            st.session_state._alignment_running = True

            total = len(fastq_files)
            skipped = 0

            for i, fastq in enumerate(fastq_files):
                # Extract sample name the same way run_alignment does
                sample_name = sample_name_from_fastq(fastq)

                # ── Skip already-completed samples (resume) ──
                existing = results.get(sample_name)
                reads = reads_identity(fastq, input_source == 'upload')
                if existing and existing.get('status') == 'success' and existing.get('reads') == reads:
                    bam_path = existing.get('bam_file')
                    if bam_path and Path(bam_path).exists():
                        skipped += 1
                        progress_bar.progress((i + 1) / total)
                        status_text.text(f"Skipping {sample_name} (already done) ({i+1}/{total})")
                        continue

                progress_bar.progress(i / total)
                status_text.text(f"Aligning {Path(fastq).name}... ({i+1}/{total})")

                try:
                    if reference_set:
                        result = align_to_set(
                            fastq, reference_set, output_path, bool(st.session_state.get('alignment_pirnas')))
                    else:
                        result = run_alignment(
                            fastq,
                            Path(st.session_state.reference_index),
                            output_path
                        )
                    results[result['sample']] = {**result, 'reads': reads}
                except Exception as e:
                    results[sample_name] = {
                        'sample': sample_name,
                        'status': 'error',
                        'bam_file': None,
                        'stats': None,
                        'error': str(e)
                    }

                # ── Save incrementally after every sample ──
                # This ensures completed work is never lost if the page reruns
                st.session_state.alignment_results = dict(results)
                st.session_state.alignment_bam_files = successful_bams(results)
                st.session_state.alignment_output_dir = str(output_path)

            progress_bar.progress(1.0)
            st.session_state._alignment_running = False

            st.session_state.alignment_results = results
            st.session_state.alignment_bam_files = successful_bams(results)
            st.session_state.alignment_output_dir = str(output_path)

            record_alignment(results, reference_set, input_source)

            # Show summary
            n_success = sum(1 for r in results.values() if r.get('status') == 'success')
            n_failed = sum(1 for r in results.values() if r.get('status') == 'error')

            summary_parts = [f"{n_success} successful"]
            if n_failed:
                summary_parts.append(f"{n_failed} failed")
            if skipped:
                summary_parts.append(f"{skipped} resumed from previous run")

            if n_failed == 0:
                st.success(f"✅ Alignment complete! {', '.join(summary_parts)}")
            else:
                st.warning(f"Alignment finished: {', '.join(summary_parts)}")

            st.balloons()


def render_alignment_results():
    """Render alignment results section"""
    st.subheader("Alignment Results")

    if not st.session_state.get('alignment_results'):
        st.info("No alignment results yet. Run alignment in the 'Run Alignment' tab.")
        return

    results = st.session_state.alignment_results

    # Summary table
    summary_data = []
    for sample, result in results.items():
        if result['status'] == 'success' and result['stats']:
            stats = result['stats']
            summary_data.append({
                'Sample': sample,
                'Total Reads': stats['total_reads'],
                'Aligned': stats['aligned_reads'],
                'Not Aligned': stats['not_aligned'],
                'Suppressed (-m)': stats.get('suppressed', 0),
                'Alignment Rate': f"{stats['alignment_rate']:.1f}%",
                'Status': '✅'
            })
        else:
            summary_data.append({
                'Sample': sample,
                'Total Reads': 'N/A',
                'Aligned': 'N/A',
                'Not Aligned': 'N/A',
                'Suppressed (-m)': 'N/A',
                'Alignment Rate': 'N/A',
                'Status': '❌'
            })

    summary_df = pd.DataFrame(summary_data)
    st.dataframe(summary_df, width="stretch")

    # Check for low alignment rates and show diagnostic info
    low_alignment = [r for r in results.values()
                     if r['status'] == 'success' and r['stats'] and r['stats']['alignment_rate'] < 10]

    if low_alignment:
        with st.expander("⚠️ Low Alignment Rate - Troubleshooting", expanded=True):
            st.warning("One or more samples have very low alignment rates (<10%). Common causes:")

            st.markdown("""
            **1. Wrong Reference Database**
            - Check that your reference matches your organism
            - Verify the reference index was built correctly
            - Current reference: `{}`

            **2. Adapters Not Trimmed**
            - Raw reads contain adapter sequences that prevent alignment
            - Go to Trimming module and verify trimming was successful
            - Check that the correct adapter preset was selected

            **3. Organism Mismatch**
            - Your reads may be from a different organism than the reference
            - Try using a broader reference (e.g., RNAcentral instead of miRBase)

            **4. Reference Too Restrictive**
            - miRBase only contains known miRNAs
            - Try using custom reference or RNAcentral for broader coverage

            **5. Alignment Parameters Too Strict**
            - Try increasing allowed mismatches (currently: {})
            - Disable the -m suppression parameter
            """.format(
                st.session_state.get('reference_index', 'Not set'),
                config.alignment.mismatches
            ))

            # Show a few sample reads for debugging
            st.markdown("**Diagnostic: Check a sample read from your FASTQ**")
            st.info("Compare your read sequences with your reference to verify they should match.")

    # Visualization
    successful = [r for r in results.values() if r['status'] == 'success' and r['stats']]

    if successful:
        import plotly.express as px

        # Alignment rate bar chart
        rates_df = pd.DataFrame([
            {'Sample': r['sample'], 'Alignment Rate': r['stats']['alignment_rate']}
            for r in successful
        ])

        fig = px.bar(
            rates_df,
            x='Sample',
            y='Alignment Rate',
            title='Alignment Rates by Sample',
            color='Alignment Rate',
            color_continuous_scale='RdYlGn'
        )
        fig.update_layout(xaxis_tickangle=-45)
        st.plotly_chart(fig, width="stretch")

        # Stacked bar for read distribution
        dist_data = []
        for r in successful:
            stats = r['stats']
            dist_data.append({
                'Sample': r['sample'],
                'Category': 'Aligned',
                'Reads': stats['aligned_reads']
            })
            dist_data.append({
                'Sample': r['sample'],
                'Category': 'Not Aligned',
                'Reads': stats['not_aligned']
            })
            if stats.get('suppressed', 0) > 0:
                dist_data.append({
                    'Sample': r['sample'],
                    'Category': 'Suppressed',
                    'Reads': stats['suppressed']
                })

        dist_df = pd.DataFrame(dist_data)

        fig2 = px.bar(
            dist_df,
            x='Sample',
            y='Reads',
            color='Category',
            title='Read Distribution by Sample',
            barmode='stack'
        )
        fig2.update_layout(xaxis_tickangle=-45)
        st.plotly_chart(fig2, width="stretch")

    # Download results
    st.divider()
    csv = summary_df.to_csv(index=False)
    st.download_button(
        "📥 Download Alignment Summary",
        csv,
        "alignment_summary.csv",
        "text/csv"
    )
