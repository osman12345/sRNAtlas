"""
miRNA Target Prediction Module for sRNAtlas
TargetScan predictions, or a search in 3' UTRs given by the user
"""
import streamlit as st
import pandas as pd

import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).parent.parent))

from modules import methods_log
from modules.mirna_lookup import choose_significant, sequences_of, targetscan_table
from modules.small_rna_module import only_mirnas
from srnatlas.core import targets
from srnatlas.core.mirnas import species_code
from srnatlas.core.reference_sets import supported_species

PSRNATARGET = "https://www.zhaolab.org/psRNATarget/"
TARGETSCAN, SEED_SITES, MIRANDA, PLANTS = (
    "TargetScan (human, mouse, zebrafish)", "Seed sites in your own 3' UTRs",
    "miRanda in your own 3' UTRs", "Plants: psRNATarget website")


def render_target_prediction_page():
    """Render the miRNA target prediction page"""
    st.header("🎯 miRNA Target Prediction")
    st.markdown("""
    - **TargetScan**: published predictions for human, mouse and zebrafish. Nothing to upload.
    - **Your own 3' UTRs**: search for seed sites, or run miRanda. For other animals.
    - **Plants**: use the psRNATarget website with the sequences prepared here.
    """)

    tab1, tab2, tab3 = st.tabs(["📁 Input", "🔮 Predict", "📊 Results"])
    with tab1:
        render_target_input()
    with tab2:
        render_target_prediction()
    with tab3:
        render_target_results()


def parse_mirnas(text: str) -> dict:
    """miRNAs from FASTA, or from lines with a name and a sequence"""
    if text.lstrip().startswith('>'):
        found = targets.read_fasta_text(text)
    else:
        rows = [line.replace(',', '\t').split('\t') for line in text.splitlines()]
        found = {row[0].strip(): row[1].strip() for row in rows if len(row) >= 2}
    found = {name: seq.upper().replace('T', 'U') for name, seq in found.items()}
    return {name: seq for name, seq in found.items() if len(seq) >= 8 and set(seq) <= set('ACGUN')}


def render_target_input():
    """Choose the miRNAs. Their sequences are looked up when they come from the DE results"""
    st.subheader("miRNA Input")
    source = st.radio("miRNA Source", options=["From DE Results", "Upload miRNA List", "Manual Entry"])

    mirnas = {}
    st.session_state.mirna_selection = None
    if source == "From DE Results":
        if st.session_state.get('de_results') is None:
            st.warning("No DE results available. Run DE analysis first.")
        elif only_mirnas("Target prediction"):
            names = choose_significant()
            mirnas = sequences_of(names)
            missing = [n for n in names if n not in mirnas]
            if missing:
                st.warning(f"No sequence is known for {len(missing)} of {len(names)}: {', '.join(missing[:5])}"
                           f"{' ...' if len(missing) > 5 else ''}. Give them under *Manual Entry*.")
    elif source == "Upload miRNA List":
        uploaded = st.file_uploader("miRNA sequences: FASTA, or a name and a sequence per line",
                                    type=['fasta', 'fa', 'txt', 'csv', 'tsv'])
        if uploaded:
            mirnas = parse_mirnas(uploaded.getvalue().decode('utf-8'))
    else:
        mirnas = parse_mirnas(st.text_area(
            "Enter miRNA sequences (FASTA format)", height=200,
            placeholder=">hsa-miR-210-3p\nCUGUGCGUGUGACAGCGGCUGA"))

    st.session_state.target_mirna_seqs = mirnas
    st.session_state.target_selection = st.session_state.mirna_selection
    if mirnas:
        st.success(f"{len(mirnas)} miRNAs with sequences")
        with st.expander("View miRNAs"):
            st.dataframe(pd.DataFrame({'miRNA': list(mirnas), 'Sequence': list(mirnas.values())}), hide_index=True)


def render_target_prediction():
    """Choose a method and run it"""
    st.subheader("Run Target Prediction")
    mirnas = st.session_state.get('target_mirna_seqs')
    if not mirnas:
        st.warning("Please choose miRNAs in the Input tab first.")
        return
    code = species_code(mirnas)

    method = st.radio("Prediction Method", options=[TARGETSCAN, SEED_SITES, MIRANDA, PLANTS])

    if method == PLANTS:
        fasta = "".join(f">{n}\n{s.replace('T', 'U')}\n" for n, s in mirnas.items())
        st.markdown(f"Plant miRNAs pair with their targets almost completely, which needs another method. "
                    f"Download the sequences and submit them at [psRNATarget]({PSRNATARGET}).")
        st.download_button("📥 Download miRNA sequences", fasta, "mirnas.fa", "text/plain")
        return

    if method == TARGETSCAN:
        species = supported_species()
        codes = list(targets.TARGETSCAN)
        code = st.selectbox("Species", codes, index=codes.index(code) if code in codes else 0,
                            format_func=lambda c: f"{species[c]['name']} ({species[c]['common_name']})")
        table = targetscan_table(code)
        if table is None:
            return
        max_score = st.slider(
            "Maximum score", -1.0, 0.0, -0.2, 0.05,
            help="TargetScan's predicted repression. More negative is stronger. "
                 "TargetScan recommends no single cutoff.")
        if st.button("🔮 Predict Targets", type="primary", width="stretch"):
            store_results(targets.targetscan_targets(mirnas, table, max_score), mirnas, code, {
                'method': 'targetscan', 'label': targets.TARGETSCAN[code].label,
                'score': targets.TARGETSCAN[code].score, 'max_score': max_score})
            covered = set(table['seed'].unique())
            without = [n for n, s in mirnas.items() if targets.seed_of(s) not in covered]
            if without:
                st.info(f"TargetScan has no predictions for {len(without)} of {len(mirnas)} miRNAs, "
                        f"mostly poorly conserved ones: {', '.join(without[:5])}{' ...' if len(without) > 5 else ''}")
        return

    if method == MIRANDA:
        version = targets.miranda_version()
        if version is None:
            st.warning("miRanda is not installed. Install it with `conda install -c bioconda miranda`.")
            return
        st.caption(f"miRanda {version}")
    uploaded = st.file_uploader("3' UTR sequences (FASTA)", type=['fasta', 'fa', 'txt'])
    if method == MIRANDA:
        min_score = st.slider("Min Score", 100.0, 200.0, 140.0, 5.0, help="Higher is stricter")
        max_energy = st.slider("Max Energy (kcal/mol)", -50.0, 0.0, -20.0, 1.0,
                               help="More negative means stronger binding")
        strict = st.checkbox("Strict Seed Pairing", help="Require strict complementarity in the seed")
    if not uploaded:
        st.info("Upload the 3' UTRs to search.")
        return
    if st.button("🔮 Predict Targets", type="primary", width="stretch"):
        utrs = targets.read_fasta_text(uploaded.getvalue().decode('utf-8'))
        if not utrs:
            st.error("The file has no FASTA sequences.")
            return
        with st.spinner(f"Searching {len(utrs)} sequences..."):
            try:
                found = (targets.seed_sites(mirnas, utrs) if method == SEED_SITES
                         else targets.run_miranda(mirnas, utrs, min_score, max_energy, strict))
            except (RuntimeError, OSError, targets.subprocess.TimeoutExpired) as error:
                st.error(str(error))
                return
        settings = {'method': 'seed', 'sequences': len(utrs)}
        if method == MIRANDA:
            settings.update(method='miranda', min_score=min_score, max_energy=max_energy, strict=strict)
        store_results(found, mirnas, None, settings, {'miRanda': version} if method == MIRANDA else None)


def store_results(found: pd.DataFrame, mirnas: dict, targetscan_code, settings: dict, versions=None) -> None:
    """Keep the targets, and the TargetScan species they come from, for the next pages"""
    st.session_state.target_results = found
    st.session_state.target_results_species = targetscan_code
    selection = st.session_state.get('target_selection')
    methods_log.record('targets', {
        **settings, 'mirnas': len(mirnas), 'targets': int(found['Target'].nunique()), 'selection': selection,
    }, ['pandas'], after=['de'] if selection else [], versions=versions)
    if found.empty:
        st.warning("No targets found with these settings.")
    else:
        st.success(f"Found {found['Target'].nunique():,} target genes for "
                   f"{found['miRNA'].nunique()} of {len(mirnas)} miRNAs. See the Results tab.")


def render_target_results():
    """Render target prediction results"""
    st.subheader("Target Prediction Results")

    results = st.session_state.get('target_results')

    if results is None:
        st.info("No results yet. Run target prediction first.")
        return

    if isinstance(results, pd.DataFrame) and len(results) == 0:
        st.warning("No targets found with current parameters.")
        return

    # Summary
    col1, col2, col3 = st.columns(3)

    with col1:
        st.metric("Total Predictions", len(results))

    with col2:
        n_mirnas = results['miRNA'].nunique() if 'miRNA' in results.columns else results.iloc[:, 0].nunique()
        st.metric("miRNAs with Targets", n_mirnas)

    with col3:
        target_col = 'Target' if 'Target' in results.columns else results.columns[1]
        n_targets = results[target_col].nunique()
        st.metric("Unique Targets", n_targets)

    # Filter options
    st.subheader("Filter Results")

    col1, _ = st.columns(2)

    with col1:
        if 'miRNA' in results.columns:
            mirnas = ['All'] + sorted(results['miRNA'].unique().tolist())
            selected_mirna = st.selectbox("Filter by miRNA", mirnas)
        else:
            selected_mirna = 'All'

    # Apply filters
    filtered = results.copy()

    if selected_mirna != 'All' and 'miRNA' in filtered.columns:
        filtered = filtered[filtered['miRNA'] == selected_mirna]

    st.info(f"Showing {len(filtered)} predictions after filtering")

    # Results table
    st.dataframe(filtered, width="stretch", height=400)

    # Visualization
    st.subheader("Visualization")

    import plotly.express as px

    col1, col2 = st.columns(2)

    with col1:
        # Targets per miRNA
        if 'miRNA' in filtered.columns:
            targets_per_mirna = filtered['miRNA'].value_counts().head(20)

            fig = px.bar(
                x=targets_per_mirna.values,
                y=targets_per_mirna.index,
                orientation='h',
                title="Top 20 miRNAs by Number of Targets",
                labels={'x': 'Number of Targets', 'y': 'miRNA'}
            )
            fig.update_layout(yaxis={'categoryorder': 'total ascending'})
            st.plotly_chart(fig, width="stretch")

    with col2:
        # Score distribution
        if 'Score' in filtered.columns:
            fig = px.histogram(filtered, x='Score', nbins=30, title="Score Distribution")
            st.plotly_chart(fig, width="stretch")

    # Download
    st.divider()

    col1, col2 = st.columns(2)

    with col1:
        csv = filtered.to_csv(index=False)
        st.download_button(
            "📥 Download Results (CSV)",
            csv,
            "target_predictions.csv",
            "text/csv"
        )

    with col2:
        # Get unique targets for enrichment
        target_col = 'Target' if 'Target' in filtered.columns else filtered.columns[1]
        unique_targets = filtered[target_col].astype(str).unique().tolist()

        targets_text = '\n'.join(unique_targets)
        st.download_button(
            "📥 Download Target List",
            targets_text,
            "target_genes.txt",
            "text/plain"
        )

    st.info("Next: the **GO/Pathway** page uses these targets directly.")
