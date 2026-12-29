"""
Demo data for sRNAtlas: load the reads, and compare the result with the publication
"""
from pathlib import Path

import plotly.graph_objects as go
import streamlit as st

from config import config
from modules import methods_log
from srnatlas.core import demo
from srnatlas.core.reference_sets import list_reference_sets

ENOUGH_READS = 100
BLUE = "#1E88E5"  # the colour of the app


def demo_directory() -> Path:
    return Path(config.paths.reference_dir).parent / "demo" / "GSE47602"


def demo_reads_loaded() -> bool:
    names = st.session_state.get('project_fastq_names') or []
    return demo.is_demo(name.removesuffix('.fastq.gz') for name in names)


def load_demo(progress=None) -> None:
    """Put the demo reads and their sample table into the session"""
    paths = demo.download_demo(demo_directory(), progress)
    st.session_state.project_name = "Demo: MCF-7 hypoxia"
    st.session_state.organism = "Homo sapiens"
    st.session_state.project_fastq_files = list(paths.values())
    st.session_state.project_fastq_names = [p.name for p in paths.values()]
    # The files are shared by all users. "Clear Project Files" deletes this directory.
    st.session_state.project_fastq_dir = None
    st.session_state.sample_metadata = demo.demo_metadata()
    methods_log.record('data', {
        'source': 'demo', 'studies': ['GSE47602'], 'organism': "Homo sapiens", 'reads_per_sample': demo.READS,
        'samples': {sample: run for sample, (run, _) in demo.RUNS.items()}})


def render_demo_loader() -> None:
    st.subheader("🎯 Try the demo")
    st.markdown(
        f"Human MCF-7 cells in normal oxygen and after 48 hours of hypoxia, two samples each. "
        f"The result can be compared with the publication: [{demo.PAPER}]({demo.PAPER_URL}). "
        f"Data: [GSE47602]({demo.GEO_URL}), first million reads of each sample.")

    if not demo_reads_loaded():
        if st.button("📦 Load demo", type="primary"):
            bar = st.progress(0.0)
            try:
                load_demo(lambda value, text: bar.progress(value, text=text))
            except (RuntimeError, OSError, EOFError) as error:
                bar.empty()
                st.error(f"The demo could not be loaded. {error}")
            else:
                st.rerun()
        if st.session_state.get('project_fastq_files') or st.session_state.get('sample_metadata') is not None:
            st.warning("Loading the demo replaces the files and sample table of the current project.")
        st.caption("The first time, about 125 MB is downloaded from the European Nucleotide Archive.")
        return

    st.success("Demo loaded: 4 samples")
    sets = list_reference_sets(Path(config.paths.reference_dir) / "sets")
    if not any(s.info['code'] == demo.SPECIES for s in sets):
        st.warning("The demo needs the human reference set. Add it on the **Databases** page.")
    st.markdown("""
    1. **Trimming**: in *Settings*, click *Run Trimming*. The adapter is already selected.
    2. **Alignment**: keep the human reference set and click *Start Alignment*
    3. **Counting**: generate the count matrix
    4. **DE Analysis**: run the analysis, then open *Demo vs paper*
    """)


def comparison_figure(table) -> go.Figure:
    """Published against measured log2 fold change"""
    figure = go.Figure()
    limit = 1.1 * table[['paper_log2', 'log2FoldChange']].abs().max().max()
    figure.add_shape(type='line', x0=-limit, y0=-limit, x1=limit, y1=limit,
                     line=dict(color='#B0B0B0', width=1), layer='below')
    enough = table['reads'] >= ENOUGH_READS
    for rows, name, marker in (
        (table[enough], f"{ENOUGH_READS} reads or more", dict(color=BLUE, size=10, line=dict(color='white', width=2))),
        (table[~enough], f"Fewer than {ENOUGH_READS} reads",
         dict(color=BLUE, size=9, symbol='circle-open', line=dict(width=1.5))),
    ):
        figure.add_trace(go.Scatter(
            x=rows['paper_log2'], y=rows['log2FoldChange'], mode='markers', name=name, marker=marker,
            text=rows['mirna'], customdata=rows['reads'],
            hovertemplate='<b>%{text}</b><br>Paper: %{x:.2f}<br>sRNAtlas: %{y:.2f}'
                          '<br>Reads: %{customdata:.0f}<extra></extra>'))
    known = table[table['mirna'] == 'hsa-miR-210-3p'].dropna(subset=['log2FoldChange'])
    for row in known.itertuples():
        figure.add_annotation(x=row.paper_log2, y=row.log2FoldChange, text='miR-210-3p', showarrow=False,
                              xanchor='left', xshift=10, font=dict(color='#262730'))
    axis = dict(range=[-limit, limit], gridcolor='#EEEEEE', zerolinecolor='#CCCCCC')
    figure.update_layout(
        xaxis=dict(title='Paper, log2 fold change', **axis),
        yaxis=dict(title='sRNAtlas, log2 fold change', **axis),
        plot_bgcolor='white', height=520, margin=dict(l=70, r=20, t=40, b=60),
        legend=dict(orientation='h', y=1.02, yanchor='bottom', x=0))
    return figure


def render_paper_comparison() -> None:
    """Demo result next to the published one"""
    counts = st.session_state.get('count_matrix')
    results = (st.session_state.get('de_results') or {}).get('results', {})
    result = results.get(f"{demo.TEST_LEVEL}_vs_{demo.REFERENCE_LEVEL}")
    if counts is None or not demo.is_demo(counts.columns):
        st.info("This tab compares the demo data with its publication. Load the demo in **Setup** or on the Home page.")
        return
    if result is None:
        st.info(f"Run the analysis with **{demo.TEST_LEVEL}** against **{demo.REFERENCE_LEVEL}** first.")
        return

    table = demo.compare_with_paper(result, counts)
    tested = table.dropna(subset=['log2FoldChange'])
    enough = tested[tested['reads'] >= ENOUGH_READS]
    st.markdown(f"All {len(table)} miRNAs that [{demo.PAPER}]({demo.PAPER_URL}) reports as changed after 48 hours.")
    columns = st.columns(3)
    columns[0].metric("Tested here", f"{len(tested)} of {len(table)}")
    columns[1].metric("Same direction", f"{int(tested['same_direction'].sum())} of {len(tested)}")
    columns[2].metric(f"Same direction, {ENOUGH_READS}+ reads",
                      f"{int(enough['same_direction'].sum())} of {len(enough)}")
    st.plotly_chart(comparison_figure(tested), width="stretch")
    st.caption("On the grey line, both fold changes are equal. The demo has about 3% of the reads used in the paper, "
               "so miRNAs with few reads vary more and are often not significant.")
    shown = table.drop(columns='same_direction').rename(columns={
        'mirna': 'miRNA', 'paper_name': 'Name in paper', 'paper_log2': 'Paper log2 FC',
        'adjusted_p': 'Paper adj. p', 'qpcr': 'qPCR in paper', 'reads': 'Reads',
        'log2FoldChange': 'sRNAtlas log2 FC', 'padj': 'sRNAtlas adj. p'})
    st.dataframe(shown, hide_index=True, width="stretch")
