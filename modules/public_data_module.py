"""
Import of raw reads from public repositories, by accession
"""
import hashlib
import shutil
import tempfile
import time
from pathlib import Path

import pandas as pd
import streamlit as st

from config import config
from modules import methods_log
from srnatlas.core import public_data
from srnatlas.core.conditions import NAMES, describes_experiment, suggest_conditions

READS = {"All reads": None, "First 1 million reads": 1_000_000, "First 5 million reads": 5_000_000}
NO_CONDITIONS = "No conditions"
SPARE = 2e9  # bytes to leave free on the disk


def size_text(size: float) -> str:
    return f"{size / 1e9:.1f} GB" if size >= 1e9 else f"{size / 1e6:.0f} MB"


def find(text: str) -> None:
    st.session_state.public_samples = None
    try:
        with st.spinner("Searching the European Nucleotide Archive..."):
            st.session_state.public_samples = public_data.find_samples(text)
    except (ValueError, LookupError, RuntimeError) as error:
        st.error(str(error))


def preselected(table: pd.DataFrame) -> pd.Series:
    """Small RNA libraries when the study says which ones they are, otherwise all"""
    available = table['bytes'] > 0
    small = available & table['strategy'].isin(public_data.SMALL_RNA)
    return small if small.any() else available


def detected_conditions(table: pd.DataFrame, selected: pd.Series) -> tuple:
    """Condition of every sample from the metadata or the names, and where it comes from"""
    rows = table[selected]
    suggestions = suggest_conditions(list(rows['title']), [a or {} for a in rows['attributes']])
    options = [*suggestions, NO_CONDITIONS]
    default = 0 if describes_experiment(options[0]) else len(options) - 1
    source = st.selectbox(
        "Conditions from", options, index=default, key=f"public_conditions_{table_key(table)}",
        format_func=lambda s: s if s in (NAMES, NO_CONDITIONS) else f"Study metadata: {s}",
        help="The condition is the group of a sample in the differential expression analysis")
    if rows['attributes'].isna().any():
        st.caption("The metadata of some samples could not be read. Search again to retry.")
    if source == NO_CONDITIONS:
        st.caption("No conditions are filled in. You can type them in the table."
                   if suggestions else "No groups were found in the metadata or sample names. "
                                       "You can type the conditions in the table.")
    else:
        st.caption("The conditions were detected automatically. Check them, and correct them in the table if needed.")
    return pd.Series(suggestions.get(source, ""), index=rows.index).reindex(table.index, fill_value=""), source


def table_key(table: pd.DataFrame) -> str:
    return hashlib.sha1(" ".join(table['experiment']).encode()).hexdigest()[:12]


def choose_samples(table: pd.DataFrame) -> pd.DataFrame:
    """Rows of the samples to import, with the names and conditions the user gave them"""
    selected = preselected(table)
    conditions, source = detected_conditions(table, selected)
    shown = pd.DataFrame({
        'Import': selected, 'Sample': table['sample'], 'Condition': conditions, 'Title': table['title'],
        'Organism': table['organism'], 'Library': table['strategy'],
        'Reads (M)': (table['reads'] / 1e6).round(1), 'Read length': table['read_length'],
        'Size (MB)': (table['bytes'] / 1e6).round(), 'Accession': table['experiment'],
    })
    edited = st.data_editor(
        shown, hide_index=True, width="stretch", key=f"public_editor_{table_key(table)}_{source}",
        disabled=[c for c in shown if c not in ('Import', 'Sample', 'Condition')],
        column_config={
            'Sample': st.column_config.TextColumn(help="Name used in the analysis. You can change it."),
            'Condition': st.column_config.TextColumn(
                help="Group for the differential expression analysis, for example control. You can change it."),
            'Read length': st.column_config.NumberColumn(help="Mean length in the archive"),
        })
    chosen = table.assign(sample=edited['Sample'].fillna("").map(public_data.clean_name),
                          condition=edited['Condition'].fillna("").astype(str).str.strip())
    return chosen[edited['Import'].astype(bool)]


def problem_with(chosen: pd.DataFrame, needed: float, folder: Path) -> str:
    """Why the chosen samples cannot be imported, or an empty string"""
    if chosen.empty:
        return "Select at least one sample."
    if not chosen['bytes'].all():
        return f"The archive has no FASTQ files for {', '.join(chosen.loc[chosen['bytes'] == 0, 'sample'])}."
    if (chosen['sample'] == "").any() or chosen['sample'].str.lower().duplicated().any():
        return "Every sample needs its own name."
    if 0 < (chosen['condition'] != "").sum() < len(chosen):
        return "Give a condition for every selected sample, or for none."
    free = shutil.disk_usage(folder).free
    if needed + SPARE > free:
        return f"Not enough disk space: {size_text(needed)} needed, {size_text(free)} free."
    return ""


def show_warnings(chosen: pd.DataFrame) -> None:
    other = chosen[~chosen['strategy'].isin((*public_data.SMALL_RNA, 'RNA-Seq', 'ssRNA-seq', 'OTHER'))]
    if len(other):
        st.warning(f"Not small RNA libraries: {', '.join(other['sample'][:5])} ({', '.join(other['strategy'].unique())}).")
    if chosen['strategy'].isin(('RNA-Seq', 'ssRNA-seq', 'OTHER')).any():
        st.info("The archive does not say that all these libraries are small RNA. Check this in the study "
                "description, because ordinary RNA-seq cannot be analyzed here.")
    if (chosen['platform'] == 'ABI_SOLID').any():
        st.warning("SOLiD reads are in colour space, which sRNAtlas cannot analyze.")
    sizes = chosen.loc[chosen['condition'] != "", 'condition'].value_counts()
    if (sizes == 1).any():
        st.warning(f"Only one sample in: {', '.join(sizes.index[sizes == 1][:5])}. "
                   "Differential expression needs at least two samples per condition, preferably three or more.")
    if chosen['paired'].any():
        st.info("For paired-end libraries, only read 1 is imported. It contains the small RNA.")


def import_samples(chosen: pd.DataFrame, reads, needed: int) -> None:
    """Download the samples and make them the files of the project"""
    imports = Path(config.paths.output_dir) / "imports"
    folder = st.session_state.get('public_import_dir')
    if folder is None or not Path(folder).is_dir():
        folder = Path(tempfile.mkdtemp(dir=imports))
        st.session_state.public_import_dir = folder

    bar = st.progress(0.0)
    done, began = 0, time.monotonic()
    paths = []
    for number, row in enumerate(chosen.itertuples(), 1):
        def received(size, text=f"Downloading {row.sample} ({number} of {len(chosen)})"):
            nonlocal done
            done += size
            if done > 2e7:  # enough to judge the speed
                minutes = max(needed - done, 0) * (time.monotonic() - began) / done / 60
                text += f", about {minutes:.0f} min left" if minutes >= 1 else ", less than 1 min left"
            bar.progress(min(done / max(needed, 1), 1.0), text=text)

        received(0)
        paths.append(public_data.download_sample(row.files, row.sample, folder, reads, received))

    # Samples of an earlier import are no longer part of the project.
    for old in set(folder.iterdir()) - {p.parent for p in paths}:
        shutil.rmtree(old, ignore_errors=True)

    st.session_state.project_fastq_files = paths
    st.session_state.project_fastq_names = [p.name for p in paths]
    st.session_state.project_fastq_dir = folder
    st.session_state.sample_metadata = (
        chosen[['sample', 'condition']].reset_index(drop=True) if chosen['condition'].all() else None)
    organisms = chosen['organism'].unique()
    st.session_state.organism = organisms[0] if len(organisms) == 1 else None
    methods_log.record('data', {
        'source': 'repository', 'studies': list(dict.fromkeys(chosen['study'])), 'organism': ", ".join(organisms),
        'reads_per_sample': reads, 'paired': bool(chosen['paired'].any()),
        'samples': {row.sample: " + ".join(f['run'] for f in row.files) for row in chosen.itertuples()}})


def render_public_import() -> None:
    st.markdown(
        "Enter the accession of a study, given in most papers under *Data availability*. "
        "GEO (`GSE`, `GSM`), SRA, ENA and DDBJ (`PRJNA`, `SRP`, `SRX`, `SRR`, ...) and "
        "ArrayExpress (`E-MTAB`) all work.")
    with st.form("public_search", border=False):
        text = st.text_input("Accession", placeholder="GSE47602", key="public_accession",
                             help="Several accessions can be separated by spaces or commas")
        if st.form_submit_button("🔍 Find samples"):
            find(text)

    table = st.session_state.get('public_samples')
    if table is None:
        return

    for study, title in table.drop_duplicates('study')[['study', 'study_title']].itertuples(index=False):
        st.markdown(f"[{study}](https://www.ebi.ac.uk/ena/browser/view/{study})")
        st.text(title)
    chosen = choose_samples(table)
    show_warnings(chosen)

    label = st.selectbox("Reads per sample", list(READS), key="public_reads",
                         help="The first reads are enough to try the analysis. Use all reads for results.")
    reads = READS[label]
    needed = sum(public_data.download_size(files, reads) for files in chosen['files'])
    imports = Path(config.paths.output_dir) / "imports"
    imports.mkdir(parents=True, exist_ok=True)
    problem = problem_with(chosen, needed, imports)
    if problem:
        st.error(problem)
    else:
        st.markdown(f"**{len(chosen)} samples, about {size_text(needed)} to download.** "
                    "The speed depends on the archive, and large studies can take hours. "
                    "Stay on this page until the import is finished.")
    if st.session_state.get('project_fastq_files') or st.session_state.get('sample_metadata') is not None:
        st.warning("The import replaces the files and sample table of the current project.")

    if st.button("📥 Import samples", type="primary", disabled=bool(problem), key="public_import_btn"):
        try:
            import_samples(chosen, reads, needed)
        except (RuntimeError, OSError) as error:
            st.error(f"The import stopped. {error} Samples that were finished are kept, so you can start it again.")
        else:
            st.rerun()
