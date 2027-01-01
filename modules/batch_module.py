"""
Batch page: the whole analysis of many samples, in the background
"""
import gzip
import importlib.util
import io
import os
import re
import zipfile
from datetime import datetime
from pathlib import Path
from typing import Dict, List, Optional

import pandas as pd
import streamlit as st

from config import config
from modules import methods_log, small_rna_module
from modules.alignment_module import pirna_option, species_index
from modules.de_module import index_by_sample
from modules.demo_module import demo_reads_loaded
from modules.new_mirna_module import new_mirna_option
from modules.trimming_module import ADAPTER_PRESETS, show_umi_warnings, umi_settings
from srnatlas import jobs
from srnatlas.core import demo, umis
from srnatlas.core.conditions import from_names
from srnatlas.core.public_data import clean_name
from srnatlas.core.reference_sets import list_reference_sets
from srnatlas.results import load_results, methods_log as log_of_run
from utils.file_handlers import validate_safe_path

READS = ('.fastq.gz', '.fq.gz', '.fastq', '.fq')
PROJECT, FOLDER = "Files of this project", "Folder on the sRNAtlas computer"
LOOK_AGAIN = 3  # seconds
# The workflow removes 3' adapters only
KITS = {name: p for name, p in ADAPTER_PRESETS.items() if p['3_adapter'] is not None and not p['5_adapter']}
CONTROL = re.compile(r"control|ctrl|untreated|normal|normoxia|wild|^wt$|mock|vehicle|healthy|dmso|^0", re.IGNORECASE)
LABELS = {
    jobs.QUEUED: "⏳ Waiting", jobs.RUNNING: "🔄 Running", jobs.COMPLETED: "✅ Finished", jobs.FAILED: "❌ Failed",
    jobs.CANCELLED: "🚫 Stopped", jobs.INTERRUPTED: "⚠️ Interrupted",
}
# Results in the session that belong to the analysis before
OTHER_RESULTS = (
    'qc_results', 'post_qc_results', 'isomir_results', 'diff_isomir_results', 'arm_switching_results', 'novel_results',
    'annotations', 'enrichment_genes', 'enrichment_background', 'target_mirna_seqs', 'target_results_species',
)


def jobs_folder() -> Path:
    return Path(config.paths.jobs_dir)


def render_batch_page():
    """Render the batch page"""
    st.header("⚡ Batch")
    st.markdown("Runs the whole analysis of many samples in one go: **trimming, alignment, counting and differential "
                "expression**. Jobs run in the background, one after the other. You can close the browser and come back later.")
    if importlib.util.find_spec('snakemake') is None:
        st.error("This page needs Snakemake. Install it with `pip install -r requirements.txt`, then start the app again.")
        return
    new, existing = st.tabs(["🚀 New job", "📋 Jobs"])
    with new:
        render_new_job()
    with existing:
        render_jobs()


# New job

def stem(file: Path) -> str:
    """Sample name in a file name"""
    name = Path(file).name
    for ending in READS:
        if name.lower().endswith(ending):
            name = name[:-len(ending)]
            break
    return name.removesuffix('_trimmed')


def first_read(file: Path) -> str:
    """Name of the first read, which is the same in both files of a pair"""
    try:
        with (gzip.open if file.name.lower().endswith('.gz') else open)(file, 'rt', errors='replace') as reads:
            return re.sub(r"/[12]$", "", (reads.readline().split() or [""])[0])
    except (OSError, EOFError):
        return ""


def second_reads(files: List[Path]) -> List[bool]:
    """Whether a file holds read 2 of a pair that is complete"""
    known = {f.name: f for f in files}
    pair = re.compile(r"([_.]R?)2((?:_001)?\.f(?:ast)?q(?:\.gz)?)$", re.IGNORECASE)
    found = []
    for file in files:
        mate = known.get(pair.sub(r"\g<1>1\g<2>", file.name)) if pair.search(file.name) else None
        # Replicates are often numbered in the same way, but have different reads.
        found.append(mate is not None and first_read(file) == first_read(mate) != "")
    return found


def choose_reads() -> List[Path]:
    """FASTQ files of the project or of a folder"""
    project = [Path(f) for f in st.session_state.get('project_fastq_files') or []]
    source = st.radio("Reads", [PROJECT, FOLDER], index=0 if project else 1, horizontal=True, key="batch_source")
    if source == PROJECT:
        if not project:
            st.info("This project has no FASTQ files. Add them on the **Project** page, or choose a folder.")
        missing = [f.name for f in project if not f.is_file()]
        if missing:
            st.error(f"These files no longer exist: {', '.join(missing[:5])}. Add them again on the **Project** page.")
            return []
        return project
    text = st.text_input("Folder", key="batch_folder", placeholder=str(Path(config.paths.data_dir) / "my_study"),
                         help="Full path of a folder with FASTQ files. Nothing is uploaded or copied.")
    if not text:
        st.caption("Best for large files: put them in a folder inside the `data` folder of sRNAtlas. To use other "
                   "folders, see *Batch* on the **Help** page.")
        return []
    try:
        folder = validate_safe_path(Path(text.strip()).expanduser(), must_exist=True)
        files = sorted(f for f in folder.iterdir() if f.name.lower().endswith(READS)) if folder.is_dir() else []
    except ValueError:
        st.error("This folder does not exist, or sRNAtlas may not read it. It can read folders inside its own folder, "
                 "and those listed in `SRNATLAS_DATA_DIRS`. See *Batch* on the **Help** page.")
        return []
    except OSError as error:
        st.error(f"The folder could not be read: {error.strerror}")
        return []
    if not files:
        st.warning("There are no FASTQ files in this folder.")
    return files


def sample_information(files: List[Path]) -> pd.DataFrame:
    """Columns that describe the samples, one row per file"""
    uploaded = st.file_uploader(
        "Sample table (optional)", type=['csv', 'tsv', 'txt'], key="batch_table",
        help="A column with the sample names, called sample, SampleID or name, and one column per factor")
    known = st.session_state.get('sample_metadata')
    if uploaded:
        try:
            known = pd.read_csv(uploaded, sep=None, engine='python', dtype=str)
        except ValueError as error:
            st.error(f"The sample table could not be read: {error}")
    names = [stem(f) for f in files]
    if known is not None and len(known.columns):
        table = index_by_sample(known)
        table.index = [stem(Path(str(i))) for i in table.index]
        table = table[~table.index.duplicated()]
        table = table.drop(columns=[c for c in table if str(c).lower() in ('fastq', 'file', 'use', 'sample')])
        found = [n in table.index for n in names]
        if any(found) and len(table.columns):
            if not all(found):
                st.warning(f"Not in the sample table: {', '.join(n for n, f in zip(names, found) if not f)}")
            return table.reindex(names).fillna("").astype(str).reset_index(drop=True)
        if uploaded:
            st.warning("No sample name in the table matches a file name.")
    groups = from_names(names)
    if groups:
        st.caption("The conditions were taken from the file names. Check them, and correct them in the table if needed.")
    return pd.DataFrame({'condition': groups or [""] * len(files)})


def choose_samples(files: List[Path]) -> pd.DataFrame:
    """The samples with the names and factors the user gave them"""
    factors = sample_information(files)
    second = second_reads(files)
    if any(second):
        st.info("Read 2 of paired-end samples is not selected. Read 1 contains the small RNA.")
    shown = pd.DataFrame({'Use': [not s for s in second], 'Sample': [clean_name(stem(f)) for f in files]})
    shown = pd.concat([shown, factors, pd.DataFrame({'File': [f.name for f in files]})], axis=1)
    # A new table must not get the changes that were made in the one before
    key = pd.util.hash_pandas_object(shown.astype(str)).sum()
    edited = st.data_editor(
        shown, hide_index=True, width="stretch", key=f"batch_samples_{key}", disabled=['File'],
        column_config={'Sample': st.column_config.TextColumn(help="Name used in the results. You can change it.")})
    edited = edited.assign(path=[str(f) for f in files], Sample=edited['Sample'].fillna("").map(clean_name))
    edited[list(factors)] = edited[list(factors)].fillna("").astype(str).apply(lambda c: c.str.strip())
    return edited[edited['Use'].astype(bool)].drop(columns=['Use', 'File'])


def formula_names(columns: List[str]) -> Dict[str, str]:
    """Names of factors that are valid in a design formula"""
    names: Dict[str, str] = {}
    for column in columns:
        name = re.sub(r"\W+", "_", str(column), flags=re.ASCII).strip("_")
        if not re.match(r"[A-Za-z]\w", name) or name.lower() in ('sample', 'fastq'):
            name = f"factor_{name}"
        while name in names.values():
            name += "_"
        names[column] = name
    return names


def choose_comparison(samples: pd.DataFrame, factors: Dict[str, str]) -> Optional[Dict]:
    """The 'de' section of the configuration"""
    levels = {}
    for column in factors:
        sizes = samples.loc[samples[column] != "", column].value_counts()
        enough = sorted(sizes.index[sizes >= 2])
        if len(enough) >= 2:
            levels[column] = enough
    if not levels:
        st.info("Groups are not compared, because that needs two groups with at least two samples each. "
                "Fill in the groups in the table to compare them.")
        return None
    if not st.checkbox("Compare two groups", value=True, key="batch_compare"):
        return None
    first, second, third, fourth = st.columns(4)
    factor = first.selectbox("Factor", list(levels), key="batch_factor")
    groups = levels[factor]
    control = next((i for i, g in enumerate(groups) if CONTROL.search(g)), 0)
    reference = second.selectbox("Reference group", groups, index=control, key=f"batch_reference_{factor}_{groups}")
    test = third.selectbox("Compared with it", [g for g in groups if g != reference], key=f"batch_test_{factor}_{groups}")
    adjust = fourth.selectbox(
        "Adjust for", [None, *(c for c in factors if c != factor)], format_func=lambda c: c or "Nothing",
        key=f"batch_adjust_{factor}", help="A known source of variation, such as batch")
    if len(groups) > 2:
        st.caption("When the job has finished, open its results to compare other groups on the **DE Analysis** page.")
    name = factors[factor]
    design = f"~{factors[adjust]} + {name}" if adjust else f"~{name}"
    return {'condition': name, 'reference': reference, 'test': test, 'design': design}


def choose_settings() -> tuple:
    """Sections of the configuration with the settings of every step, and the name of the kit"""
    names = list(KITS)
    kit = st.selectbox("Library kit", names, key="batch_kit",
                       index=names.index(demo.ADAPTER_PRESET) if demo_reads_loaded() else 0)
    adapter = st.text_input("3' adapter", KITS[kit]['3_adapter'], key=f"batch_adapter_{kit}").strip().upper()
    if adapter != KITS[kit]['3_adapter'] and kit != "Custom":
        kit += ", adapter changed"
    umi = umi_settings(kit, "batch_umi")
    with st.expander("More settings"):
        a, b, c = st.columns(3)
        trimming = {
            'adapter': adapter,
            'min_length': a.number_input("Shortest read (nt)", 15, 50, 18, key="batch_min_length"),
            'max_length': b.number_input("Longest read (nt)", 15, 100, 35, key="batch_max_length"),
            'quality': c.number_input("Quality cutoff", 0, 40, 20, key="batch_quality"),
            'clip_5p': a.number_input("Random bases at the 5' end", 0, 10, 0, key="batch_clip_5p",
                                      help="Some kits add random bases next to the adapters. NEXTFLEX v3: 4 and 4."),
            'clip_3p': b.number_input("Random bases at the 3' end", 0, 10, 0, key="batch_clip_3p"),
            **umi,
        }
        alignment = {
            'mismatches': a.number_input("Mismatches", 0, 3, config.alignment.mismatches, key="batch_mismatches"),
            'max_alignments': b.number_input("Alignments per read", 1, 1000, config.alignment.max_alignments,
                                             key="batch_max_alignments"),
        }
        filtering = {
            'min_cpm': a.number_input("Minimum CPM", 0.0, 1000.0, float(config.counting.min_cpm), key="batch_min_cpm",
                                      help="miRNAs with fewer counts per million are not compared between groups"),
            'min_samples': b.number_input("in at least this many samples", 1, 1000, config.counting.min_samples_detected,
                                          key="batch_min_samples"),
        }
    return {'trimming': trimming, 'alignment': alignment, 'filtering': filtering}, kit


def problem_with(samples: pd.DataFrame, trimming: Dict) -> str:
    """Why the job cannot be added, or an empty string"""
    if samples.empty:
        return "Select at least one sample."
    if (samples['Sample'] == "").any() or samples['Sample'].str.lower().duplicated().any():
        return "Every sample needs its own name."
    if not re.fullmatch(r"[ACGTURYSWKMBDHVN]+", trimming['adapter']):
        return "Enter the sequence of the 3' adapter."
    if trimming['min_length'] > trimming['max_length']:
        return "The shortest read is longer than the longest."
    problem = umis.check(trimming['umi'], trimming['umi_length'], clip_3p=trimming['clip_3p'])
    return f"{problem}." if problem else ""


def origin_of(samples: pd.DataFrame) -> Optional[Dict]:
    """What the session knows about the reads of the project, for the Methods section"""
    entry = (st.session_state.get('methods_log') or {}).get('data')
    if not entry:
        return None
    known = dict(entry['record']['settings'])
    files = {name: Path(path) for name, path in zip(samples['Sample'], samples['path'])}
    if known['source'] == 'upload':
        return {**known, 'samples': [f.name for f in files.values()]}
    runs = known['samples']
    if not all(stem(f) in runs for f in files.values()):
        return None
    return {**known, 'samples': {name: runs[stem(f)] for name, f in files.items()}}


def render_new_job():
    """Form for a new job"""
    message = st.session_state.pop('batch_message', None)
    if message:
        st.success(message)
    sets = {str(s.path): s for s in list_reference_sets(Path(config.paths.reference_dir) / "sets")}
    if not sets:
        st.warning("First add a reference set on the **Databases** page.")
        return

    st.subheader("1. Samples")
    files = choose_reads()
    if not files:
        return
    samples = choose_samples(files)
    factors = formula_names([c for c in samples if c not in ('Sample', 'path')])

    st.subheader("2. Reference and library")
    chosen = st.selectbox("Species", list(sets), index=species_index(sets), format_func=lambda p: sets[p].label,
                          key="batch_species")
    pirnas = pirna_option(sets[chosen], "batch_pirna")
    novel = new_mirna_option(sets[chosen], "batch_novel")
    settings, kit = choose_settings()

    st.subheader("3. Comparison")
    comparison = choose_comparison(samples, factors)

    st.subheader("4. Start")
    left, right = st.columns([3, 1])
    name = left.text_input("Name of the job", st.session_state.get('project_name') or "My analysis", key="batch_name")
    available = os.cpu_count() or 1
    cores = right.number_input("Processor cores", 1, available, max(1, available // 2), key="batch_cores",
                               help="The other cores stay free for the app and your other programs")
    problem = problem_with(samples, settings['trimming'])
    if problem:
        st.warning(problem)
    if not st.button("🚀 Start job", type="primary", width="stretch", disabled=bool(problem)):
        return

    project = st.session_state.batch_source == PROJECT
    sheet = samples.rename(columns={'Sample': 'sample', 'path': 'fastq', **factors})
    sheet = sheet[['sample', 'fastq', *factors.values()]]
    settings = {'reference': {'set': str(Path(chosen).resolve()), **({'pirna': True} if pirnas else {})}, **settings}
    if comparison:
        settings['de'] = comparison
    if novel:
        settings['novel'] = novel
    try:
        with st.spinner("Adding the job..."):
            # Files of the project may be temporary, or removed with "Clear Project Files"
            job = jobs.create_job(
                jobs_folder(), name, sheet, settings, int(cores), keep_reads=project, kit=kit, species=sets[chosen].label,
                organism=sets[chosen].info['name'], reference_set=str(chosen),
                data=origin_of(samples) if project else None)
            jobs.start_worker(jobs_folder())
    except (ValueError, OSError) as error:
        st.error(f"The job could not be added. {error}")
        return
    st.session_state.batch_message = f"**{job.name}** was added. Follow it in the **Jobs** tab."
    st.rerun()


# Jobs

def duration(job: jobs.Job) -> str:
    if not job.started:
        return ""
    end = datetime.fromisoformat(job.finished) if job.finished else datetime.now()
    minutes, seconds = divmod(int((end - datetime.fromisoformat(job.started)).total_seconds()), 60)
    hours, minutes = divmod(minutes, 60)
    return f"{hours} h {minutes} min" if hours else f"{minutes} min {seconds} s" if minutes else f"{seconds} s"


@st.cache_data(max_entries=5, show_spinner=False)
def results_zip(folder: str, finished: str) -> bytes:
    """Tables, settings and log of a finished job, without reads and alignments"""
    folder = Path(folder)
    buffer = io.BytesIO()
    with zipfile.ZipFile(buffer, 'w', zipfile.ZIP_DEFLATED) as archive:
        for pattern in ('results/counts/*.csv', 'results/de/*.csv', 'results/novel/*.*', 'results/alignment/*_qc.json', 'results/trimmed/*.json',
                        'results/provenance.json', 'samples.csv', 'config.yaml', 'run.log'):
            for file in sorted(folder.glob(pattern)):
                archive.write(file, file.relative_to(folder))
    return buffer.getvalue()


def open_results(job: jobs.Job) -> None:
    """Put the results into the session, where the other pages find them"""
    results = load_results(job.results, job.path / "samples.csv", job.finished)
    state = st.session_state
    for key in OTHER_RESULTS:
        state[key] = None
    for key in ('annotated_counts', 'sample_stats', 'target_results', 'enrichment_results', 'de_results'):
        state[key] = None
    state.project_name, state.organism = job.name, job.info.get('organism')
    state.sample_metadata = results.samples.drop(columns='fastq').reset_index() if len(results.samples.columns) > 1 else None
    reads = [job.path / f for f in results.samples['fastq']]
    state.project_fastq_files = [f for f in reads if f.is_file()]
    state.project_fastq_names = [f.name for f in state.project_fastq_files]
    state.project_fastq_dir = None  # these files belong to the job
    state.trim_stats = results.trimming
    state.trim_output_files = [Path(f) for f in results.trimming['output_file']]
    state.trim_output_dir = job.results / "trimmed"
    state.alignment_results = results.alignment
    state.alignment_bam_files = [r['bam_file'] for r in results.alignment.values()]
    state.alignment_output_dir = str(job.results / "alignment")
    state.alignment_reference_set = job.info['reference_set']
    state.count_matrix, state.isomir_counts, state.rna_composition = results.counts, results.isomirs, results.rna_types
    small_rna_module.keep_counts(results.counts, results.trna_fragments, results.pirnas, results.pirna_check)
    state.new_mirnas = results.novel
    if results.de is not None:
        state.de_results = {'status': 'success', 'results': {results.comparison: results.de}, 'failed_contrasts': {},
                            'normalized_counts': results.normalized, 'alpha': 0.05}
    state.methods_log = log_of_run(results, job.info['kit'], job.info.get('data'))


def session_has_results() -> bool:
    return any(st.session_state.get(k) is not None for k in ('count_matrix', 'de_results'))


def show_job(job: jobs.Job) -> None:
    """One job with what can be done with it"""
    with st.container(border=True):
        left, right = st.columns([3, 1])
        left.markdown(f"**{job.name.replace('*', '')}** · {job.info['samples']} samples · {job.info.get('species', '')}")
        left.caption(" · ".join(filter(None, (
            f"Added {datetime.fromisoformat(job.info['created']):%Y-%m-%d %H:%M}", duration(job) and f"took {duration(job)}"
            if job.finished else job.state == jobs.RUNNING and f"running for {duration(job)}"))))
        right.markdown("🛑 Stopping" if job.stopping else LABELS[job.state])

        if job.state == jobs.RUNNING:
            done, total, step = job.progress()
            st.progress(done / total if total else 0.0, text=f"{done} of {total} steps · {step}" if total else "Starting")
        elif job.state == jobs.FAILED:
            st.error(job.error)
        elif job.state == jobs.INTERRUPTED:
            st.warning("The job was cut off, for example because the computer was restarted.")

        buttons = st.columns(4)
        if job.state in jobs.ACTIVE:
            if buttons[0].button("Stop", key=f"stop_{job.id}", disabled=job.stopping):
                job.cancel()
                st.rerun(scope="fragment")
        else:
            if job.state == jobs.COMPLETED:
                if buttons[0].button("📂 Open results", key=f"open_{job.id}", type="primary",
                                     help="Shows the results on the other pages. Results that are open now are replaced."
                                     if session_has_results() else "Shows the results on the other pages"):
                    try:
                        open_results(job)
                        st.session_state.batch_opened = job.id
                    except (OSError, ValueError, KeyError) as error:
                        st.error(f"The results could not be opened: {error}")
                    else:
                        st.rerun()
                buttons[1].download_button(
                    "📥 Download", results_zip(str(job.path), job.finished), f"{job.id}.zip", "application/zip",
                    key=f"download_{job.id}", help="Tables, settings and log as a ZIP file")
            elif buttons[0].button("▶️ Continue", key=f"retry_{job.id}", help="Steps that were finished are not repeated"):
                job.retry()
                jobs.start_worker(jobs_folder())
                st.rerun()
            with buttons[2].popover("🗑️ Delete"):
                st.markdown("Delete this job with its results, trimmed reads and alignments?")
                if st.button("Yes, delete", key=f"delete_{job.id}", type="primary"):
                    try:
                        job.delete()
                    except ValueError as error:
                        st.error(str(error))
                    else:
                        st.rerun(scope="fragment")
        if st.session_state.get('batch_opened') == job.id and job.state == jobs.COMPLETED:
            st.success("The results are open. See **Counting**, **DE Analysis**, **Targets** and **Reports**"
                       f"{', and **New miRNAs**' if st.session_state.get('new_mirnas') else ''}. "
                       "Save them as a project on the **Project** page.")
            if st.session_state.get('trim_stats') is not None:
                show_umi_warnings(st.session_state.trim_stats)
        log = job.log()
        if log:
            with st.expander("Log"):
                st.code("\n".join(log.splitlines()[-200:]), language="text", height=300)


def render_jobs():
    """All jobs. Looks again by itself while some are active"""
    was_active = any(j.state in jobs.ACTIVE for j in jobs.list_jobs(jobs_folder()))

    @st.fragment(run_every=LOOK_AGAIN if was_active else None)
    def show():
        found = jobs.list_jobs(jobs_folder())
        active = any(j.state in jobs.ACTIVE for j in found)
        if was_active and not active:
            st.rerun()  # stop looking
        if active:
            jobs.start_worker(jobs_folder())  # when it was stopped, for example by a restart
        if not found:
            st.info("No jobs yet. Add one in the **New job** tab.")
        for job in found:
            show_job(job)

    show()
