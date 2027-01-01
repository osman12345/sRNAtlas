"""
New miRNAs: the option for batch jobs, the genomes, and the results
"""
import shutil
from pathlib import Path
from typing import Dict, List, Optional

import pandas as pd
import streamlit as st

from config import config
from srnatlas.core.genomes import Genome, can_be_downloaded, list_genomes
from srnatlas.core.new_mirnas import CHECKS, INSTALL, MIN_ON_ARMS, SIGNAL_TO_NOISE, STRONG, VARIABLE, mirdeep_folder
from srnatlas.core.reference_sets import ReferenceSet

NAMES = {
    'passed': "Passed", 'strong': "Strong evidence", 'score': "miRDeep2 score", 'mature_sequence': "Mature sequence", 'star_sequence': "Star sequence",
    'mature_arm': "Mature arm", 'mature_reads': "Mature reads", 'star_reads': "Star reads", 'samples': "Samples",
    'same_start_percent': "Same start (%)", 'on_arms_percent': "On the two arms (%)", 'overhang_loop': "Overhang at the loop",
    'overhang_end': "Overhang at the ends", 'paired_percent': "Paired (%)", 'base_pairs': "Base pairs", 'loop_length': "Loop (nt)",
    'same_seed_as': "Same seed as", 'known_hairpin': "Known hairpin", 'rfam': "rRNA or tRNA", 'location': "Location",
}
SHORT = {
    'score': "low score", 'reads': "few reads", 'both_arms': "only one arm", 'overhang': "wrong overhang",
    'same_start': "different starts", 'precise': "reads spread out", 'pairs': "weak hairpin", 'not_known': "known RNA",
}


def genomes_folder() -> Path:
    return Path(config.paths.reference_dir) / "genomes"


def genomes() -> Dict[str, Genome]:
    return {g.info['code']: g for g in list_genomes(genomes_folder())}


def install_hint() -> None:
    st.caption("To look for new miRNAs, install miRDeep2 in an environment of its own. Then start the app again:")
    st.code(INSTALL, language="bash")
    st.caption(f"If sRNAtlas itself does not run in a Conda environment, also set `{VARIABLE}` to the folder of the new "
               "environment. See *Installation* in the documentation.")


# Option for a new job

def new_mirna_option(reference: ReferenceSet, key: str) -> Optional[Dict]:
    """Ask whether to look for new miRNAs. Returns the 'novel' section of the configuration"""
    code = reference.info['code']
    ready = code in genomes()
    if not ready and not can_be_downloaded(code):
        return None
    installed = mirdeep_folder() is not None
    chosen = st.checkbox(
        "Also look for new miRNAs", value=False, key=key, disabled=not installed,
        help="Aligns the reads to the genome and runs miRDeep2. In human and mouse, nearly all miRNAs are known already, so "
             "expect few or none. Takes longer: about 15 minutes for 3 million reads.")
    if not installed:
        with st.expander("New miRNAs need miRDeep2, which was not found"):
            install_hint()
        return None
    if chosen and not ready:
        st.info("The first time, the job downloads the genome (up to 900 MB) and makes its index. This can take an "
                "hour, and needs up to 12 GB of free disk space and 8 GB of memory. Later jobs use the same genome.")
    return {'genome': str((genomes_folder() / code).resolve())} if chosen else None


# Databases page

def render_genomes() -> None:
    """Genomes that were made by jobs"""
    st.subheader("Genomes")
    st.caption("Only needed to look for new miRNAs. The first job that does this downloads the genome. See the **Batch** page.")
    for code, genome in genomes().items():
        with st.expander(f"✅ {genome.label}"):
            size = sum(f.stat().st_size for f in genome.path.iterdir()) / 1e9
            st.markdown(f"{genome.info['sequences']:,} sequences, {genome.info['bases'] / 1e6:,.0f} million bases, "
                        f"{size:.1f} GB on disk. From {genome.info['address']}, {genome.info['retrieved']}.")
            with st.popover("🗑️ Delete"):
                st.markdown("Delete this genome? Jobs that are running and need it will fail. It can be downloaded again.")
                if st.button("Yes, delete", key=f"delete_genome_{code}", type="primary"):
                    shutil.rmtree(genome.path)
                    st.rerun()


# Results page

def reasons(failed: str) -> str:
    return ", ".join(SHORT[f] for f in failed.split(", ") if f)


def shown_table(candidates: pd.DataFrame) -> pd.DataFrame:
    return candidates[[c for c in NAMES if c in candidates]].drop(columns='passed').rename(columns=NAMES)


def render_new_mirna_page() -> None:
    """Candidates for new miRNAs, with the checks they passed"""
    st.header("✨ New miRNAs")
    result = st.session_state.get('new_mirnas')
    if result is None:
        st.markdown("Looks for miRNAs that are not in miRBase. It aligns the reads to the genome, finds hairpins with miRDeep2, "
                    "and then checks every candidate for the traces that Drosha and Dicer leave.")
        st.info("This takes long, so it runs in the background: on the **Batch** page, switch on **Also look for new miRNAs**. "
                "When the job has finished, click **Open results** and come back here.")
        if mirdeep_folder() is None:
            install_hint()
        return
    summary, candidates = result['summary'], result['candidates']
    passed = candidates[candidates['passed'].astype(bool)]
    cutoff = summary['score_cutoff']

    a, b, c, d = st.columns(4)
    a.metric("Hairpins from miRDeep2", f"{len(candidates):,}")
    b.metric("Passed all checks", f"{len(passed):,}")
    c.metric("Score cutoff", "none" if cutoff is None else f"{cutoff:g}",
             help=f"The lowest miRDeep2 score with an estimated signal-to-noise ratio of at least {SIGNAL_TO_NOISE}")
    share = 100 * summary['known_passed'] / summary['known_checked'] if summary['known_checked'] else None
    d.metric("Known miRNAs that pass", "-" if share is None else f"{share:.0f}%",
             help=f"{summary['known_passed']} of {summary['known_checked']} known miRNAs with enough reads pass the same checks, "
                  "without the score. Many entries of miRBase do not fulfil them.")
    if cutoff is None:
        st.warning(f"No score reached a signal-to-noise ratio of {SIGNAL_TO_NOISE}, so no candidate is accepted. There may be too "
                   "few reads, or too few miRNAs in them.")
    if len(passed):
        st.success(f"{len(passed)} candidate{'s' if len(passed) != 1 else ''} passed all checks. Before you call a candidate a "
                   "miRNA, look at the reads on its hairpin below and at its location in a genome browser, and confirm it in other "
                   "samples or by experiment.")
        st.caption(f"*Strong evidence:* at least {STRONG['same_start_percent']}% of the mature reads start at the same position, and there "
                   f"are at least {STRONG['star_reads']} reads from the other arm and {STRONG['base_pairs']} base pairs. This is typical for "
                   "miRNAs in MirGeneDB, but some real ones have less.")
        st.dataframe(shown_table(passed), width="stretch")
    elif cutoff is not None:
        st.info("No candidate passed all checks. This is the normal result for human and mouse, where nearly all miRNAs are known.")

    rejected = candidates.drop(index=passed.index)
    if len(rejected):
        with st.expander(f"Rejected candidates ({len(rejected):,})"):
            table = shown_table(rejected).drop(columns=NAMES['strong'])
            table.insert(0, "Rejected because of", rejected['failed'].map(reasons))
            st.dataframe(table, width="stretch")

    if len(candidates):
        render_candidate(candidates, result)
        left, middle, right = st.columns(3)
        left.download_button("📥 Download candidates", candidates.to_csv(), "new_mirna_candidates.csv", "text/csv")
        middle.download_button("📥 Download their counts", result['counts'].to_csv(), "new_mirna_counts.csv", "text/csv")
        right.download_button("📥 Download hairpins", "\n".join(f"{n}\n{t}" for n, t in result['hairpins'].items()),
                              "new_mirna_hairpins.txt", "text/plain")

    st.subheader("Reads that no known RNA explains")
    check = result['genome_check']
    st.dataframe(check.rename(columns={
        'unexplained_reads': "Unexplained reads", 'in_genome': "In the genome", 'not_in_genome': "Not in the genome",
        'in_genome_percent': "In the genome (%)"}), width="stretch")
    st.caption("With up to one mismatch. Reads that are not in the genome come from another organism, from adapters, or from RNAs "
               "with many chemical changes, such as tRNAs.")


def checks_table(row: pd.Series) -> List[Dict]:
    failed = row['failed'].split(", ")
    values = {
        'score': f"{row['score']:,.1f}", 'reads': f"{row['mature_reads']:,}", 'both_arms': f"{row['star_reads']:,} on the other arm",
        'overhang': " and ".join("unknown" if pd.isna(row[k]) else str(int(row[k])) for k in ('overhang_loop', 'overhang_end')),
        'same_start': f"{row['same_start_percent']:g}%", 'precise': f"{row['on_arms_percent']:g}%",
        'pairs': f"{row['paired_percent']:g}% paired, loop of {row['loop_length']} nt",
        'not_known': row['known_hairpin'] or row['rfam'] or "no match",
    }
    return [{'': "❌" if name in failed else "✅", 'Check': text if text.startswith('miR') else text[0].upper() + text[1:], 'Value': values[name]}
            for name, text in CHECKS.items()]


def render_candidate(candidates: pd.DataFrame, result: Dict) -> None:
    """One candidate with its checks and the reads on its hairpin"""
    st.subheader("One candidate")
    name = st.selectbox("Candidate", list(candidates.index), key="new_mirna_candidate",
                        format_func=lambda c: f"{c}, {candidates.loc[c, 'mature_sequence']}")
    row = candidates.loc[name]
    st.dataframe(checks_table(row), hide_index=True, width="stretch")
    lines = [line for line in result['hairpins'].get(name, "").splitlines() if not line.startswith((">", "score", "total"))]
    lines = [line for line in lines if line.startswith(("exp", "pri_", "obs")) or "_x" in line]
    with st.expander("Reads on the hairpin", expanded=True):
        st.code("\n".join(lines[:200]), language="text", height=400)
        st.caption("M: mature, S: star, l: loop, f: flanks. Every line is one sequence, and x is its number of reads. Capitals in "
                   f"the reads are mismatches. In a real miRNA, {MIN_ON_ARMS}% of the reads or more form two stacks with sharp edges.")
