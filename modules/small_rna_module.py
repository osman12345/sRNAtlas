"""
tRNA fragments and piRNAs: results, and the choice of the RNAs to analyse further
"""
import copy
from pathlib import Path
from typing import Dict, Optional

import pandas as pd
import streamlit as st

from modules import methods_log
from modules.mirna_lookup import reference_directory
from srnatlas.core.pirnas import LIKELY, MIN_FIRST_U, UNCLEAR
from srnatlas.core.reference_sets import load_reference_set, outdated
from srnatlas.core.trna_fragments import FRAGMENT_KEYS, TYPES, group_matrix, single_matrix

MIRNAS, TRNA_GROUPS, TRNA_SINGLE, PIRNAS = (
    "miRNAs", "tRNA fragments, per tRNA and type", "tRNA fragments, per sequence", "piRNAs")
STATE = ('mirna_counts', 'trna_fragments', 'pirna_counts', 'pirna_check', 'analysed_rnas')
COLORS = dict(zip(TYPES, ("#257de0", "#f47230", "#00b894", "#f2a600", "#ee7fac")))
HALF_LENGTH = 45  # reads this long hold a whole 3' half


def keep_counts(mirnas: Optional[pd.DataFrame], fragments: Optional[pd.DataFrame] = None,
                pirnas: Optional[pd.DataFrame] = None, check: Optional[pd.DataFrame] = None) -> None:
    """Put the counts of all small RNAs of an analysis into the session. miRNAs are analysed first"""
    state = st.session_state
    state.mirna_counts = mirnas
    # Without a MultiIndex, which cannot be saved in a project
    state.trna_fragments = None if fragments is None else fragments.reset_index()
    state.pirna_counts, state.pirna_check = pirnas, check
    state.analysed_rnas = None if mirnas is None else MIRNAS


def fragments_table() -> Optional[pd.DataFrame]:
    table = st.session_state.get('trna_fragments')
    return None if table is None else table.set_index(FRAGMENT_KEYS)


def analysed_rnas() -> str:
    return st.session_state.get('analysed_rnas') or MIRNAS


def available() -> Dict[str, pd.DataFrame]:
    """Count tables that the next pages can use"""
    state = st.session_state
    if state.get('mirna_counts') is None:
        return {}
    found = {MIRNAS: state.mirna_counts}
    fragments = fragments_table()
    if fragments is not None and len(fragments):
        found.update({TRNA_GROUPS: group_matrix(fragments), TRNA_SINGLE: single_matrix(fragments)})
    if state.get('pirna_counts') is not None and len(state.pirna_counts):
        found[PIRNAS] = state.pirna_counts
    return found


def use_counts(kind: str) -> None:
    """Make these counts the ones that the next pages use, and drop results of the others"""
    state = st.session_state
    state.count_matrix, state.analysed_rnas = available()[kind], kind
    for key in ('annotated_counts', 'sample_stats', 'de_results', 'target_results', 'enrichment_results'):
        state[key] = None
    methods_log.forget('filtering', 'de', 'targets', 'enrichment', 'arms')
    log = copy.deepcopy(state.get('methods_log') or {})
    if 'counting' in log:
        log['counting']['record']['settings']['analysed'] = kind
        state.methods_log = log


def render_choice() -> None:
    """Let the user choose the RNAs for the next pages"""
    kinds = list(available())
    if len(kinds) < 2:
        return
    chosen = st.selectbox(
        "RNAs to analyse", kinds, index=kinds.index(analysed_rnas()), key=f"analysed_{analysed_rnas()}",
        help="Used here and on the DE Analysis page. Results of the DE Analysis, Targets and GO/Pathway pages are "
             "removed when you change this, so download them first.")
    if chosen != analysed_rnas():
        use_counts(chosen)
        st.rerun()
    if chosen != MIRNAS:
        st.caption("Differential expression compares these RNAs with each other, so a change that affects nearly all of "
                   "them is not seen. Look at their share of all reads under **RNA types** as well.")


def only_mirnas(purpose: str) -> bool:
    """Warn on pages that need miRNAs. Returns whether miRNAs were analysed"""
    if analysed_rnas() == MIRNAS:
        return True
    st.warning(f"{purpose} needs miRNAs, but the DE results are of: {analysed_rnas()}. To change that, choose miRNAs on "
               "the **Counting** page and run the DE analysis again.")
    return False


def _reference_notes() -> None:
    path = reference_directory()
    try:
        old = path is not None and outdated(load_reference_set(path))
    except ValueError:
        return
    if old:
        st.info("This reference set was made with an earlier version of sRNAtlas. Fragments of mitochondrial tRNAs and the "
                "5' end of tRNA-His are missing. Update it on the **Databases** page, then align and count again.")


def _longest_read() -> Optional[int]:
    entry = (st.session_state.get('methods_log') or {}).get('counting') or {}
    for record in entry.get('history', []):
        if record['step'] == 'trimming':
            return record['settings'].get('max_length')
    return None


def render_trna_fragments() -> None:
    """Types and counts of tRNA fragments"""
    st.subheader("tRNA fragments")
    fragments = fragments_table()
    if fragments is None:
        st.info("Align to a reference set with other RNAs and count the reads to see tRNA fragments.")
        return
    _reference_notes()
    longest = _longest_read()
    if longest and longest < HALF_LENGTH:
        st.info(f"Reads longer than {longest} nt were removed by trimming. That removes most 3' halves, and some 5' halves. "
                f"To see them, trim again with a maximum length of 50 nt. The reads must be long enough for that.")
    if fragments.empty:
        st.warning("No read matches a tRNA exactly.")
        return
    st.markdown("Reads that match a mature tRNA **without mismatches**. Halves end or start in the anticodon loop. "
                "5' and 3' tRFs reach one end of the tRNA, and i-tRFs neither.")

    import plotly.express as px
    types = fragments.groupby(level='type').sum().reindex(TYPES, fill_value=0.0)
    share = (100 * types / types.sum().where(lambda n: n > 0)).rename_axis('Type').reset_index()
    share = share.melt('Type', var_name='Sample', value_name='tRNA fragments (%)')
    st.plotly_chart(px.bar(share, x='Sample', y='tRNA fragments (%)', color='Type', color_discrete_map=COLORS,
                           category_orders={'Type': list(TYPES)}), width="stretch")
    st.dataframe(types, width="stretch")

    st.markdown("**Most frequent fragments**")
    shown = st.session_state.trna_fragments.head(100).rename(columns={
        'trna': 'tRNA', 'type': 'Type', 'sequence': 'Sequence', 'start': 'Start', 'end': 'End', 'also_in': 'Also in'})
    st.dataframe(shown, hide_index=True, width="stretch")
    st.caption("Several names mean that the sequence occurs in all these tRNAs. *Also in* names other RNA types of the "
               "reference set that contain the same sequence. Other places in the genome are not checked.")
    left, right = st.columns(2)
    left.download_button("📥 Download counts per sequence", st.session_state.trna_fragments.to_csv(index=False),
                         "trna_fragments.csv", "text/csv")
    right.download_button("📥 Download counts per tRNA and type", group_matrix(fragments).to_csv(),
                          "trna_groups.csv", "text/csv")


def render_pirnas() -> None:
    """piRNA counts, after the check whether there are any"""
    st.subheader("piRNAs")
    check, counts = st.session_state.get('pirna_check'), st.session_state.get('pirna_counts')
    if check is None or counts is None:
        st.info("piRNAs were not counted. They are found in ovary and testis. If your samples come from these, switch on "
                "**Also look for piRNAs** on the Alignment or Batch page.")
        return
    without = [str(s) for s, r in check['result'].items() if r not in (LIKELY, UNCLEAR)]
    unclear = [str(s) for s, r in check['result'].items() if r == UNCLEAR]
    if without:
        st.warning(f"**No sign of piRNAs in {', '.join(without)}.** Fewer than {MIN_FIRST_U}% of the unexplained sequences start "
                   "with U. Do not interpret the piRNA counts of these samples: they are most likely fragments of other RNAs.")
    if unclear:
        st.warning(f"Too few reads to tell whether there are piRNAs in {', '.join(unclear)}.")
    if not without and not unclear:
        st.success("All samples show the sign of piRNAs: most unexplained sequences start with U.")
    st.dataframe(check.rename(columns={
        'reads': 'All reads', 'unexplained_reads': 'Unexplained reads, 24-32 nt', 'annotated_pirna_reads': 'On annotated piRNAs',
        'sequences_checked': 'Sequences checked', 'starts_with_u_percent': 'Start with U (%)', 'result': 'Result'}), width="stretch")
    st.caption("Unexplained reads match no miRNA, tRNA, rRNA or other RNA of the reference set. Many piRNAs are in no "
               "database, so the annotated ones are only a part.")
    if len(counts):
        st.markdown("**Most frequent annotated piRNAs**")
        st.dataframe(counts.head(100), width="stretch")
        st.download_button("📥 Download piRNA counts", counts.to_csv(), "pirnas.csv", "text/csv")
