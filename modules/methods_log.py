"""
Keeps the settings of every analysis for the Methods section of the report
"""
import copy
from datetime import datetime
from typing import Dict, Sequence

import streamlit as st

from config import config
from srnatlas.core.methods import Methods, methods_markdown, tool_version, write_methods

# Results that the report shows, and the step that makes them
RESULTS = {
    'trim_stats': 'trimming', 'alignment_results': 'alignment', 'count_matrix': 'counting', 'de_results': 'de',
    'target_results': 'targets', 'enrichment_results': 'enrichment',
}


def record(step: str, settings: Dict, tools: Sequence[str] = (), after: Sequence[str] = (), versions=None) -> None:
    """Record an analysis that has just finished

    after: steps it may be based on. The first one that was done counts.
    versions: of tools that srnatlas.core.methods.tool_version does not know
    """
    log = dict(st.session_state.get('methods_log') or {})
    history = []
    source = next((s for s in after if s in log), None)
    if source:
        history = copy.deepcopy([*log[source]['history'], log[source]['record']])
    log[step] = {
        'record': {
            'step': step, 'settings': copy.deepcopy(settings), 'finished': datetime.now().isoformat(),
            'versions': {'sRNAtlas': config.version, 'Python': tool_version('Python'),
                         **{t: tool_version(t) for t in tools}, **(versions or {})},
        },
        'history': history,
    }
    st.session_state.methods_log = log


def forget(*steps: str) -> None:
    """Remove the records of results that no longer exist"""
    log = st.session_state.get('methods_log') or {}
    st.session_state.methods_log = {k: v for k, v in log.items() if k not in steps}


def current_methods() -> Methods:
    log = st.session_state.get('methods_log') or {}
    unrecorded = [step for key, step in RESULTS.items()
                  if step not in log and st.session_state.get(key) is not None and len(st.session_state[key])]
    return write_methods(log, unrecorded)


def render_methods(key: str) -> None:
    """Methods text of this session, to read and download"""
    methods = current_methods()
    for note in methods.notes:
        st.warning(note)
    if not methods.sections:
        st.info("Run an analysis first. Its settings and software versions are then described here.")
        return
    text = methods_markdown(methods)
    st.download_button("📥 Download methods (Markdown)", text, "methods.md", "text/markdown", key=f"methods_md_{key}")
    st.markdown("\n\n".join(f"**{s.title}.** {s.text}" for s in methods.sections))
    with st.expander("Settings, commands, software versions and references"):
        st.markdown(text[text.index("## Settings"):].replace("## ", "#### "))
