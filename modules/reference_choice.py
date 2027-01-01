"""
Choosing a reference, on the Alignment and Batch pages
"""
from pathlib import Path
from typing import Dict, Optional

import streamlit as st

from config import config
from modules.demo_module import demo_reads_loaded
from srnatlas.core import demo
from srnatlas.core.alignment import check_bowtie_installed
from srnatlas.core.reference_sets import (
    ReferenceSet, ensure_reference_set, list_reference_sets, outdated, release, supported_species,
)


def sets_folder() -> Path:
    """Where the app keeps reference sets"""
    return Path(config.paths.reference_dir) / "sets"


def ready_sets() -> Dict[str, ReferenceSet]:
    """Sets that are on disk, by folder name"""
    return {s.path.name: s for s in list_reference_sets(sets_folder())}


def prepare(code: str) -> Optional[ReferenceSet]:
    """The set of a supported species. The first time, its index is made"""
    if not check_bowtie_installed():
        st.error("Bowtie was not found. Install it with `conda install -c conda-forge -c bioconda bowtie`")
        return None
    try:
        with st.spinner(f"Preparing the {supported_species()[code]['common_name']} reference, once..."):
            return ensure_reference_set(code, sets_folder(), threads=config.alignment.threads)
    except (ValueError, RuntimeError, OSError) as error:
        st.error(f"The reference could not be prepared. {error}")
        return None


def _preselected(codes: list, ready: Dict[str, ReferenceSet]) -> int:
    """The species of the demo or the project, else a set that is in use"""
    if demo_reads_loaded():
        return codes.index(demo.SPECIES)
    for code, species in supported_species().items():
        if st.session_state.get('organism') == species['name']:
            return codes.index(code)
    return next((i for i, code in enumerate(codes) if code in ready), 0)


def choose_reference(key: str) -> Optional[ReferenceSet]:
    """Let the user choose a species or a reference of their own"""
    ready, species = ready_sets(), supported_species()
    codes = [*species, *(c for c in ready if c not in species)]

    def label(code: str) -> str:
        if code in ready:
            return ready[code].label
        return f"{species[code]['name']} (sRNAtlas reference {release()['release']})"

    code = st.selectbox("Species", codes, index=_preselected(codes, ready), format_func=label, key=key,
                        help="Add another species on the **Databases** page")
    reference = ready.get(code) or prepare(code)
    if reference is None:
        return None
    if outdated(reference):
        st.info(f"This reference was made with an earlier version of sRNAtlas. Update it to {release()['release']} on the "
                "**Databases** page, unless you want to continue a project that uses it.")
    if reference.other is None:
        st.warning("This reference has no other RNAs, so tRNA or rRNA fragments that resemble miRNAs are not removed.")
    return reference
