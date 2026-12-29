"""
What the pages share about miRNAs: significant ones, their sequences and TargetScan targets
"""
from pathlib import Path
from typing import Dict, List, Optional

import pandas as pd
import streamlit as st

from config import config
from srnatlas.core import targets
from srnatlas.core.differential import significance_column
from srnatlas.core.mirnas import mature_sequences


def reference_directory() -> Optional[Path]:
    """Reference set the counts were made with"""
    path = st.session_state.get('alignment_reference_set') or st.session_state.get('reference_set')
    return Path(path) if path else None


def sequences_of(names) -> Dict[str, str]:
    """Known sequences: from the reference set in use, else from miRBase in the package"""
    return mature_sequences(names, reference_directory()) or mature_sequences(names)


def choose_significant() -> List[str]:
    """Let the user pick a comparison and thresholds. Returns the RNAs, most significant first"""
    results = st.session_state.de_results['results']
    comparison = st.selectbox("Select Comparison", options=list(results))
    table = results[comparison]
    col1, col2 = st.columns(2)
    with col1:
        max_fdr = st.slider("FDR Threshold", 0.01, 0.20, 0.05, 0.01)
        min_lfc = st.slider("LFC Threshold", 0.0, 2.0, 0.585, 0.1)
    with col2:
        direction = st.selectbox("Direction", options=["Both", "Up-regulated", "Down-regulated"])
    st.session_state.mirna_selection = {
        'comparison': comparison, 'max_fdr': max_fdr, 'min_lfc': min_lfc, 'direction': direction}
    fdr = significance_column(table)
    change = table['log2FoldChange' if 'log2FoldChange' in table.columns else 'lfc']
    keep = {"Both": change.abs(), "Up-regulated": change, "Down-regulated": -change}[direction] > min_lfc
    return table[keep & (table[fdr] < max_fdr)].sort_values(fdr).index.astype(str).tolist()


def targets_directory() -> Path:
    return Path(config.paths.reference_dir) / "targets"


@st.cache_data(show_spinner=False, max_entries=3)
def _load(code: str, directory: str) -> pd.DataFrame:
    return targets.load_targetscan(code, Path(directory))


def targetscan_table(code: str) -> Optional[pd.DataFrame]:
    """Predictions of a species. Offers the download when they are not here yet"""
    source = targets.TARGETSCAN[code]
    if not targets.targetscan_file(code, targets_directory()).is_file():
        st.info(f"{source.label} is needed once (about 10 MB).")
        if not st.button("⬇️ Get TargetScan predictions", type="primary"):
            return None
        try:
            with st.spinner("Downloading from targetscan.org..."):
                targets.download_targetscan(code, targets_directory())
        except (OSError, ValueError) as error:
            st.error(f"Download failed. {error}")
            return None
        st.rerun()
    st.caption(f"Predictions: [{source.label}]({source.reference})")
    return _load(code, str(targets_directory()))
