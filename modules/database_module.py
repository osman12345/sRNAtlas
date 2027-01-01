"""
Reference Databases Module for sRNAtlas
Builds reference sets with the srnatlas package and manages other FASTA files
"""
import streamlit as st
from pathlib import Path
from typing import List, Dict, Tuple
import subprocess
import tempfile

import sys
sys.path.insert(0, str(Path(__file__).parent.parent))

from config import config
from modules.alignment_module import build_bowtie_index
from modules.new_mirna_module import render_genomes
from srnatlas.core.reference_sets import (
    add_pirnas, build_reference_set, list_reference_sets, outdated, supported_species, update_reference_set,
)


def reference_set_dir() -> Path:
    """Where the app keeps reference sets"""
    return Path(config.paths.reference_dir) / "sets"


def check_bowtie() -> Tuple[bool, str]:
    """Check if bowtie is installed"""
    try:
        result = subprocess.run(
            ['bowtie', '--version'],
            capture_output=True,
            text=True, errors='replace'
        )
        if result.returncode == 0:
            version = result.stdout.split('\n')[0]
            return True, version
        return False, "Not found"
    except FileNotFoundError:
        return False, "Not installed"



def merge_fasta_files(
    input_files: List[Path],
    output_file: Path,
    deduplicate: bool = True
) -> Dict:
    """Merge multiple FASTA files into one"""
    sequences = {}
    total_input = 0

    for fasta_file in input_files:
        with open(fasta_file, 'r') as f:
            current_id = None
            current_seq = ""

            for line in f:
                line = line.strip()
                if line.startswith('>'):
                    if current_id and current_seq:
                        total_input += 1
                        if deduplicate:
                            sequences[current_seq] = current_id
                        else:
                            sequences[f"{current_id}_{total_input}"] = current_seq
                    current_id = line[1:]
                    current_seq = ""
                else:
                    current_seq += line

            if current_id and current_seq:
                total_input += 1
                if deduplicate:
                    sequences[current_seq] = current_id
                else:
                    sequences[f"{current_id}_{total_input}"] = current_seq

    output_file.parent.mkdir(parents=True, exist_ok=True)

    with open(output_file, 'w') as out:
        if deduplicate:
            for seq, seq_id in sequences.items():
                out.write(f">{seq_id}\n{seq}\n")
        else:
            for seq_id, seq in sequences.items():
                out.write(f">{seq_id}\n{seq}\n")

    return {
        'status': 'success',
        'input_sequences': total_input,
        'output_sequences': len(sequences),
        'file': output_file
    }



def render_database_page():
    """Render the reference databases page"""
    st.header("🗄️ Reference Databases")

    bowtie_ok, version = check_bowtie()
    if bowtie_ok:
        st.success(f"✅ Bowtie installed: {version}")
    else:
        st.warning("""
        ⚠️ Bowtie not found. It is needed to build references.

        Install with: `conda install -c conda-forge -c bioconda bowtie`
        """)

    tab1, tab2, tab3, tab4 = st.tabs([
        "🧬 Reference sets",
        "📁 Your own miRNA files",
        "📄 Single FASTA",
        "🔧 Manage single FASTA"
    ])
    with tab1:
        render_reference_sets(bowtie_ok)
    with tab2:
        render_own_set(bowtie_ok)
    with tab3:
        st.info("A single FASTA is counted per sequence, without isomiRs or an RNA type breakdown. "
                "For miRNAs, use a reference set.")
        render_custom_database(bowtie_ok)
    with tab4:
        render_database_management(bowtie_ok)


def build_set(code: str, **files) -> None:
    """Build a set and report the result on the page"""
    try:
        with st.status(f"Building {code}...", expanded=True) as status:
            build_reference_set(code, reference_set_dir(), progress=st.write,
                                threads=config.alignment.threads, **files)
            status.update(label=f"{code} is ready", state="complete")
    except (ValueError, RuntimeError, OSError) as e:
        st.error(f"The reference set could not be built: {e}")
    else:
        st.rerun()


def change_set(reference, change, label: str) -> None:
    """Add to a set or update it, and report the result on the page"""
    try:
        with st.status(f"{label}...", expanded=True) as status:
            change(reference.path, threads=config.alignment.threads, progress=st.write)
            status.update(label=f"{reference.info['code']} is ready", state="complete")
    except (ValueError, RuntimeError, OSError) as e:
        st.error(f"The reference set was not changed: {e}")
    else:
        st.rerun()


def render_reference_sets(bowtie_ok: bool):
    """Sets that are ready and species that can be added"""
    st.markdown("""
    A reference set holds everything needed for one species: miRNA hairpins, mature miRNAs,
    and other small RNAs (rRNA, tRNA, snoRNA, snRNA, Y RNA). Reads are matched to miRNAs first.
    """)
    ready = {s.info['code']: s for s in list_reference_sets(reference_set_dir())}

    species = supported_species()
    for code, reference in ready.items():
        old = outdated(reference)
        with st.expander(f"{'🔄' if old else '✅'} {reference.label}{': an update is available' if old else ''}", expanded=False):
            if old:
                st.markdown("The new version finds fragments of mitochondrial tRNAs and the 5' end of tRNA-His. "
                            "Samples must be aligned again after the update.")
                if st.button("🔄 Update", key=f"update_set_{code}", disabled=not bowtie_ok):
                    change_set(reference, update_reference_set, f"Updating {code}")
            elif reference.pirna is None and species.get(code, {}).get('pirna') and reference.info.get('taxid'):
                if st.button("➕ Add piRNAs", key=f"pirna_{code}", disabled=not bowtie_ok,
                             help="From piRBase, through RNAcentral (9 MB). Only useful for ovary and testis."):
                    change_set(reference, add_pirnas, f"Adding piRNAs to {code}")
            st.dataframe(
                [{'Type': kind, 'Sequences': n} for kind, n in reference.info['sequences'].items()],
                hide_index=True)
            st.markdown("**Sources**")
            st.dataframe(
                [{'Source': s['name'], 'Address': s['address'], 'Retrieved': s['retrieved'],
                  'SHA-256': s['sha256']} for s in reference.info['sources']],
                hide_index=True)

    render_genomes()

    st.subheader("Add a species")
    for code, species in supported_species().items():
        if code not in ready:
            label = f"⬇️ {species['name']} ({species['common_name']})"
            if st.button(label, key=f"build_set_{code}", disabled=not bowtie_ok):
                build_set(code)
    st.caption("miRNAs come with sRNAtlas. The other RNAs are downloaded from Ensembl, NCBI and RNAcentral, "
               "up to about 50 MB per species.")

    with st.expander("Another species (miRNAs only)"):
        code = st.text_input("miRBase species code", placeholder="rno", key="other_species_code").strip().lower()
        st.caption("Uses the current miRBase release. Without other RNAs, their fragments may be counted as miRNAs.")
        if st.button("⬇️ Get from miRBase", disabled=not (bowtie_ok and code)):
            build_set(code)


def render_own_set(bowtie_ok: bool):
    """Build a set from uploaded files"""
    st.markdown("Upload hairpins and mature miRNAs of the same species, for example from MirGeneDB.")
    name = st.text_input("Name", placeholder="my_species", key="own_set_name").strip()
    uploads = {
        'hairpin': st.file_uploader("Hairpins (precursors)", type=['fa', 'fasta', 'fna', 'gz'], key="own_hairpin"),
        'mature': st.file_uploader("Mature miRNAs", type=['fa', 'fasta', 'fna', 'gz'], key="own_mature"),
        'other': st.file_uploader(
            "Other small RNAs (optional)", type=['fa', 'fasta', 'fna', 'gz'], key="own_other",
            help="Name sequences type|name, for example tRNA|Ala-AGC-1, to see each type in the results"),
        'pirna': st.file_uploader(
            "piRNAs (optional)", type=['fa', 'fasta', 'fna', 'gz'], key="own_pirna",
            help="Needs other small RNAs as well. piRNAs that share 18 nt with one of these are left out"),
    }
    complete = name and uploads['hairpin'] and uploads['mature'] and (uploads['other'] or not uploads['pirna'])
    if st.button("🔨 Build reference set", disabled=not (bowtie_ok and complete)):
        with tempfile.TemporaryDirectory() as temp_dir:
            files = {}
            for kind, upload in uploads.items():
                if upload:
                    files[kind] = Path(temp_dir) / f"{kind}{Path(upload.name).suffix}"
                    files[kind].write_bytes(upload.getvalue())
            build_set(name, **files)


def render_custom_database(bowtie_ok: bool):
    """Render custom database upload section"""
    st.subheader("Custom Reference Database")

    st.markdown("""
    Upload your own reference sequences in FASTA format.
    You can combine multiple files and build a unified index.
    """)

    uploaded_files = st.file_uploader(
        "Upload FASTA files",
        type=['fasta', 'fa', 'fna', 'txt'],
        accept_multiple_files=True,
        key="custom_fasta_upload"
    )

    if uploaded_files:
        st.info(f"Uploaded {len(uploaded_files)} files")

        # Show file info
        total_seqs = 0
        for uf in uploaded_files:
            content = uf.getvalue().decode('utf-8')
            seq_count = content.count('>')
            total_seqs += seq_count
            st.caption(f"📄 {uf.name}: {seq_count} sequences")

        st.write(f"**Total: {total_seqs} sequences**")

        # Options
        col1, col2 = st.columns(2)

        with col1:
            db_name = st.text_input(
                "Database Name",
                value="custom_reference",
                help="Name for the output database"
            )

        with col2:
            deduplicate = st.checkbox(
                "Remove duplicate sequences",
                value=True
            )

        if st.button("🔨 Build Custom Database", type="primary", key="build_custom"):
            db_dir = Path(config.paths.reference_dir) / "custom"
            db_dir.mkdir(parents=True, exist_ok=True)

            # Save uploaded files
            temp_files = []
            for uf in uploaded_files:
                temp_path = db_dir / f"temp_{uf.name}"
                with open(temp_path, 'wb') as f:
                    f.write(uf.getbuffer())
                temp_files.append(temp_path)

            # Merge files
            merged_file = db_dir / f"{db_name}.fa"

            with st.spinner("Merging FASTA files..."):
                result = merge_fasta_files(
                    input_files=temp_files,
                    output_file=merged_file,
                    deduplicate=deduplicate
                )

            # Clean up temp files
            for tf in temp_files:
                tf.unlink()

            if result['status'] == 'success':
                st.success(f"✅ Merged {result['input_sequences']} → {result['output_sequences']} sequences")

                # Build index
                if bowtie_ok:
                    index_prefix = merged_file.with_suffix('')

                    with st.spinner("Building Bowtie index..."):
                        idx_result = build_bowtie_index(merged_file, index_prefix)

                        if idx_result['status'] == 'success':
                            st.success(f"✅ Index built: {index_prefix.name}")
                        else:
                            st.error(f"❌ Index failed: {idx_result.get('error')}")
            else:
                st.error(f"❌ Merge failed: {result.get('error')}")



def render_database_management(bowtie_ok: bool):
    """Render database management section"""
    st.subheader("Manage Databases")

    ref_dir = Path(config.paths.reference_dir)

    if not ref_dir.exists():
        st.info("No reference databases found. Download or upload sequences first.")
        return

    # Find all FASTA files and indices
    fasta_files = [
        f for pattern in ("*.fa", "*.fasta") for f in ref_dir.rglob(pattern)
        if reference_set_dir() not in f.parents
    ]

    if not fasta_files:
        st.info("No databases found. Download or upload reference sequences first.")
        return

    # Group by database
    databases = {}

    for fa in fasta_files:
        db_name = fa.stem
        db_path = fa.parent

        # Check if index exists
        has_index = any(db_path.glob(f"{db_name}*.ebwt"))

        # Count sequences
        try:
            with open(fa, 'r') as f:
                seq_count = sum(1 for line in f if line.startswith('>'))
        except:
            seq_count = 0

        databases[db_name] = {
            'fasta': fa,
            'indexed': has_index,
            'sequences': seq_count,
            'size_mb': fa.stat().st_size / (1024 * 1024),
            'path': db_path
        }

    # Display databases
    st.markdown("### Available Databases")

    for db_name, info in databases.items():
        with st.expander(f"📁 {db_name}", expanded=False):
            col1, col2, col3 = st.columns(3)

            with col1:
                st.metric("Sequences", f"{info['sequences']:,}")

            with col2:
                st.metric("Size", f"{info['size_mb']:.2f} MB")

            with col3:
                if info['indexed']:
                    st.success("✅ Indexed")
                else:
                    st.warning("⚠️ Not indexed")

            st.text(f"Path: {info['fasta']}")

            col1, col2, col3 = st.columns(3)

            with col1:
                if not info['indexed'] and bowtie_ok:
                    if st.button("Build Index", key=f"idx_{db_name}"):
                        idx_prefix = info['fasta'].with_suffix('')
                        with st.spinner("Building index..."):
                            result = build_bowtie_index(info['fasta'], idx_prefix)
                            if result['status'] == 'success':
                                st.success("Index built!")
                                st.rerun()
                            else:
                                st.error(result.get('error'))

            with col2:
                if st.button("Set Active", key=f"active_{db_name}"):
                    st.session_state.active_reference = str(info['fasta'].with_suffix(''))
                    st.success(f"✅ Set {db_name} as active database")

            with col3:
                if st.button("🗑️ Delete", key=f"del_{db_name}"):
                    # Delete FASTA and index files
                    info['fasta'].unlink()
                    for idx in info['path'].glob(f"{db_name}*.ebwt"):
                        idx.unlink()
                    st.success(f"Deleted {db_name}")
                    st.rerun()

    # Show active database
    st.divider()
    active = st.session_state.get('active_reference')
    if active:
        st.info(f"**Active Database:** {Path(active).name}")
    else:
        st.warning("No active database set. Click 'Set Active' on a database above.")
