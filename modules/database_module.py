"""
Databases page: the reference release that comes with sRNAtlas, and references of the user
"""
import shutil
import tempfile
from pathlib import Path

import streamlit as st

from config import config
from modules.new_mirna_module import genomes, render_genome, render_genome_card, render_genome_help
from modules.reference_choice import ready_sets, sets_folder
from srnatlas.core.alignment import check_bowtie_installed
from srnatlas.core.reference_sets import (
    ReferenceSet, add_pirnas, build_reference_set, ensure_reference_set, outdated, release, supported_species, update_reference_set,
)

# What the overview shows: label, resource with its version, and the types of RNA in the set. None: all others
OVERVIEW = (
    ("miRNA hairpins", "miRBase {miRBase}", ("hairpin",)),
    ("Mature miRNAs", "miRBase {miRBase}", ("mature",)),
    ("tRNA", "GtRNAdb, through RNAcentral {RNAcentral}", ("tRNA",)),
    ("rRNA", "NCBI and Ensembl {Ensembl}", ("rRNA",)),
    ("snoRNA", "Ensembl {Ensembl}", ("snoRNA",)),
    ("snRNA", "Ensembl {Ensembl}", ("snRNA",)),
    ("Y RNA", "Ensembl {Ensembl}", ("Y_RNA",)),
    ("7SL and 7SK RNA", "Ensembl {Ensembl}", ("7SL_RNA", "7SK_RNA")),
    ("Mitochondrial tRNA and rRNA", "Ensembl {Ensembl}", ("Mt_tRNA", "Mt_rRNA")),
    ("Other small RNAs", "Ensembl {Ensembl}", None),
)
TYPES = {'hairpin': "miRNA hairpins", 'mature': "mature miRNAs", 'Mt_tRNA': "mitochondrial tRNA", 'Mt_rRNA': "mitochondrial rRNA"}


def type_name(kind: str) -> str:
    return TYPES.get(kind, kind.replace('_', ' '))


def render_database_page():
    """Render the reference databases page"""
    st.header("🗄️ Reference Databases")
    bowtie_ok = check_bowtie_installed()
    if not bowtie_ok:
        st.warning("Bowtie was not found. It is needed to prepare references. Install it with: "
                   "`conda install -c conda-forge -c bioconda bowtie`")
    ready = ready_sets()

    st.subheader(f"sRNAtlas reference {release()['release']}")
    st.markdown("Comes with sRNAtlas and is ready to use: choose the species on the **Alignment** or **Batch** page. Everyone "
                "with this release has the same sequences, and the report names it with all sources.")
    render_overview()
    species = supported_species()
    for column, code in zip(st.columns(len(species)), species):
        with column.container(border=True):
            render_species(code, species[code], ready.get(code), bowtie_ok)
    render_genome_help()
    render_sources()

    st.divider()
    st.subheader("Your own references")
    render_own_sets({code: s for code, s in ready.items() if code not in species})
    render_new_set(bowtie_ok)


def render_overview() -> None:
    """One table with what is in the release"""
    species = supported_species()
    shown = {kind for _, _, kinds in OVERVIEW for kind in kinds or ()}
    rows = []
    for label, resource, kinds in OVERVIEW:
        row = {'RNA': label, 'Resource': resource.format(**release()['versions'])}
        for code, info in species.items():
            counts = release()['species'][code]['sequences']
            row[info['common_name'].capitalize()] = sum(
                n for kind, n in counts.items() if (kind in kinds if kinds else kind not in shown))
        rows.append(row)
    # Tall enough for all rows, so that nothing has to be scrolled
    st.dataframe(rows, hide_index=True, height=35 * (len(rows) + 1) + 3, column_config={
        info['common_name'].capitalize(): st.column_config.NumberColumn(format="localized") for info in species.values()})
    st.caption("**These are numbers of sequences, not of genes.** They include many copies and pseudogenes, for example of Y RNA, "
               "7SL RNA and snRNA in human, and of tRNA and 5S rRNA in zebrafish. The copies help to recognise fragments of these "
               "RNAs. Do not compare the species with these numbers, because they are not annotated equally well.")


def render_species(code: str, species: dict, reference: ReferenceSet, bowtie_ok: bool) -> None:
    """Card with the state and the optional parts of a supported species"""
    st.markdown(f"#### {species['common_name'].capitalize()}\n*{species['name']}*, {species['assembly']}")
    if reference and outdated(reference):
        st.markdown(f"🔄 **Update to {release()['release']} available.** Samples must be aligned again after the update.")
        if st.button("🔄 Update", key=f"update_set_{code}", disabled=not bowtie_ok):
            change_set(lambda **options: update_reference_set(reference.path, **options), f"Updating {code}")
    else:
        st.markdown("✅ Ready to use")
        if reference and not reference.info.get('release'):
            st.caption("This set was made with your own files.")

    if reference and reference.pirna:
        st.markdown(f"**piRNAs:** {reference.info['sequences']['piRNA']:,}")
    elif species.get('pirna'):
        st.markdown("**piRNAs:** optional, for ovary and testis")
        if st.button("➕ Add piRNAs", key=f"pirna_{code}", disabled=not bowtie_ok or bool(reference and outdated(reference)),
                     help="From piRBase, through RNAcentral 28 (9 MB)"):
            change_set(lambda **options: add_pirnas(ensure_reference_set(code, sets_folder(), **options).path, **options),
                       f"Adding piRNAs to {code}")
    else:
        st.markdown("**piRNAs:** no suitable collection")

    render_genome_card(code, bowtie_ok)


def render_sources() -> None:
    """Addresses, dates and checksums"""
    species = supported_species()
    with st.expander("Addresses and checksums of the sources"):
        st.caption(f"miRNAs: [miRBase](https://mirbase.org/download/) {release()['versions']['miRBase']}. Other RNAs:")
        st.dataframe([
            {'Species': info['common_name'].capitalize(), 'Source': s['name'], 'Address': s['address'],
             'Retrieved': s['retrieved'], 'SHA-256': s['sha256']}
            for code, info in species.items() for s in release()['species'][code]['sources']], hide_index=True)


def change_set(change, label: str) -> None:
    """Make or change a set, and report the result on the page"""
    try:
        with st.status(f"{label}...", expanded=True) as status:
            change(threads=config.alignment.threads, progress=st.write)
            status.update(label="Ready", state="complete")
    except (ValueError, RuntimeError, OSError) as e:
        st.error(f"This did not work, and nothing was changed. {e}")
    else:
        st.rerun()


def render_own_sets(sets: dict) -> None:
    """Sets and genomes that are not part of the release"""
    for code, reference in sets.items():
        with st.expander(f"📁 {reference.label}"):
            st.markdown(", ".join(f"{n:,} {type_name(kind)}" for kind, n in reference.info['sequences'].items()))
            st.dataframe([{'Source': s['name'], 'Address': s['address'], 'Retrieved': s['retrieved']}
                          for s in reference.info['sources']], hide_index=True)
            with st.popover("🗑️ Delete"):
                st.markdown("Delete this reference? Jobs that are running and need it will fail.")
                if st.button("Yes, delete", key=f"delete_set_{code}", type="primary"):
                    shutil.rmtree(reference.path)
                    st.rerun()
    for code, genome in genomes().items():
        if code not in supported_species():
            with st.expander(f"🧬 {genome.label}"):
                render_genome(genome)


def render_new_set(bowtie_ok: bool) -> None:
    """Add a set from uploaded files, or a species of miRBase"""
    with st.expander("➕ Add a reference", expanded=False):
        files_source, mirbase_source = "Upload files", "Species in miRBase"
        source = st.radio("From", [files_source, mirbase_source], horizontal=True, key="own_source")
        if source == mirbase_source:
            code = st.text_input("miRBase species code", placeholder="rno", key="other_species_code").strip().lower()
            st.caption("Gets the miRNAs of the current miRBase release. Without other RNAs, fragments of tRNA and rRNA may be "
                       "counted as miRNAs.")
            if st.button("⬇️ Get from miRBase", disabled=not (bowtie_ok and code)) and is_free(code):
                change_set(lambda **options: build_reference_set(code, sets_folder(), **options), f"Building {code}")
            return

        st.caption("For another species, or for miRNAs from MirGeneDB")
        name = st.text_input("Name", placeholder="my_species", key="own_set_name").strip()
        formats = ['fa', 'fasta', 'fna', 'gz']
        left, right = st.columns(2)
        uploads = {
            'hairpin': left.file_uploader("Hairpins (precursors)", type=formats, key="own_hairpin"),
            'mature': right.file_uploader("Mature miRNAs", type=formats, key="own_mature"),
            'other': left.file_uploader(
                "Other small RNAs (optional)", type=formats, key="own_other",
                help="Name sequences type|name, for example tRNA|Ala-AGC-1, to see each type in the results"),
            'pirna': right.file_uploader(
                "piRNAs (optional)", type=formats, key="own_pirna",
                help="Needs other small RNAs as well. piRNAs that share 18 nt with one of these are left out"),
        }
        complete = name and uploads['hairpin'] and uploads['mature'] and (uploads['other'] or not uploads['pirna'])
        if st.button("🔨 Build reference", disabled=not (bowtie_ok and complete)) and is_free(name):
            with tempfile.TemporaryDirectory() as temp_dir:
                files = {}
                for kind, upload in uploads.items():
                    if upload:
                        files[kind] = Path(temp_dir) / f"{kind}{Path(upload.name).suffix}"
                        files[kind].write_bytes(upload.getvalue())
                change_set(lambda **options: build_reference_set(name, sets_folder(), **files, **options), f"Building {name}")


def is_free(name: str) -> bool:
    """Whether a new set can have this name"""
    if name in supported_species():
        st.error(f"{name} is part of the sRNAtlas reference. Choose another name.")
        return False
    return True
