"""Drives the Streamlit pages with simulated data whose correct result is known."""

import gzip
import json
import random
import shutil
from pathlib import Path

import numpy as np
import pandas as pd
import pytest
from streamlit.testing.v1 import AppTest

import modules  # noqa: F401  (puts src/ on the path)
from modules.counting_module import annotate_count_matrix
from modules.de_module import run_de_analysis
from modules.reports_module import generate_de_section

needs_tools = pytest.mark.skipif(
    not all(shutil.which(t) for t in ("bowtie", "bowtie-build", "samtools")),
    reason="needs bowtie and samtools",
)


def page(module, function, **state):
    source = f"import modules\nfrom modules.{module} import {function}\n{function}()\n"
    app = AppTest.from_string(source, default_timeout=120)
    for key, value in state.items():
        app.session_state[key] = value
    return run(app)


def run(element):
    app = element.run()
    assert not app.exception, app.exception[0].stack_trace
    return app


def click(app, label):
    return run(next(b for b in app.button if label in b.label).click())


def rc(seq):
    return seq[::-1].translate(str.maketrans("ACGT", "TGCA"))


@pytest.fixture
def library(tmp_path, monkeypatch):
    """Two samples: 90 reads shared by two identical miRNAs, 50 unique, 30 antisense."""
    rng = random.Random(2)
    shared, unique = ("".join(rng.choice("ACGT") for _ in range(21)) for _ in range(2))
    from config import config
    from srnatlas.core.reference_sets import build_reference_set

    reference = tmp_path / "mature.fa.gz"
    with gzip.open(reference, "wt") as out:  # RNA alphabet, as distributed by miRBase
        for name, seq in {"famA": shared, "famB": shared, "uniq": unique}.items():
            out.write(f">{name} some text\n{seq.replace('T', 'U')}\n")
    fastqs = []
    for sample, factor in (("S1", 1), ("S2", 2)):
        reads = [shared] * 90 * factor + [unique] * 50 * factor + [rc(unique)] * 30
        path = tmp_path / f"{sample}_trimmed.fastq"
        path.write_text("".join(f"@r{i}\n{s}\n+\n{'I' * len(s)}\n" for i, s in enumerate(reads)))
        fastqs.append(str(path))
    monkeypatch.setattr(config.paths, "reference_dir", tmp_path / "references")
    build_reference_set("toy", tmp_path / "references" / "sets", hairpin=reference, mature=reference)
    return fastqs


def alignment_page(fastqs):
    return page("alignment_module", "render_alignment_page", trim_output_files=fastqs)


def align(app, tmp_path):
    run(app.text_input(key="alignment_output_dir_input").set_value(str(tmp_path / "bam")))
    return click(app, "Start Alignment")


@needs_tools
def test_align_count_and_qc(tmp_path, library):
    fastqs = library
    app = align(alignment_page(fastqs), tmp_path)
    bams = app.session_state["alignment_bam_files"]
    assert [Path(b).name for b in bams] == ["S1_trimmed_sorted.bam", "S2_trimmed_sorted.bam"]

    counting = page("counting_module", "render_counting_page", alignment_bam_files=bams)
    counting = click(counting, "Generate Count Matrix")
    assert counting.session_state["count_matrix"].round(1).to_dict() == {
        "S1": {"famA": 45, "famB": 45, "uniq": 50},
        "S2": {"famA": 90, "famB": 90, "uniq": 100},
    }
    stats = counting.session_state["sample_stats"].loc["S1"]
    assert (stats["total_reads"], stats["mapped_reads"], stats["multi_mapped_reads"]) == (170, 140, 90)

    qc = page("post_alignment_qc_module", "render_post_alignment_qc_page", alignment_bam_files=bams)
    result = click(qc, "Run Post-Alignment QC").session_state["post_qc_results"]["S1_trimmed_sorted.bam"]
    assert (result["mapped_reads"], result["strand_qc"]) == (140, "PASS")
    assert sum(result["rna_distribution"]["categories"].values()) == 140

    qc = page("qc_module", "render_post_alignment_qc", alignment_bam_files=bams)
    qc = click(qc, "Run Post-Alignment QC")
    assert not any("Strand check" in m.value for m in qc.markdown)


@needs_tools
def test_changed_settings_are_not_resumed(tmp_path, library):
    from config import config

    fastqs = library
    app = align(alignment_page(fastqs), tmp_path)
    bam = Path(app.session_state["alignment_bam_files"][0])
    first = bam.stat().st_mtime_ns
    app = click(app, "Start Alignment")
    assert bam.stat().st_mtime_ns == first  # same settings: resumed
    try:
        config.alignment.mismatches = 0
        app = click(app, "Start Alignment")
    finally:
        config.alignment.mismatches = 1
    assert bam.stat().st_mtime_ns != first
    assert app.session_state["alignment_results"]["S1_trimmed"]["stats"]["aligned_reads"] == 140


@needs_tools
def test_uncountable_sample_stops_counting(tmp_path, library):
    fastqs = library
    app = align(alignment_page(fastqs), tmp_path)
    bams = app.session_state["alignment_bam_files"]
    Path(bams[1]).write_bytes(b"broken")
    app = click(page("counting_module", "render_counting_page", alignment_bam_files=bams), "Generate Count Matrix")
    assert "count_matrix" not in app.session_state
    assert any("S2" in e.value for e in app.error)


@needs_tools
def test_reference_set(tmp_path, monkeypatch):
    """Align to a set chosen on the page, then count miRNAs and RNA types."""
    from config import config
    from srnatlas.core.reference_sets import build_reference_set

    rng = random.Random(4)
    mirna, trna, flank = ("".join(rng.choice("ACGT") for _ in range(n)) for n in (22, 76, 25))
    files = {"hairpin": f">mir-1\n{flank}{mirna}{flank}\n", "mature": f">miR-1\n{mirna}\n", "other": f">tRNA|x\n{trna}\n"}
    for kind, text in files.items():
        files[kind] = tmp_path / f"{kind}.fa"
        files[kind].write_text(text)
    monkeypatch.setattr(config.paths, "reference_dir", tmp_path / "references")
    build_reference_set("toy", tmp_path / "references" / "sets", **files)
    reads = [mirna] * 60 + [mirna + flank[0]] * 20 + [trna[:30]] * 15 + [rc(trna[:30])] * 5
    fastq = tmp_path / "S1_trimmed.fastq"
    fastq.write_text("".join(f"@r{i}\n{s}\n+\n{'I' * len(s)}\n" for i, s in enumerate(reads)))

    databases = page("database_module", "render_database_page")
    assert any("toy" in e.label for e in databases.expander)
    app = align(page("alignment_module", "render_alignment_page", trim_output_files=[str(fastq)]), tmp_path)
    state = {k: app.session_state[k] for k in ("alignment_bam_files", "alignment_reference_set")}
    app = click(page("counting_module", "render_counting_page", **state), "Count small RNAs")
    assert app.session_state["count_matrix"].to_dict() == {"S1": {"miR-1": 80}}
    types = app.session_state["rna_composition"]["S1"]
    assert (types["miRNA"], types["tRNA"], types["unassigned"]) == (80, 15, 5)


def test_let7_is_a_mirna():
    from utils.file_handlers import categorize_rna

    assert categorize_rna("hsa-let-7a-5p")[0] == "miRNA"
    assert categorize_rna("Homo sapiens small nucleolar RNA U3")[0] == "snoRNA"


def test_annotation_columns_are_not_samples():
    counts = pd.DataFrame({"a": [100, 1], "b": [100, 0]}, index=["x", "y"])
    annotations = pd.DataFrame({
        "full_id": ["x", "y", "y"], "sequence_length": [21, 22, 22], "RNA_category": "miRNA",
    })
    annotated = annotate_count_matrix(counts, annotations)
    assert len(annotated) == 2
    app = page("counting_module", "render_filtering",
               count_matrix=counts, annotations=annotations, annotated_counts=annotated)
    # y is found in one sample only, so "at least 2 samples" must remove it
    assert [m.value for m in app.metric][:2] == ["2", "1"]


@pytest.fixture
def experiment():
    """Three groups in two batches; up1 differs in B, up2 in C, batch1 only between batches."""
    rng = np.random.default_rng(5)
    metadata = pd.DataFrame({
        "sample": [f"s{i}" for i in range(12)],
        "Tissue type": np.repeat(["A", "B", "C"], 4),
        "Run no.": np.tile([1, 2], 6),
    })
    mean = np.tile(rng.uniform(100, 2000, 80)[:, None], (1, 12))
    mean[0, 4:8] *= 6
    mean[1, 8:12] *= 6
    mean[2, 1::2] *= 6
    names = ["up1", "up2", "batch1"] + [f"m{i}" for i in range(77)]
    counts = pd.DataFrame(rng.negative_binomial(50, 50 / (50 + mean)), index=names, columns=metadata["sample"])
    return counts, metadata


def test_de_page(experiment):
    counts, metadata = experiment
    app = page("de_module", "render_de_page", count_matrix=counts, sample_metadata=metadata)
    run(next(s for s in app.selectbox if s.label.startswith("Main Factor")).set_value("Tissue type"))
    run(next(s for s in app.selectbox if s.label.startswith("Adjust for")).set_value("Run no."))
    app = click(app, "Run Differential Expression")
    results = app.session_state["de_results"]["results"]
    assert list(results) == ["B_vs_A", "C_vs_A"]
    assert results["B_vs_A"]["global_padj"].idxmin() == "up1"
    assert results["C_vs_A"]["global_padj"].idxmin() == "up2"
    assert results["B_vs_A"].loc["up1", "log2FoldChange"] == pytest.approx(np.log2(6), abs=0.5)
    assert results["B_vs_A"].loc["batch1", "global_padj"] > 0.05
    assert "up1" in generate_de_section(app.session_state["de_results"])

    for plot in ("MA Plot", "PCA", "Sample Correlation", "Heatmap"):
        run(next(s for s in app.selectbox if s.label == "Visualization Type").set_value(plot))


def test_de_reports_designs_that_cannot_work(experiment):
    counts, metadata = experiment
    comparison = [{"test": "B", "ref": "A"}]
    confounded = metadata.assign(batch=metadata["Tissue type"])
    result = run_de_analysis(counts, confounded, "Tissue type", comparison, "batch")
    assert "confounded" in result["error"]
    single = metadata.iloc[[0, 4]]
    result = run_de_analysis(counts, single, "Tissue type", comparison)
    assert "No replicates" in result["error"]


def test_new_counts_replace_old_annotated_counts(experiment):
    counts, metadata = experiment
    app = page("de_module", "render_de_page", count_matrix=counts, annotated_counts=counts,
               sample_metadata=metadata)
    app = click(app, "Replace Count Matrix")
    assert app.session_state["count_matrix"] is None and app.session_state["annotated_counts"] is None


def test_whole_app_starts():
    app = AppTest.from_file(str(Path(__file__).parents[2] / "app" / "main.py"), default_timeout=60)
    run(app)


def test_demo_counts_against_paper():
    app = click(page("de_module", "render_de_page"), "Load demo counts")
    app = click(app, "Run ")
    values = {m.label: m.value for m in app.metric}
    same, tested = map(int, values["Same direction, 100+ reads"].split(" of "))
    assert same == tested >= 20


def test_demo_reads_select_adapter(tmp_path, monkeypatch):
    from srnatlas.core import demo

    paths = {s: tmp_path / f"{s}.fastq.gz" for s in demo.RUNS}
    for path in paths.values():
        path.write_bytes(b"x")
    monkeypatch.setattr(demo, "download_demo", lambda directory, progress: paths)
    home = click(page("demo_module", "render_demo_loader"), "Load demo")
    assert any("4 samples" in s.value for s in home.success)
    state = {k: home.session_state[k] for k in ("project_fastq_files", "project_fastq_names", "sample_metadata")}
    trimming = page("trimming_module", "render_trimming_page", **state)
    assert trimming.session_state["trim_adapter_3"] == demo.ADAPTER


def test_from_mirnas_to_target_genes(monkeypatch):
    """Demo counts: annotation, targets and genes for GO without uploading anything."""
    import modules.mirna_lookup as lookup
    from srnatlas.core import demo

    result = pd.DataFrame({"log2FoldChange": [1.8, -2.0], "padj": [1e-9, 1e-3], "pvalue": [1e-10, 1e-4],
                           "baseMean": [200, 50]}, index=["hsa-miR-210-3p", "hsa-miR-22-3p"])
    state = {"count_matrix": demo.demo_counts(), "de_results": {"results": {"a_vs_b": result}}}
    annotation = page("counting_module", "render_annotation", **state)
    assert any("annotated automatically" in s.value for s in annotation.success)

    table = pd.DataFrame({"seed": ["UGUGCGU", "UGUGCGU", "AGCUGCC", "GAGGUAG"], "Target": list("ABCD"),
                          "Gene_ID": ["E1", "E2", "E3", "E4"], "Sites": 1, "Score": [-0.9, -0.1, -0.5, -0.5]})
    monkeypatch.setattr(lookup.targets, "targetscan_file", lambda *a: Path(__file__))
    monkeypatch.setattr(lookup, "_load", lambda *a: table)
    app = click(page("target_prediction_module", "render_target_prediction_page", **state), "Predict Targets")
    found = app.session_state["target_results"]
    assert found[["miRNA", "Target"]].values.tolist() == [["hsa-miR-210-3p", "A"], ["hsa-miR-22-3p", "C"]]

    for extra in ({}, {"target_results": found, "target_results_species": "hsa"}):
        app = page("enrichment_module", "render_enrichment_page", **state, **extra)
        assert app.session_state["enrichment_genes"] == ["E1", "E3"]
        assert app.session_state["enrichment_background"] == ["E1", "E2", "E3", "E4"]


def test_import_from_public_repository(tmp_path, monkeypatch):
    from config import config
    from srnatlas.core import public_data

    def files(run):
        return [{"run": run, "url": "", "bytes": 100, "md5": "", "reads": 10}]

    table = pd.DataFrame({
        "sample": list("abcd") + ["mrna"], "title": list("abcd") + ["mrna"], "experiment": [f"X{i}" for i in range(5)],
        "organism": "Homo sapiens", "strategy": ["miRNA-Seq"] * 4 + ["RNA-Seq"], "paired": False,
        "platform": "ILLUMINA", "reads": 10, "read_length": 36, "files": [files(f"R{i}") for i in range(5)],
        "attributes": [{"treatment": t, "sex": s} for t, s in (("untreated", "f"),) * 2 + (("drug +", "m"),) * 2] + [None],
        "study": "PRJNA1", "study_title": "Study", "bytes": 100})
    monkeypatch.setattr(config.paths, "output_dir", tmp_path)
    monkeypatch.setattr(public_data, "find_samples", lambda text: table)

    def fake(url_files, sample, directory, reads, received):
        path = public_data.sample_directory(directory, url_files, reads) / f"{sample}.fastq.gz"
        path.parent.mkdir(exist_ok=True)
        path.write_bytes(b"x")
        received(100)
        return path

    monkeypatch.setattr(public_data, "download_sample", fake)
    app = page("project_module", "render_data_upload", sample_metadata=pd.DataFrame({"sample": ["old"]}))
    app.text_input(key="public_accession").set_value("GSE1")
    app = click(app, "Find samples")
    app = click(app, "Import samples")
    # The study says which libraries are small RNA, so the mRNA library is not selected.
    assert app.session_state["project_fastq_names"] == [f"{s}.fastq.gz" for s in "abcd"]
    assert app.session_state["sample_metadata"].to_dict("list") == {
        "sample": list("abcd"), "condition": ["untreated"] * 2 + ["drug"] * 2}
    assert app.session_state["organism"] == "Homo sapiens"
    assert any("4 files loaded" in s.value for s in app.success)
    source = next(s for s in app.selectbox if s.label == "Conditions from")
    app = click(run(source.set_value("No conditions")), "Import samples")
    assert app.session_state["sample_metadata"] is None
    app = click(app, "Clear Project Files")
    assert not list((tmp_path / "imports").iterdir())


def report_of(app):
    """The HTML report made from the state of a page"""
    from modules.reports_module import generate_html_report
    from srnatlas.core.methods import write_methods

    keys = ("methods_log", "de_results", "alignment_results", "count_matrix")
    state = {k: app.session_state[k] for k in keys if k in app.session_state}
    return generate_html_report({**state, "methods": write_methods(state["methods_log"])})


def test_report_describes_the_analysis_that_was_run():
    app = click(page("de_module", "render_de_page"), "Load demo counts")
    app = click(app, "Run ")
    log = app.session_state["methods_log"]
    assert [r["step"] for r in log["de"]["history"]] == ["counting"]
    html = report_of(app)
    assert "GSE47602" in html and "PyDESeq2" in html and "~ " in html
    assert "Bowtie" not in html and "Cutadapt" not in html  # not run here
    state = {k: app.session_state[k] for k in ("methods_log", "de_results", "count_matrix")}
    reports = page("reports_module", "render_reports_page", **state)
    assert any("Differential expression." in m.value for m in reports.markdown)
    click(reports, "Generate Report")
    page("settings_module", "render_settings_page", **state)


def test_results_without_recorded_settings_give_a_note(experiment):
    app = page("reports_module", "render_reports_page", count_matrix=experiment[0])
    assert any("No settings were recorded for counting" in w.value for w in app.warning)


def test_project_keeps_the_methods():
    import json

    from modules.project_module import SAVEABLE_KEYS, deserialize_value, serialize_value

    log = {"data": {"record": {"step": "data", "settings": {"a": None, "b": [{"min_cpm": 1.0}], "type": "x"},
                               "versions": {}, "finished": "1"}, "history": []}}
    assert "methods_log" in SAVEABLE_KEYS
    assert deserialize_value(json.loads(json.dumps(serialize_value(log)))) == log


@needs_tools
def test_alignment_is_repeated_for_new_reads_and_recorded(tmp_path, library):
    fastqs = library
    app = align(alignment_page(fastqs), tmp_path)
    bam = Path(app.session_state["alignment_bam_files"][0])
    first = bam.stat().st_mtime_ns
    assert app.session_state["methods_log"]["alignment"]["record"]["settings"]["commands"]
    again = tmp_path / "again"
    again.mkdir()
    moved = [shutil.copy(f, again) for f in fastqs]  # the same names, trimmed again
    app.session_state["trim_output_files"] = moved
    app = click(run(app), "Start Alignment")
    assert bam.stat().st_mtime_ns != first
    html = report_of(app)
    assert "Bowtie" in html and "bowtie " in html and str(tmp_path) not in html


def test_help_describes_every_page():
    import re

    from modules.help_module import DOCS, split_sections

    guide = split_sections((DOCS / "USER_GUIDE.md").read_text(), 2)
    source = (DOCS.parent / "app" / "main.py").read_text()
    menu = re.findall(r'"([^"]+)"', source.split("options=[")[1].split("]")[0])
    assert [p for p in menu if p not in ("Home", "Help")] == [t for t in split_sections(guide["Pages"], 3) if t]
    app = page("help_module", "render_help_page")
    assert {"Counting", "How do I cite sRNAtlas?"} <= {e.label for e in app.expander}


def test_documented_defaults():
    from config import config
    from modules.help_module import DOCS, split_sections

    table = split_sections((DOCS / "USER_GUIDE.md").read_text(), 2)["Default settings"]
    a, c = config.alignment, config.counting
    for row in (f"Mismatches (`-v`) | {a.mismatches} |", f"Alignments per read (`-k`) | {a.max_alignments} |",
                f"Minimum CPM | {c.min_cpm} in at least {c.min_samples_detected} samples |"):
        assert row in table
    trimming = page("trimming_module", "render_trimming_page")
    value = {s.label: s.value for s in trimming.slider}
    assert f"| {value['Minimum Length']} to {value['Maximum Length']} nt |" in table
    assert f"Quality cutoff | {value['Quality Cutoff (Phred)']} |" in table


def test_project_export_and_save_with_counts_only(experiment):
    import io
    import zipfile

    counts, metadata = experiment
    source = ("import modules, streamlit as st\nfrom modules import project_module as p\n"
              "st.session_state.zip = p.export_project_zip().getvalue()\n"
              "saved = p.create_project_snapshot()\ndel st.session_state['sample_metadata']\n"
              "p.restore_project_snapshot(saved)\n")
    app = AppTest.from_string(source, default_timeout=60)
    for key, value in {"count_matrix": counts, "sample_metadata": metadata, "annotated_counts": None,
                       "de_results": None, "enrichment_results": None}.items():
        app.session_state[key] = value
    run(app)
    names = zipfile.ZipFile(io.BytesIO(app.session_state["zip"])).namelist()
    assert {"results/count_matrix.csv", "config/sample_metadata.csv", "project.srna"} <= set(names)
    assert app.session_state["sample_metadata"].equals(metadata)


@needs_tools
def test_batch_job_from_reads_to_results(tmp_path, monkeypatch):
    """Start a job on the page, wait for it, and open its results on the other pages."""
    import time

    from config import config
    from srnatlas import jobs
    from srnatlas.core.reference_sets import build_reference_set

    pytest.importorskip("snakemake")
    rng = random.Random(6)
    flank, adapter = "ACGTTGCAAGCTTGACCGTA", "TGGAATTCTCGGGTGCCAAGG"
    mirnas = ["".join(rng.choice("ACGT") for _ in range(22)) for _ in range(20)]
    (tmp_path / "hairpin.fa").write_text("".join(f">mir-{i}\n{flank}{m}{flank}\n" for i, m in enumerate(mirnas)))
    (tmp_path / "mature.fa").write_text("".join(f">miR-{i}\n{m}\n" for i, m in enumerate(mirnas)))
    monkeypatch.setattr(config.paths, "reference_dir", tmp_path / "references")
    monkeypatch.setattr(config.paths, "jobs_dir", tmp_path / "jobs")
    build_reference_set("toy", tmp_path / "references" / "sets", tmp_path / "hairpin.fa", tmp_path / "mature.fa")
    files = []
    for sample in ("ctrl_1", "ctrl_2", "drug_1", "drug_2"):
        reads = [m for i, m in enumerate(mirnas) for _ in range(rng.randint(40, 60) * (1 if i or "ctrl" in sample else 4))]
        files.append(tmp_path / f"{sample}.fastq")
        files[-1].write_text("".join(f"@{sample}.{i}\n{r}{adapter}\n+\n{'I' * 43}\n" for i, r in enumerate(reads)))

    app = page("batch_module", "render_batch_page", project_fastq_files=files, project_name="Toy")
    values = {s.label: s.value for s in app.selectbox}
    assert (values["Factor"], values["Reference group"], values["Compared with it"]) == ("condition", "ctrl", "drug")
    app = click(app, "Start job")
    assert any("**Toy** was added" in s.value for s in app.success)
    end = time.time() + 90
    while jobs.list_jobs(tmp_path / "jobs")[0].state in jobs.ACTIVE:
        assert time.time() < end
        time.sleep(0.2)
    app = run(app)
    assert any("✅ Finished" in m.value for m in app.markdown), jobs.list_jobs(tmp_path / "jobs")[0].log()
    app = click(app, "Open results")
    assert app.session_state["de_results"]["results"]["drug_vs_ctrl"]["padj"].idxmin() == "miR-0"
    assert app.session_state["sample_metadata"].to_dict("list") == {
        "sample": [f.stem for f in files], "condition": ["ctrl", "ctrl", "drug", "drug"]}

    state = {k: app.session_state[k] for k in (
        "methods_log", "de_results", "count_matrix", "isomir_counts", "rna_composition", "sample_metadata", "trim_stats",
        "trim_output_files", "alignment_results", "alignment_bam_files", "alignment_reference_set")}
    for module, function in (("trimming_module", "render_trimming_page"), ("alignment_module", "render_alignment_page"),
                             ("counting_module", "render_counting_page"), ("de_module", "render_de_page"),
                             ("unaligned_module", "render_unaligned_page"), ("reports_module", "render_reports_page")):
        page(module, function, **state)
    html = report_of(app)
    assert "Bowtie" in html and "design ~ condition" in html and str(tmp_path) not in html

    click(app, "Yes, delete")
    assert not any(p.is_dir() for p in (tmp_path / "jobs").iterdir())


def test_batch_sample_names_and_factors(tmp_path):
    from modules.batch_module import formula_names, second_reads, stem

    assert [stem(Path(f)) for f in ("a.b.FASTQ.gz", "x_trimmed.fq", "y.fastq")] == ["a.b", "x", "y"]
    headers = {"s_R1_001.fastq.gz": "M1:5 1:N:0", "s_R2_001.fastq.gz": "M1:5 2:N:0", "t_1.fq": "t.1/1", "t_2.fq": "t.1/2",
               "ctrl_1.fastq": "M1:7", "ctrl_2.fastq": "M1:8", "u_2.fq": "M1:9"}  # ctrl: replicates, not a pair
    for name, header in headers.items():
        with (gzip.open if name.endswith("gz") else open)(tmp_path / name, "wt") as out:
            out.write(f"@{header}\nA\n+\nI\n")
    assert [n for n, second in zip(headers, second_reads([tmp_path / n for n in headers])) if second] == [
        "s_R2_001.fastq.gz", "t_2.fq"]
    assert formula_names(["Tissue type", "Tissue.type", "1st", "C", "Sample"]) == {
        "Tissue type": "Tissue_type", "Tissue.type": "Tissue_type_", "1st": "factor_1st", "C": "factor_C",
        "Sample": "factor_Sample"}


def test_batch_reads_only_allowed_folders(tmp_path, monkeypatch):
    from config import config
    from srnatlas.core.reference_sets import ReferenceSet
    from utils import file_handlers

    monkeypatch.setattr(config.paths, "jobs_dir", tmp_path / "jobs")
    (tmp_path / "reads").mkdir()
    (tmp_path / "reads" / "a.fastq").write_text("x")
    sets = [ReferenceSet(tmp_path, {"code": "toy", "name": "Toy", "mirna_source": "x"})]
    monkeypatch.setattr("modules.reference_choice.list_reference_sets", lambda folder: sets)
    monkeypatch.setattr(file_handlers, "_ALLOWED_BASE_DIRS", [tmp_path / "read"])
    app = page("batch_module", "render_batch_page")
    app = run(app.text_input(key="batch_folder").set_value(str(tmp_path / "reads")))
    assert any("may not read it" in e.value for e in app.error)
    monkeypatch.setattr(file_handlers, "_ALLOWED_BASE_DIRS", None)
    monkeypatch.setenv("SRNATLAS_DATA_DIRS", str(tmp_path / "reads"))
    app = run(app)
    assert not app.error and any("Groups are not compared" in i.value for i in app.info)


def test_unaligned_reads(tmp_path):
    reads = tmp_path / "s_unaligned.fq"
    reads.write_text("".join(f"@r{i}\n{s}\n+\n{'I' * 21}\n" for i, s in enumerate(["T" * 21] * 120 + ["A" * 21] * 150 + ["C" * 21] * 9)))
    app = page("unaligned_module", "render_unaligned_page", alignment_results={"s": {"unaligned_file": str(reads)}})
    app = click(app, "List Sequences")
    assert [c["sequence"][0] for c in app.session_state["novel_results"]["candidates"]] == ["T", "A"]


def test_trimming_page_with_umis(tmp_path):
    if not shutil.which("cutadapt"):
        pytest.skip("needs cutadapt")
    rng = random.Random(8)
    umis = ["".join(rng.choice("ACGT") for _ in range(12)) for _ in range(30)]
    reads = [f"TAGCTTATCAGACTGATGTTGAAACTGTAGGCACCATCAAT{u}AGATCGG" for u in umis for _ in range(4)]
    fastq = tmp_path / "s1.fastq"
    fastq.write_text("".join(f"@r{i}\n{r}\n+\n{'I' * len(r)}\n" for i, r in enumerate(reads)))
    app = page("trimming_module", "render_trimming_page", project_fastq_files=[fastq], project_fastq_names=["s1.fastq"],
               trim_input_files=[fastq], trim_use_project_files=True)
    app = run(next(s for s in app.selectbox if s.label == "Adapter Preset").set_value("QIAseq miRNA"))
    assert not app.checkbox(key="trim_umi_use").value  # only when the user asks for it
    app = run(app.checkbox(key="trim_umi_use").check())
    app = click(app, "Run Trimming")
    stats = app.session_state["trim_stats"].iloc[0]
    assert (stats["reads_written"], stats["duplicate_rate"]) == (30, 75)
    chart = next(c.proto.spec for c in app.get("plotly_chart") if "Read Retention" in c.proto.spec)
    assert [bar["name"] for bar in json.loads(chart)["data"]] == ["Passed", "PCR Duplicates", "Too Short"]
    assert "UMIs) of 12 nt after the 3' adapter" in report_of(app).replace("&#x27;", "'")
    with_report = page("reports_module", "render_reports_page", trim_stats=app.session_state["trim_stats"],
                       methods_log=app.session_state["methods_log"])
    click(with_report, "Generate Report")


@needs_tools
def test_trna_fragments_and_pirnas(tmp_path, monkeypatch):
    """From reads to differential expression of tRNA fragments, and back to miRNAs."""
    from config import config
    from modules.project_module import deserialize_value, serialize_value
    from srnatlas.core.reference_sets import build_reference_set

    rng = random.Random(12)

    def rna(n):
        return "".join(rng.choice("ACGT") for _ in range(n))

    mirnas, trnas = [rna(22) for _ in range(6)], [rna(32) + "T" + "GCC" + rna(37) + "CCA" for _ in range(12)]
    pirnas = ["T" + rna(28) for _ in range(20)]
    records = {
        "hairpin": {f"mir-{i}": "ACGTTGCAAGCTTGACC" + m + "GGTACCTTAGCAATCG" for i, m in enumerate(mirnas)},
        "mature": {f"miR-{i}": m for i, m in enumerate(mirnas)},
        "other": {f"tRNA|tRNA-{a}-GCC-1-1": t for a, t in zip(
            "Ala Arg Asn Asp Cys Gln Glu Gly His Ile Leu Lys".split(), trnas)},
        "pirna": {f"piR-{i}": p for i, p in enumerate(pirnas)},
    }
    for kind, sequences in records.items():
        (tmp_path / f"{kind}.fa").write_text("".join(f">{n}\n{s}\n" for n, s in sequences.items()))
    monkeypatch.setattr(config.paths, "reference_dir", tmp_path)
    made = build_reference_set("toy", tmp_path / "sets", **{k: tmp_path / f"{k}.fa" for k in records})
    files = []
    for sample in ("ctrl_1", "ctrl_2", "drug_1", "drug_2"):
        reads = [m for m in mirnas for _ in range(20)] + pirnas
        reads += [t[:33] for i, t in enumerate(trnas) for _ in range(rng.randint(90, 110) * (1 if i or "ctrl" in sample else 6))]
        files.append(tmp_path / f"{sample}.fastq")
        files[-1].write_text("".join(f"@r{i}\n{r}\n+\n{'I' * len(r)}\n" for i, r in enumerate(reads)))

    app = page("alignment_module", "render_alignment_page", trim_output_files=[str(f) for f in files])
    assert not app.checkbox(key="alignment_pirna_option").value
    app = align(run(app.checkbox(key="alignment_pirna_option").check()), tmp_path)
    state = {k: app.session_state[k] for k in ("alignment_bam_files", "alignment_reference_set", "methods_log")}
    metadata = pd.DataFrame({"sample": [f.stem for f in files], "group": ["ctrl", "ctrl", "drug", "drug"]})
    app = click(page("counting_module", "render_counting_page", sample_metadata=metadata, **state), "Count small RNAs")
    assert app.session_state["trna_fragments"]["type"].tolist() == ["5'-half"] * 12
    assert app.session_state["pirna_counts"].shape == (20, 4)
    assert any("Too few reads to tell" in w.value for w in app.warning)
    for key in ("trna_fragments", "pirna_counts", "pirna_check"):  # in a saved project
        saved = deserialize_value(json.loads(json.dumps(serialize_value(app.session_state[key]))))
        pd.testing.assert_frame_equal(saved, app.session_state[key], check_dtype=False, check_names=False)

    app = run(next(s for s in app.selectbox if s.label == "RNAs to analyse").set_value("tRNA fragments, per tRNA and type"))
    assert app.session_state["count_matrix"].shape == (12, 4)
    keys = ("count_matrix", "sample_metadata", "methods_log", "mirna_counts", "trna_fragments", "pirna_counts",
            "pirna_check", "analysed_rnas", "alignment_results")
    state = {k: app.session_state[k] for k in keys if k in app.session_state}
    de = click(page("de_module", "render_de_page", **state), "Run Differential")
    table = de.session_state["de_results"]["results"]["drug_vs_ctrl"]
    assert table["padj"].idxmin() == "Ala-GCC 5'-half"
    html = report_of(de).replace("&#x27;", "'")
    assert "used the counts of tRNA fragments, per tRNA and type" in html

    state.update(de_results=de.session_state["de_results"], methods_log=de.session_state["methods_log"])
    for module, function in (("target_prediction_module", "render_target_prediction_page"), ("enrichment_module", "render_enrichment_page")):
        other = page(module, function, **state)
        assert any("needs miRNAs, but the DE results are of: tRNA" in w.value for w in other.warning)
    click(page("reports_module", "render_reports_page", **state), "Generate Report")

    app = page("counting_module", "render_counting_page", **state)
    app = run(next(s for s in app.selectbox if s.label == "RNAs to analyse").set_value("miRNAs"))
    assert app.session_state["count_matrix"].shape == (6, 4) and app.session_state["de_results"] is None
    assert "de" not in app.session_state["methods_log"]


@needs_tools
def test_databases_page(tmp_path, monkeypatch):
    """The included species need nothing. Older sets can be updated, and own sets deleted."""
    from config import config
    from srnatlas.core.reference_sets import build_reference_set, load_reference_set, outdated, release

    def no_internet(*_, **__):
        raise AssertionError("tried to use the internet")
    monkeypatch.setattr("requests.get", no_internet)
    monkeypatch.setattr(config.paths, "reference_dir", tmp_path)
    app = page("database_module", "render_database_page")
    overview = app.dataframe[0].value.set_index("RNA")
    assert overview.loc["Mature miRNAs", ["Resource", "Human"]].tolist() == ["miRBase 23.1", 2789]
    for code, name in (("hsa", "Human"), ("mmu", "Mouse"), ("dre", "Zebrafish")):  # every sequence is in one row
        assert overview[name].sum() == sum(release()["species"][code]["sequences"].values())
    assert sum("Ready to use" in m.value for m in app.markdown) == 3
    assert [b.label for b in app.button if b.label in ("🔄 Update", "➕ Add piRNAs")] == ["➕ Add piRNAs"] * 2
    assert not (tmp_path / "sets").exists()

    # Choosing a species on the Alignment page makes its set
    app = page("alignment_module", "render_alignment_page", organism="Danio rerio")
    assert app.session_state["reference_set"] == str(tmp_path / "sets" / "dre")
    made = load_reference_set(tmp_path / "sets" / "dre")
    assert app.selectbox(key="alignment_species").options[0] == f"Homo sapiens (sRNAtlas reference {release()['release']})"

    made.other.write_text(">tRNA|old\n" + "ACGT" * 20 + "\n")
    (made.path / "reference.json").write_text(json.dumps({**made.info, "release": None}))
    assert any("earlier version" in i.value for i in page("alignment_module", "render_alignment_page", organism="Danio rerio").info)
    click(page("database_module", "render_database_page"), "🔄 Update")
    assert not outdated(load_reference_set(made.path))

    mature = tmp_path / "own.fa"
    mature.write_text(">x-miR-1\nACGTTGCATGCAAGCTTGACCA\n")
    own = build_reference_set("toy", tmp_path / "sets", hairpin=mature, mature=mature)
    app = page("database_module", "render_database_page")
    assert any("toy" in e.label for e in app.expander)
    click(app, "Yes, delete")
    assert not own.path.exists() and made.path.exists()

    app = run(app.radio(key="own_source").set_value("Species in miRBase"))
    app = click(run(app.text_input(key="other_species_code").set_value("hsa")), "Get from miRBase")
    assert "Choose another name" in app.error[0].value


def new_mirna_result(cutoff=5.0):
    """What srnatlas.results.load_novel returns"""
    row = {"passed": True, "strong": True, "failed": "", "score": 50.0, "mature_sequence": "TCACCGGGTGGAAACTAGCAGT", "star_sequence": "TGCTGGTTTCTTCCACAGTGGTA",
           "mature_arm": "3p", "mature_reads": 315, "star_reads": 20, "samples": 2, "same_start_percent": 100.0,
           "on_arms_percent": 99.5, "overhang_loop": 2, "overhang_end": 2, "paired_percent": 81.8, "base_pairs": 18, "loop_length": 16,
           "same_seed_as": "", "known_hairpin": "", "rfam": "", "location": "2:3020..3081:+", "hairpin_sequence": "T", "structure": "."}
    bad = {**row, "passed": False, "strong": False, "failed": "both_arms, overhang", "star_reads": 0, "overhang_loop": None}
    table = pd.DataFrame([row, bad], index=pd.Index(["candidate-1", "candidate-2"], name="candidate"))
    if cutoff is None:
        table["passed"], table["strong"], table["failed"] = False, False, "score"
    return {
        "summary": {"score_cutoff": cutoff, "hairpins": 2, "passed": int(table["passed"].sum()), "strong": 1, "known_checked": 10, "known_passed": 8,
                    "min_reads": 10, "signal_to_noise": 10, "reads_used": 5000},
        "candidates": table, "counts": pd.DataFrame({"a": [200, 9], "b": [115, 9]}, index=table.index),
        "genome_check": pd.DataFrame({"unexplained_reads": [50], "in_genome": [40], "not_in_genome": [10], "in_genome_percent": [80.0]},
                                     index=pd.Index(["a"], name="sample")),
        "hairpins": {n: f">x\nscore total\t5\nexp     ffMMMM\npri_seq     acgt\naaa_1_x{i}     acgt\t0\n"
                     for i, n in enumerate(table.index)},
    }


def test_new_mirnas_page():
    from modules.project_module import deserialize_value, serialize_value
    from modules.reports_module import generate_new_mirna_section

    empty = page("new_mirna_module", "render_new_mirna_page")
    assert "Batch" in empty.info[0].value
    result = new_mirna_result()
    app = page("new_mirna_module", "render_new_mirna_page", new_mirnas=result)
    assert [m.value for m in app.metric] == ["2", "1", "5", "80%"]
    assert app.success[0].value.startswith("1 candidate passed all checks. Before you call")
    assert app.dataframe[1].value["Rejected because of"].tolist() == ["only one arm, wrong overhang"]
    assert set(app.dataframe[2].value[""]) == {"✅"} and "aaa_1_x0" in app.code[0].value and "score" not in app.code[0].value
    app = run(app.selectbox(key="new_mirna_candidate").set_value("candidate-2"))
    checks = app.dataframe[2].value.set_index("Check")
    assert (checks[""] == "❌").sum() == 2 and "unknown and 2" in checks["Value"].tolist()

    app = page("new_mirna_module", "render_new_mirna_page", new_mirnas=new_mirna_result(cutoff=None))
    assert "no candidate is accepted" in app.warning[0].value and not app.success

    html = generate_new_mirna_section(result)
    assert "of which 1 passed" in html and "TCACCGGGTGGAAACTAGCAGT" in html and generate_new_mirna_section(None) == ""
    saved = deserialize_value(json.loads(json.dumps(serialize_value(result))))
    pd.testing.assert_frame_equal(saved["counts"], result["counts"], check_names=False)
    assert saved["hairpins"] == result["hairpins"]
    assert page("new_mirna_module", "render_new_mirna_page", new_mirnas=saved).metric[1].value == "1"


def test_get_genome_button(tmp_path, monkeypatch):
    from config import config
    from srnatlas import genome_jobs
    from srnatlas.core.reference_sets import only_one

    monkeypatch.setattr(config.paths, "reference_dir", tmp_path)
    monkeypatch.setattr("modules.database_module.check_bowtie_installed", lambda: True)
    monkeypatch.setattr("modules.new_mirna_module.mirdeep_folder", lambda: None)
    started = []
    monkeypatch.setattr(genome_jobs, "start_genome", lambda code, root, threads: started.append((code, root)))

    def buttons(app):
        return {b.key.removeprefix("get_genome_"): b.disabled for b in app.button if b.label == "⬇️ Get genome"}

    app = page("database_module", "render_database_page")
    assert buttons(app) == {"hsa": False, "mmu": False, "dre": False}
    assert any("miRDeep2, which was not found" in e.label for e in app.expander)
    run(app.button(key="get_genome_dre").click())
    assert started == [("dre", tmp_path / "genomes")]

    genomes = tmp_path / "genomes"
    genomes.mkdir()
    with only_one(genomes / ".dre.run"):  # as the program does while it runs
        (genomes / ".dre.log").write_text("INFO Downloading the zebrafish genome\nINFO Downloaded 35% of 410 MB\n")
        app = page("database_module", "render_database_page")
        assert buttons(app) == {"hsa": True, "mmu": True}  # one at a time
        assert [b.key for b in app.button if "Stop" in b.label] == ["stop_genome_dre"]
        assert genome_jobs.genome_state("dre", genomes)[:3] == ("running", "Downloaded 35% of 410 MB", 35)
        with open(genomes / ".dre.log", "a") as log:
            log.write("INFO Building the index. This can take an hour\nINFO Building Bowtie index: bowtie-build x y\n")
        app = page("database_module", "render_database_page")
        assert "Building the index. This can take an hour." in [c.value for c in app.caption]
    assert any("interrupted" in w.value for w in page("database_module", "render_database_page").warning)
    (genomes / ".dre.log").write_text("INFO Downloading\nsrnatlas genome: No space\n")
    assert any("No space" in e.value for e in page("database_module", "render_database_page").error)
    with only_one(genomes / ".dre.lock"):
        app = page("database_module", "render_database_page")
        assert any("by a batch job" in m.value for m in app.markdown) and "dre" not in buttons(app)


def test_option_to_look_for_new_mirnas(tmp_path, monkeypatch):
    """Needs miRDeep2, and a genome that is there or can be downloaded."""
    from config import config
    from srnatlas.core.genomes import prepare_genome
    from srnatlas.core.reference_sets import ReferenceSet

    monkeypatch.setattr(config.paths, "reference_dir", tmp_path)
    source = ("from pathlib import Path\nimport streamlit as st\nfrom srnatlas.core.reference_sets import ReferenceSet\n"
              "from modules.new_mirna_module import new_mirna_option\n"
              "st.session_state.answer = new_mirna_option(ReferenceSet(Path('x'), {'code': st.session_state.code}), 'option')\n")

    def option(code):
        app = AppTest.from_string(source, default_timeout=60)
        app.session_state["code"] = code
        return run(app)

    monkeypatch.setattr("modules.new_mirna_module.mirdeep_folder", lambda: None)
    app = option("hsa")
    assert app.checkbox(key="option").disabled and "mirdeep2" in app.code[0].value and app.session_state["answer"] is None
    monkeypatch.setattr("modules.new_mirna_module.mirdeep_folder", lambda: Path("/somewhere"))
    assert not option("rno").checkbox  # no genome
    app = run(option("hsa").checkbox(key="option").check())
    assert app.session_state["answer"] == {"genome": str(tmp_path / "genomes/hsa")} and "downloads the genome" in app.info[0].value

    (tmp_path / "g.fa").write_text(">1\n" + "ACGTTGCA" * 50 + "\n")
    prepare_genome("rno", tmp_path / "genomes", tmp_path / "g.fa")
    app = run(option("rno").checkbox(key="option").check())
    assert app.session_state["answer"] == {"genome": str(tmp_path / "genomes/rno")} and not app.info
    databases = page("database_module", "render_database_page")
    assert any("400" in m.value or "0 million bases" in m.value for m in databases.markdown)
    click(databases, "Yes, delete")
    assert not (tmp_path / "genomes/rno").exists()
