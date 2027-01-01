"""The methods text says what was run, with the settings of that run."""

import re
from pathlib import Path

from srnatlas.core.methods import (
    REFERENCES, WRITERS, logged_commands, methods_html, methods_markdown, short_command, tool_version, write_methods,
)

SELECTION = {"comparison": "drug_vs_control", "max_fdr": 0.05, "min_lfc": 1, "direction": "Up-regulated"}
SET = {"name": "Human", "mirna_source": "miRBase 23.1", "created": "2026-01-01",
       "sequences": {"hairpin": 1900, "mature": 2600, "tRNA": 400, "rRNA": 5},
       "sources": [{"name": "Ensembl ncRNA", "address": "https://ftp.ensembl.org/pub/release-116/x.fa.gz",
                    "retrieved": "2026-01-01", "sha256": "ab" * 32}]}
SETTINGS = {
    "data": {"source": "repository", "studies": ["GSE1"], "organism": "Homo sapiens", "reads_per_sample": None,
             "paired": False, "samples": {"a": "SRR1", "b": "SRR2+SRR3"}},
    "qc": {"files": 2, "reads": 100_000, "contamination_reads": 50_000},
    "trimming": {"kit": "Illumina TruSeq", "adapter_3": "TGGAATTC", "adapter_5": None, "error_rate": 0.1,
                 "quality_cutoff": 20, "min_length": 18, "max_length": 35, "trim_n": True, "discard_untrimmed": True,
                 "umi": "after_adapter", "umi_length": 12, "umi_reads": 900, "umi_molecules": 800,
                 "files": 2, "reads_in": 1000, "reads_out": 800, "commands": ["cutadapt -a TGGAATTC a.fastq.gz"]},
    "alignment": {"reference_set": SET, "reference": "", "mismatches": 1, "max_alignments": 50, "suppress_multi": 0,
                  "report_all": False, "best_mode": True, "strata": True, "forward_only": True, "samples": 2,
                  "reads_in": 800, "reads_aligned": 400, "commands": []},
    "post_qc": {"files": 2},
    "counting": {"source": "reference set", "features": 300, "samples": 2, "max_5p": 2, "max_3p": 3,
                 "trna": {"fragments": 50, "reads": 900}, "analysed": "piRNAs",
                 "pirna": {"pirnas": 7, "reads": 80, "check": {"a": ["piRNAs present", 70.0]}}},
    "filtering": {"filters": [{"min_cpm": 1.0, "min_samples": 2, "before": 300, "after": 200}]},
    "de": {"factor": "condition", "covariate": "batch", "comparisons": ["drug_vs_control"], "failed": [], "alpha": 0.01,
           "global_fdr": True, "features": 200, "groups": {"drug": ["b"], "control": ["a"]}},
    "targets": {"method": "targetscan", "label": "TargetScanHuman 8.0", "score": "Total context++ score",
                "max_score": -0.2, "mirnas": 3, "targets": 40, "selection": SELECTION},
    "enrichment": {"input": {"kind": "targets", "mirnas": ["miR-1"], "selection": SELECTION}, "genes": 40,
                   "organism": "hsapiens", "sources": ["GO:BP", "KEGG"], "threshold": 0.05, "recognised": 39,
                   "background": 12000, "targetscan_background": True, "data_version": "e113"},
    "isomirs": {"files": 2, "min_reads": 10},
    "arms": {"pairs": 12, "test": "drug", "reference": "control", "factor": "condition"},
    "novel": {"min_length": 18, "max_length": 25, "min_reads": 10, "files": 2, "prefer_u": True},
    "new_mirnas": {
        "samples": 4, "reads_used": 3_000_000, "score_cutoff": 4.0, "signal_to_noise": 10, "min_reads": 10, "hairpins": 120, "passed": 3, "strong": 1,
        "known_checked": 300, "known_passed": 200, "genome": {
            "name": "Homo sapiens", "assembly": "GRCh38, Ensembl 116", "address": "https://ftp.ensembl.org/genome.fa.gz",
            "retrieved": "2027-01-01", "sha256": "abc"}},
}


def entry(step, time="1", history=(), **changes):
    return {"record": {"step": step, "settings": {**SETTINGS[step], **changes}, "finished": time,
                       "versions": {"sRNAtlas": "1.4.0", "cutadapt": "5.0"}}, "history": list(history)}


def everything():
    log, history = {}, []
    for step in WRITERS:
        log[step] = entry(step, history=history if step in ("trimming", "alignment", "counting", "filtering", "de") else ())
        if step in ("data", "trimming", "alignment", "counting", "filtering"):
            history = [*history, log[step]["record"]]
    return log


def test_every_step_is_described():
    methods = write_methods(everything())
    assert len(methods.sections) == len(WRITERS) == len(SETTINGS)
    text = methods_markdown(methods)
    assert not re.search(r"\[\[|\]\]|None|  +\S", text.split("## Settings")[0])
    for part in ("TGGAATTC", "Cutadapt 5.0", "release 116", "miRBase 23.1", "~ batch + condition", "below 0.01",
                 "SRR2+SRR3", "80.0%", "(UMIs) of 12 nt after the 3' adapter", "removed 11.1% of", "1 mismatch.", "g:SCS", "e113", "cutadapt -a TGGAATTC a.fastq.gz"):
        assert part in text, part
    assert not methods.notes


def test_references_are_numbered_in_order_of_use():
    methods = write_methods(everything())
    numbers = [int(n) for s in methods.sections for c in re.findall(r"\[([\d,]+)\]", s.text) for n in c.split(",")]
    first_use = list(dict.fromkeys(numbers))
    assert first_use == list(range(1, len(methods.references) + 1))
    assert set(methods.references) <= set(REFERENCES.values())


def test_repeated_step_does_not_change_earlier_results():
    log = {"trimming": entry("trimming")}
    log["alignment"] = entry("alignment", "2", [log["trimming"]["record"]])
    log["trimming"] = entry("trimming", "3", min_length=25)
    text = methods_markdown(write_methods(log))
    assert "Reads of 18 to 35 nt" in text and "25 to 35" not in text


def test_notes():
    log = {"counting": entry("counting", "3"), "de": entry("de", "4", [entry("counting", "3")["record"]])}
    log["targets"] = entry("targets", "2", [entry("de", "1")["record"]])
    methods = write_methods(log, ["alignment"])
    assert "Target prediction used an earlier run of differential expression" in methods.notes[0]
    assert "No settings were recorded for alignment" in methods.notes[1]


def test_only_what_was_done():
    log = {"counting": entry("counting", source="upload")}
    log["de"] = entry("de", "2", [log["counting"]["record"]], covariate=None)
    methods = write_methods(log)
    assert [s.title for s in methods.sections] == ["Read counts", "Differential expression"]
    assert "outside sRNAtlas" in methods.sections[0].text and "Bowtie" not in methods_markdown(methods)
    assert write_methods({}).sections == []


def test_html_is_escaped():
    html = methods_html(write_methods({"data": entry("data", studies=["<script>x"], samples={"<b>": "R1"})}))
    assert "<script>" not in html and "<b>" not in html and "&lt;script&gt;" in html


def test_commands_have_no_directories(tmp_path):
    assert short_command(["cutadapt", "-o", "/home/me/a b.fq", "x.fq"]) == "cutadapt -o 'a b.fq' x.fq"
    log = tmp_path / "s.log"
    log.write_text("Command: bowtie -v 1 /home/me/idx/hairpin | samtools view\nother\n")
    assert logged_commands(log) == ["bowtie -v 1 hairpin | samtools view"]
    assert logged_commands(Path("missing.log")) == []


def test_tool_version():
    assert re.match(r"\d+\.\d+", tool_version("pandas")) and tool_version("no-such-tool") == "unknown"
