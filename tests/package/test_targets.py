"""Targets and annotation of miRNAs. No network."""

import io
import shutil
import sys
import types
import zipfile

import pandas as pd
import pytest

from srnatlas.core import enrichment, targets
from srnatlas.core.mirnas import annotate_mirnas, mature_sequences, species_code

MIR210 = "CUGUGCGUGUGACAGCGGCUGA"  # seed UGUGCGU


def test_seed_site_types():
    utrs = {
        "8mer": "CCCC" + "ACGCACA" + "A" + "CCCC",
        "m8": "CCCC" + "ACGCACA" + "G" + "CCCC",
        "A1": "CCCC" + "GCGCACA" + "A" + "CCCC",
        "6mer": "CCCC" + "GCGCACA" + "G" + "CCCC",
        "three_prime_end_only": "CCCC" + "UCAGCCGC" + "CCCC",
        "dna": "ccccacgcacaacccc".replace("u", "t"),
    }
    found = targets.seed_sites({"miR-210": MIR210}, utrs).set_index("Target")
    assert found.Site.to_dict() == {"8mer": "8mer", "m8": "7mer-m8", "A1": "7mer-A1", "dna": "8mer"}
    assert found.loc["8mer", ["Start", "End"]].tolist() == [5, 12]
    assert found.loc["A1", ["Start", "End"]].tolist() == [6, 12]


def test_miranda_output():
    text = (">m210\tutr1\t200.00\t-50.01\t2 21\t19 40\t19\t100.00%\t100.00%\n"
            ">>m210\tutr1\t200.00\t-50.01\t200.00\t-50.01\t1\t22\t54\t 19\n")
    row, = targets.parse_miranda(text).to_dict("records")
    assert (row["Target"], row["Energy"], row["Target_Start"], row["Target_End"]) == ("utr1", -50.01, 19, 40)
    assert targets.parse_miranda("").empty


@pytest.mark.skipif(shutil.which("miranda") is None, reason="needs miRanda")
def test_miranda_finds_a_perfect_site():
    site = MIR210[::-1].translate(str.maketrans("ACGU", "UGCA"))
    utrs = {"yes": "A" * 20 + site + "A" * 20, "no": "A" * 60}
    assert targets.run_miranda({"miR-210": MIR210}, utrs).Target.tolist() == ["yes"]


def test_targetscan(tmp_path, monkeypatch):
    columns = ["Transcript ID", "Gene Symbol", "miRNA family", "Species ID", "Total num conserved sites",
               "Cumulative weighted context++ score"]
    rows = [["ENST1.2", "STRONG", "UGUGCGU", 9606, 2, "-0.9"], ["ENST2.1", "WEAK", "UGUGCGU", 9606, 1, "-0.05"],
            ["ENST3.1", "MOUSE", "UGUGCGU", 10090, 1, "-0.9"], ["ENST4.1", "OTHER", "GAGGUAG", 9606, 1, "-0.5"],
            ["ENST5.1", "NOSCORE", "UGUGCGU", 9606, 1, "NULL"]]
    packed = io.BytesIO()
    with zipfile.ZipFile(packed, "w") as archive:
        archive.writestr("t.txt", pd.DataFrame(rows, columns=columns).to_csv(sep="\t", index=False))
    response = types.SimpleNamespace(content=packed.getvalue(), raise_for_status=lambda: None)
    monkeypatch.setattr(targets.requests, "get", lambda *a, **k: response)
    targets.download_targetscan("hsa", tmp_path)
    monkeypatch.setattr(targets.requests, "get", None)  # downloaded once
    targets.download_targetscan("hsa", tmp_path)
    table = targets.load_targetscan("hsa", tmp_path)
    assert table.Gene_ID.tolist() == ["ENST1", "ENST2", "ENST4"]
    found = targets.targetscan_targets({"miR-210": MIR210.replace("U", "T"), "none": "A" * 22}, table)
    assert found[["miRNA", "Target"]].values.tolist() == [["miR-210", "STRONG"]]


def test_mirna_annotation():
    names = ["hsa-miR-210-3p", "hsa-let-7a-5p", "hsa-miR-0-5p"]
    assert species_code(names) == "hsa" and species_code(["TP53", "MYC"]) is None
    assert set(mature_sequences(names)) == set(names[:2])
    table = annotate_mirnas(names).set_index("full_id")
    assert table.loc["hsa-miR-210-3p", ["seed", "hairpins"]].tolist() == ["UGUGCGU", "hsa-mir-210"]
    assert table.loc["hsa-let-7a-5p", "hairpins"].count("hsa-let-7a-") == 3
    assert annotate_mirnas(["TP53"]).empty


def test_unknown_genes_are_an_error(monkeypatch):
    class Profiler:
        def __init__(self, **kwargs):
            pass

        def profile(self, query, **kwargs):
            self.meta = {"genes_metadata": {"failed": [g for g in query if "miR" in g]}}
            return pd.DataFrame()

    monkeypatch.setitem(sys.modules, "gprofiler", types.SimpleNamespace(GProfiler=Profiler))
    result = enrichment.run_gprofiler_enrichment(["hsa-miR-210-3p"])
    assert result["status"] == "error" and "none of these genes" in result["error"]
    assert enrichment.run_gprofiler_enrichment(["hsa-miR-210-3p", "TP53"])["recognised"] == 1
