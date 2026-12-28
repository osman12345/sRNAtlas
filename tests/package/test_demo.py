"""Demo data: download, sample table and comparison with the publication. No network."""

import gzip
import hashlib

import pytest

from srnatlas.config import load_config
from srnatlas.core import demo
from srnatlas.core.differential import run_pydeseq2_analysis


@pytest.fixture
def server(monkeypatch):
    """Answers part requests from small made-up runs."""
    files, runs = {}, {}
    for number, (sample, (run, _)) in enumerate(demo.RUNS.items()):
        reads = "".join(f"@r{i}\nACGT{'ACGT'[number]}\n+\nIIIII\n" for i in range(50)).encode()
        content = gzip.compress(reads)
        files[run] = content + bytes(1000 - len(content))
        runs[sample] = (run, hashlib.sha256(b"".join(reads.splitlines(True)[:40])).hexdigest())
    monkeypatch.setattr(demo, "RUNS", runs)
    monkeypatch.setattr(demo, "READS", 10)
    monkeypatch.setattr(demo, "PART", 300)
    monkeypatch.setattr(demo, "COMPRESSED", 1000)
    monkeypatch.setattr(demo, "_fetch", lambda url, a, b: files[url.split("/")[-2]][a:b + 1])
    return files


def test_download(tmp_path, server, monkeypatch):
    paths = demo.download_demo(tmp_path)
    assert list(paths) == list(demo.RUNS)
    assert all(gzip.open(p, "rt").read().count("@r") == 10 for p in paths.values())
    monkeypatch.setattr(demo, "_fetch", None)  # files that are there are not downloaded again
    assert demo.download_demo(tmp_path) == paths


def test_wrong_data_is_refused(tmp_path, server):
    server["SRR873382"] = server["SRR873383"]
    with pytest.raises(RuntimeError, match="differs"):
        demo.download_demo(tmp_path)
    assert list(tmp_path.iterdir()) == []


def test_project_for_the_command_line(tmp_path, server):
    reference = tmp_path / "hsa"
    reference.mkdir()
    for name in ("hairpin.fa", "mature.fa", "reference.json"):
        (reference / name).write_text("{}")
    config = load_config(demo.write_demo_project(tmp_path / "demo", reference))
    assert config["trimming"]["adapter"] == demo.ADAPTER
    with pytest.raises(ValueError, match="already exists"):
        demo.write_demo_project(tmp_path / "demo", reference)


def test_counts_agree_with_the_paper():
    counts = demo.demo_counts()
    assert demo.is_demo(counts.columns)
    result = run_pydeseq2_analysis(
        counts, demo.demo_metadata().set_index("sample"), "~condition",
        [("condition", demo.TEST_LEVEL, demo.REFERENCE_LEVEL)])
    assert result["status"] == "success", result["error"]
    table = demo.compare_with_paper(next(iter(result["results"].values())), counts).set_index("mirna")
    assert len(table) == 68
    enough = table[table.reads >= 100]
    assert len(enough) >= 20 and enough.same_direction.all()
    assert enough.paper_log2.corr(enough.log2FoldChange) > 0.95
    assert table.loc["hsa-miR-210-3p", "log2FoldChange"] == pytest.approx(1.99, abs=0.3)
    assert table.loc["hsa-miR-4521-5p", "log2FoldChange"] < 0
