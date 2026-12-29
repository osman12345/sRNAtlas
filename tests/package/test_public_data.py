"""Import from public repositories, with made-up answers of the archives."""

import gzip
import hashlib
from concurrent.futures import ThreadPoolExecutor

import pytest

from srnatlas.core import public_data


def reads(start, n):
    return "".join(f"@r{i}\nACGTACGT\n+\nIIIIIIII\n" for i in range(start, start + n)).encode()


def run(name, experiment, title, content=b"", **other):
    files = {f"ftp.sra.ebi.ac.uk/vol1/{name}{mate}.fastq.gz": c for mate, c in
             (content if isinstance(content, dict) else {"": content}).items()}
    return {"run_accession": name, "experiment_accession": experiment, "sample_accession": "SAMN1", "sample_alias": "GSM1", "sample_title": title,
            "scientific_name": "Homo sapiens", "library_strategy": "miRNA-Seq", "library_layout": "SINGLE",
            "instrument_platform": "ILLUMINA", "read_count": "50", "base_count": "400",
            "fastq_ftp": ";".join(files), "fastq_bytes": ";".join(str(len(c)) for c in files.values()),
            "fastq_md5": ";".join(hashlib.md5(c).hexdigest() for c in files.values()),
            "study_accession": "PRJNA1", "study_title": "Study", "content": files, **other}


@pytest.fixture
def archive(monkeypatch):
    """Two runs of one library, a library with the same title, and a pair."""
    # Two gzip members in one file, as some archives write them.
    runs = [run("SRR000001", "SRX000001", "liver, 1", gzip.compress(reads(0, 30)) + gzip.compress(reads(30, 20))),
            run("SRR000002", "SRX000001", "liver, 1", gzip.compress(reads(50, 50))),
            run("SRR000003", "SRX000002", "Liver 1", gzip.compress(reads(0, 50))),
            run("SRR000004", "SRX000003", "Human sample from Homo sapiens", sample_alias="kidney/A",
                content={"": b"orphans", "_1": gzip.compress(reads(0, 50)), "_2": b"mate"}, library_layout="PAIRED",
                base_count="800")]
    files = {"https://" + url: c for r in runs for url, c in r["content"].items()}
    monkeypatch.setattr(public_data, "PART", 100)
    monkeypatch.setattr(public_data, "_runs", lambda endpoint, **query: runs)
    monkeypatch.setattr(public_data, "_attributes", lambda sample: {"treatment": sample})
    monkeypatch.setattr(public_data, "fetch_part", lambda url, a, b: files[url][a:b + 1])
    return files


def test_one_row_for_every_library(archive):
    table = public_data.find_samples("PRJNA1").set_index("experiment")
    assert table["sample"].to_dict() == {
        "SRX000001": "liver_1_SRX000001", "SRX000002": "Liver_1_SRX000002", "SRX000003": "kidney_A"}
    assert table["reads"].to_dict() == {"SRX000001": 100, "SRX000002": 50, "SRX000003": 50}
    assert set(table["read_length"]) == {8}
    assert table["attributes"].tolist() == [{"treatment": "SAMN1"}] * 3
    assert [f["run"] for f in table.loc["SRX000001", "files"]] == ["SRR000001", "SRR000002"]
    pair = table.loc["SRX000003"]
    assert pair["paired"] and pair["files"][0]["url"].endswith("SRR000004_1.fastq.gz")


@pytest.mark.parametrize("limit, expected", [(None, 100), (10, 10), (40, 40), (70, 70), (500, 100)])
def test_download(archive, tmp_path, monkeypatch, limit, expected):
    files = public_data.find_samples("PRJNA1").set_index("experiment").loc["SRX000001", "files"]
    sizes = []
    path = public_data.download_sample(files, "liver", tmp_path, limit, sizes.append)
    assert gzip.decompress(path.read_bytes()) == reads(0, expected)
    if not limit:
        assert sum(sizes) == public_data.download_size(files) == sum(f["bytes"] for f in files)

    monkeypatch.setattr(public_data, "fetch_part", None)  # a file that is there is not downloaded again
    renamed = public_data.download_sample(files, "../new name", tmp_path, limit)
    assert renamed == path.with_name("new_name.fastq.gz") and renamed.is_file() and not path.exists()


def test_only_the_expected_part_is_fetched_ahead(monkeypatch):
    asked = []
    monkeypatch.setattr(public_data, "PART", 100)
    monkeypatch.setattr(public_data, "fetch_part", lambda url, a, b: asked.append(a) or bytes(b + 1 - a))
    with ThreadPoolExecutor(1) as pool:
        parts = public_data._parts({"url": "", "bytes": 1050}, pool, lambda n: None, 250)
        next(parts), next(parts), next(parts)
        assert asked == [0, 100, 200]
        assert sum(map(len, parts)) == 750 and asked[-1] == 1000


def test_damaged_download_is_refused(archive, tmp_path, monkeypatch):
    files = public_data.find_samples("PRJNA1").set_index("experiment").loc["SRX000002", "files"]
    monkeypatch.setattr(public_data, "fetch_part", lambda url, a, b: b"x" * (b + 1 - a))
    for limit in (None, 10):
        with pytest.raises(RuntimeError, match="SRR000003"):
            public_data.download_sample(files, "liver", tmp_path, limit)
    assert not [p for p in tmp_path.rglob("*") if p.is_file()]


def test_size_of_first_reads():
    files = [{"bytes": 1000, "reads": 100}, {"bytes": 500, "reads": 100}]
    assert [public_data.download_size(files, n) for n in (None, 50, 100, 150, 900)] == [1500, 500, 1000, 1250, 1500]


def test_accessions():
    assert public_data.parse_accessions(" gse47602, SRR873382\nE-MTAB-6814;GSE47602 ") == [
        "GSE47602", "SRR873382", "E-MTAB-6814"]
    for text in ("", "hello", 'GSE1" OR run_accession="*', "SRR1"):
        with pytest.raises(ValueError):
            public_data.parse_accessions(text)


def test_nothing_found(monkeypatch):
    monkeypatch.setattr(public_data, "_runs", lambda *a, **k: [])
    with pytest.raises(LookupError, match="PRJNA1"):
        public_data.find_samples("PRJNA1")


def test_grouped_geo_series(monkeypatch):
    """The archive knows only the project, which also holds samples of other series."""
    class Answer:
        status_code = 200

        def json(self):
            return {"result": {"200000005": {"accession": "GSE5", "bioproject": "PRJNA1", "extrelations": [],
                                             "samples": [{"accession": "GSM1"}]}}}

    project = [run("SRR000001", "SRX000001", "in"), run("SRR000002", "SRX000002", "out", sample_alias="GSM2")]
    monkeypatch.setattr(public_data, "_get", lambda *a, **k: Answer())
    monkeypatch.setattr(public_data, "_runs", lambda endpoint, **q: project if q.get("accession") == "PRJNA1" else [])
    assert public_data.find_samples("GSE5")["sample"].tolist() == ["in"]
