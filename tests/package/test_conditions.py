"""Conditions detected from metadata and titles as they are in real studies."""

from srnatlas.core.conditions import NAMES, describes_experiment, from_names, suggest_conditions


def best(titles, attributes):
    return next(iter(suggest_conditions(titles, attributes).items()), None)


def test_factors_are_combined():  # GSE47602
    titles = [f"MCF7_{c}_microRNAseq_rep{i}" for c in ("Normoxia", "Hypoxia_16h", "Hypoxia_48h") for i in (1, 2)]
    attributes = [{"source_name": "MCF-7 cells", "treatment": t, "time": h, "cell line": "MCF7"}
                  for t, h in (("21 percent Oxygen", "48h"), ("1 percent Oxygen", "16h"), ("1 percent Oxygen", "48h"))
                  for _ in range(2)]
    found = suggest_conditions(titles, attributes)
    assert list(found) == ["treatment + time", "treatment", "time", NAMES]
    assert found["treatment + time"][::2] == ["21_percent_Oxygen_48h", "1_percent_Oxygen_16h", "1_percent_Oxygen_48h"]
    assert found[NAMES][::2] == ["Normoxia", "Hypoxia_16h", "Hypoxia_48h"]


def test_replicates_are_not_split():
    """Three cell lines in every group are its replicates."""
    attributes = [{"disease": d, "cell line": f"{d}{i}", "sex": s} for d in "AB" for i, s in enumerate("mfm")]
    assert best(list("uvwxyz"), attributes) == ("disease", ["A"] * 3 + ["B"] * 3)


def test_names_when_metadata_do_not_differ():  # PRJNA810971: "tmp" is a running number
    titles = ["control1", "control2", "retinoic acid1", "retinoic acid2"]
    attributes = [{"tissue": "small intestine", "tmp": str(i), "isolate": "miss"} for i in range(4)]
    assert best(titles, attributes) == (NAMES, ["control"] * 2 + ["retinoic_acid"] * 2)
    assert best(titles, [{}] * 4)[0] == NAMES


def test_attributes_without_a_value_for_every_sample_are_not_used():
    attributes = [{"treatment": t} for t in ("drug", "drug", "not applicable", "missing: control sample")]
    assert best(list("abcd"), attributes) is None


def test_sex_is_only_offered():  # PRJEB51173
    source, labels = best(["T1DM_11A", "T1DM_12B", "T1DM_13C"], [{"sex": s} for s in "MMF"])
    assert (source, labels) == ("sex", ["M", "M", "F"])
    assert not describes_experiment(source)
    assert describes_experiment("treatment + time") and describes_experiment(NAMES)


def test_names():
    assert from_names(["leaves, 0 h, rep1 (miRNA-seq)", "leaves, 0 h, rep2 (miRNA-seq)",
                       "leaves, 24 h, rep1 (miRNA-seq)", "leaves, 24 h, rep2 (miRNA-seq)"]) == ["0", "0", "24", "24"]
    assert from_names(["infected saliva - biol repl 1", "infected saliva - biol repl 2",
                       "uninfected saliva - biol repl 1"]) == ["infected", "infected", "uninfected"]
    # The day is not a replicate number.
    assert from_names(["rep1 day 3", "rep2 day 3", "rep1 day 7", "rep2 day 7"]) == ["3", "3", "7", "7"]
    assert from_names(["Sample 1", "Sample 2"]) == from_names(["liver", "kidney"]) == []


def test_groups_stay_apart_when_only_a_sign_differs():
    assert best(list("abcd"), [{"treatment": t} for t in ("HU+", "HU+", "HU-", "HU-")])[1] == ["HU+", "HU+", "HU-", "HU-"]
