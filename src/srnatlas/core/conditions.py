"""Suggests the condition of every sample from its metadata or its name."""

import re
from collections import Counter
from typing import Dict, List, Sequence

# Attributes that describe what was compared, the most telling first.
EXPERIMENTAL = (
    "treatment", "treated with", "agent", "compound", "drug", "stimulus", "exposure", "infection", "infect", "dose",
    "concentration", "growth condition", "condition", "group", "genotype", "genotype/variation", "variation",
    "transfection", "phenotype", "disease", "disease state", "disease status", "health state", "diagnosis",
    "subject status", "status", "tumor stage", "stress", "diet", "time", "time point", "timepoint",
    "sampling time point", "developmental stage", "dev stage", "development stage", "stage", "tissue",
    "organism part", "tissue type", "cell type", "cell line", "strain", "cultivar", "ecotype", "source name", "fraction",
)
# These differ between the people or animals of most studies, whatever the study compares.
BACKGROUND = ("age", "sex", "gender", "ethnicity", "race", "bmi")
# Labels, dates and places.
IGNORED = re.compile(
    r"title|name$|\bids?\b|alias|description|organism|replicate|\brep\b|isolate|provider|collect|geo loc|"
    r"lat lon|date|contact|e-?mail|laborator|submi|individual|subject|donor|patient|batch|accession|project|barcode|"
    r"taxon|checklist|model|package|material|tmp|\brin\b|quality|instrument|protocol|url|sample")
MISSING = re.compile(r"(missing|not (applicable|collected|provided|available|determined)|n/?a|none|miss|unknown|-)?(:.*)?",
                     re.IGNORECASE)

NAMES = "Sample names"


def _label(text: str) -> str:
    return re.sub(r"[^A-Za-z0-9.-]+", "_", text).strip("_-.")[:60]


def _groups(values: Sequence) -> int:
    """Number of groups, or 0 when there is nothing to compare."""
    groups = len(set(values))
    return groups if 1 < groups < len(values) else 0


def _alone(values: Sequence) -> int:
    return sum(n == 1 for n in Counter(values).values())


def _labels(values: Sequence) -> List[str]:
    """Labels without special characters, unless that would make two groups the same."""
    texts = [" ".join(v) if isinstance(v, tuple) else v for v in values]
    labels = [_label(t) for t in texts]
    return labels if len(set(labels)) == len(set(texts)) and all(labels) else texts


def _factors(attributes: Sequence[Dict[str, str]]) -> Dict[str, List[str]]:
    """Attributes that are known for every sample and split the samples into groups."""
    tables = [{re.sub(r"[_\s]+", " ", k).strip().lower(): str(v).strip() for k, v in a.items()} for a in attributes]
    factors: Dict[str, List[str]] = {}
    for name in dict.fromkeys(k for t in tables for k in t):
        values = [t.get(name, "") for t in tables]
        if (name in EXPERIMENTAL or not IGNORED.search(name)) and _groups([v.lower() for v in values]) \
                and not any(MISSING.fullmatch(v) for v in values):
            factors[name] = values
    return factors


def _combine(factors: Dict[str, List[str]]) -> Dict[str, List]:
    """The first factor, split by the others as long as that leaves no more samples without a replicate."""
    names: List[str] = []
    values: List = []
    for name, added in factors.items():
        split = [(*v, a) for v, a in zip(values, added)] if names else [(a,) for a in added]
        if not names or (_groups(split) > _groups(values) and _alone(split) <= _alone(values)):
            names, values = [*names, name], split
    return {" + ".join(names): values} if names else {}


def from_names(titles: Sequence[str]) -> List[str]:
    """Sample names without the replicate number and the words they all share, or an empty list."""
    titles = [re.sub(r"\s*[\[(][^\])]*(seq|rna)[^\])]*[\])]\s*$", "", t, flags=re.IGNORECASE) for t in titles]
    replicate = re.compile(r"(?<![A-Za-z])(biol\w*|tech\w*)?[\s_.-]*(replicate|repl|rep)[\s_.#-]*(\d+|[A-Za-z])(?![A-Za-z0-9])",
                           re.IGNORECASE)
    if any(replicate.search(t) for t in titles):
        names = [replicate.sub("", t) for t in titles]
    else:
        names = [re.sub(r"[\s_.#-]*\d+$", "", t) for t in titles]
    words = [[w for w in re.split(r"[\s_,;:]+", n) if w.strip("-.")] for n in names]
    for end in (0, -1):
        while all(len(w) > 1 for w in words) and len({w[end].lower() for w in words}) == 1:
            for w in words:
                w.pop(end)
    groups = ["_".join(w) for w in words]
    return groups if _groups(groups) and all(groups) else []


def describes_experiment(source: str) -> bool:
    """Whether a suggestion can be used without asking: not one such as sex or an unknown attribute."""
    return source == NAMES or all(name in EXPERIMENTAL for name in source.split(" + "))


def suggest_conditions(titles: Sequence[str], attributes: Sequence[Dict[str, str]]) -> Dict[str, List[str]]:
    """Possible conditions of the samples, the best first: ``{where they come from: one label per sample}``.

    Metadata about the experiment come first, then the sample names, then other
    metadata such as age or sex, which often have nothing to do with the question.
    """
    factors = _factors(attributes)
    known = {n: factors[n] for n in EXPERIMENTAL if n in factors}
    other = {n: v for n, v in factors.items() if n not in known and n not in BACKGROUND}
    background = {n: factors[n] for n in BACKGROUND if n in factors}
    names = from_names(titles)

    found: Dict[str, List] = {**_combine(known), **{n: v for n, v in known.items()}}
    if names:
        found[NAMES] = names
    found.update({**other, **background})

    suggestions: Dict[str, List[str]] = {}
    splits = set()
    for source, values in found.items():
        labels = _labels(values)
        first_seen = {v: i for i, v in reversed(list(enumerate(labels)))}
        split = tuple(first_seen[v] for v in labels)
        # Attributes that repeat the groups of a better one add nothing. Names may be easier to read.
        if split not in splits or source == NAMES:
            suggestions[source] = labels
        splits.add(split)
    return suggestions
