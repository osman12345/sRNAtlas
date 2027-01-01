"""Load and check the run configuration."""

from pathlib import Path
from typing import Any, Dict

import pandas as pd
import yaml

from .core import umis
from .core.genomes import can_be_downloaded, load_genome
from .core.reference_sets import load_reference_set

DEFAULTS: Dict[str, Dict[str, Any]] = {
    "trimming": {
        "adapter": "TGGAATTCTCGGGTGCCAAGG", "min_length": 18, "max_length": 35,
        "quality": 20, "clip_5p": 0, "clip_3p": 0, "umi": None, "umi_length": 12,
    },
    "alignment": {"mismatches": 1, "max_alignments": 50},
    "filtering": {"min_cpm": 1.0, "min_samples": 2},
}


class ConfigError(ValueError):
    """The configuration cannot be run; the message says what to change."""


def load_samples(path: Path) -> pd.DataFrame:
    """Sample sheet indexed by sample name; FASTQ paths are made absolute."""
    path = Path(path)
    if not path.is_file():
        raise ConfigError(f"Sample sheet not found: {path}")
    sheet = pd.read_csv(path, dtype=str)
    missing = {"sample", "fastq"} - set(sheet.columns)
    if missing:
        raise ConfigError(f"{path}: missing column(s) {', '.join(sorted(missing))}")
    if sheet[["sample", "fastq"]].isna().any().any():
        raise ConfigError(f"{path}: every row needs a sample name and a FASTQ file")
    bad = sheet.loc[~sheet["sample"].str.fullmatch(r"[A-Za-z0-9_.-]+"), "sample"]
    if len(bad):
        raise ConfigError(f"{path}: use only letters, digits, '_', '-' and '.' in sample names: {list(bad)}")
    if sheet["sample"].duplicated().any():
        raise ConfigError(f"{path}: sample names must be unique")
    sheet["fastq"] = [str((path.parent / f).resolve()) for f in sheet["fastq"]]
    absent = [f for f in sheet["fastq"] if not Path(f).is_file()]
    if absent:
        raise ConfigError(f"FASTQ file(s) not found: {', '.join(absent)}")
    return sheet.set_index("sample")


def load_config(path: Path) -> Dict[str, Any]:
    """Read a YAML config, apply defaults and resolve paths relative to it."""
    path = Path(path).resolve()
    if not path.is_file():
        raise ConfigError(f"Config file not found: {path}")
    config = yaml.safe_load(path.read_text()) or {}
    known = {"samples", "outdir", "reference", "de", "novel", *DEFAULTS}
    unknown = set(config) - known
    if unknown:
        raise ConfigError(f"Unknown setting(s): {', '.join(sorted(unknown))}")
    for key in ("samples", "outdir", "reference"):
        if not config.get(key):
            raise ConfigError(f"'{key}' is required")

    for section, defaults in DEFAULTS.items():
        given = config.get(section) or {}
        unknown = set(given) - set(defaults)
        if unknown:
            raise ConfigError(f"Unknown setting(s) in {section}: {', '.join(sorted(unknown))}")
        config[section] = {**defaults, **given}

    trimming = config["trimming"]
    problem = umis.check(trimming["umi"], trimming["umi_length"], clip_3p=trimming["clip_3p"])
    if problem:
        raise ConfigError(problem)

    reference = config["reference"]
    if "set" in reference and set(reference) <= {"set", "pirna"}:
        pirna = reference.get("pirna", False)
        if not isinstance(pirna, bool):
            raise ConfigError("With a reference set, 'pirna' is true or false. Add your own piRNAs to the set instead.")
        try:
            chosen = load_reference_set((path.parent / reference["set"]).resolve())
        except ValueError as error:
            raise ConfigError(str(error)) from error
        reference = {"hairpin": chosen.hairpin, "mature": chosen.mature}
        if chosen.other:
            reference["other"] = chosen.other
        if pirna:
            if not (chosen.pirna and chosen.other):
                raise ConfigError(f"{chosen.path} has no piRNAs. Add them with: "
                                  f"srnatlas reference {chosen.info['code']} --pirna --outdir {chosen.path.parent}")
            reference["pirna"] = chosen.pirna
        config["reference_info"] = chosen.info
        config["reference"] = reference
    if set(reference) not in ({"hairpin", "mature"}, {"hairpin", "mature", "other"},
                              {"hairpin", "mature", "other", "pirna"}, {"fasta"}):
        raise ConfigError("'reference' needs one of: set (pirna is optional); hairpin and mature (other is optional, "
                          "and pirna after other); fasta")
    for key in reference:
        reference[key] = str((path.parent / reference[key]).resolve())
        if not Path(reference[key]).is_file():
            raise ConfigError(f"Reference not found: {reference[key]}")

    novel = config.get("novel")
    if novel:
        if set(novel) - {"genome", "min_reads"} or not novel.get("genome"):
            raise ConfigError("'novel' needs genome; min_reads is optional")
        if "hairpin" not in reference:
            raise ConfigError("New miRNAs can only be found with a miRNA reference, not with a single FASTA")
        genome = (path.parent / str(novel["genome"])).resolve()
        # A genome that is missing is made by the first run that needs it
        if genome.exists() or not can_be_downloaded(genome.name):
            try:
                load_genome(genome)
            except ValueError as error:
                raise ConfigError(f"{error}. Make one with: srnatlas genome hsa --outdir {genome.parent}") from error
        if not isinstance(novel.setdefault("min_reads", 10), int) or novel["min_reads"] < 1:
            raise ConfigError("novel.min_reads must be a whole number of 1 or more")
        novel["genome"] = str(genome)

    config["samples"] = str((path.parent / config["samples"]).resolve())
    config["outdir"] = str((path.parent / config["outdir"]).resolve())
    samples = load_samples(Path(config["samples"]))

    de = config.get("de")
    if de:
        if set(de) - {"condition", "reference", "test", "design"} or not {"condition", "reference", "test"} <= set(de):
            raise ConfigError("'de' needs condition, reference and test; design is optional")
        if de["condition"] not in samples.columns:
            raise ConfigError(f"The sample sheet has no column '{de['condition']}'")
        de["reference"], de["test"] = str(de["reference"]), str(de["test"])
        sizes = samples[de["condition"]].value_counts()
        for level in (de["reference"], de["test"]):
            if sizes.get(level, 0) < 2:
                raise ConfigError(f"'{level}' has {sizes.get(level, 0)} sample(s); differential expression needs at least 2")
        de.setdefault("design", f"~{de['condition']}")
    return config
