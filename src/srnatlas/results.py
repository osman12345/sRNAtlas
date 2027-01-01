"""Reads the output folder of the workflow, and the settings it was made with."""

import inspect
import json
import re
from pathlib import Path
from typing import Any, Dict, List, NamedTuple, Optional, Sequence

import pandas as pd

from .core.isomirs import ISOMIR_KEYS, count_isomirs
from .core.methods import logged_commands, pirna_settings, trna_settings
from .core.trna_fragments import FRAGMENT_KEYS
from .core.umis import AFTER_ADAPTER, BEFORE_ADAPTER, totals

# How far a read may end from the annotated miRNA
ISOMIR_LIMITS = {name: inspect.signature(count_isomirs).parameters[name].default for name in ("max_5p", "max_3p")}
TOOLS = {
    "data": (), "trimming": ("cutadapt",), "alignment": ("bowtie", "samtools"), "counting": ("pysam", "pandas", "numpy"),
    "filtering": (), "de": ("pydeseq2", "numpy", "scipy", "pandas"),
    "new_mirnas": ("mirdeep2", "bowtie"),
}


class Results(NamedTuple):
    samples: pd.DataFrame                 # sample sheet, indexed by sample
    trimming: pd.DataFrame                # one row per sample
    alignment: Dict[str, Dict]            # sample: same layout as run_alignment
    counts: pd.DataFrame
    isomirs: Optional[pd.DataFrame]
    rna_types: Optional[pd.DataFrame]
    trna_fragments: Optional[pd.DataFrame]
    pirnas: Optional[pd.DataFrame]
    pirna_check: Optional[pd.DataFrame]
    novel: Optional[Dict]                 # see load_novel
    de: Optional[pd.DataFrame]
    normalized: Optional[pd.DataFrame]
    config: Dict[str, Any]
    versions: Dict[str, str]
    finished: str

    @property
    def comparison(self) -> str:
        return f"{self.config['de']['test']}_vs_{self.config['de']['reference']}"


def _table(path: Path, **options) -> Optional[pd.DataFrame]:
    return pd.read_csv(path, **options) if path.is_file() else None


def load_novel(folder: Path) -> Optional[Dict]:
    """Result of the search for new miRNAs: summary, candidates, counts, genome_check and hairpins."""
    if not (folder / "summary.json").is_file():
        return None
    hairpins = re.split(r"^(candidate-\d+)\n", (folder / "hairpins.txt").read_text(), flags=re.MULTILINE)[1:]
    return {
        "summary": json.loads((folder / "summary.json").read_text()),
        "candidates": pd.read_csv(folder / "candidates.csv", index_col=0, keep_default_na=False,
                                  na_values={"overhang_loop": "", "overhang_end": ""}),
        "counts": pd.read_csv(folder / "candidate_counts.csv", index_col=0),
        "genome_check": pd.read_csv(folder / "genome_check.csv", index_col=0),
        "hairpins": dict(zip(hairpins[::2], hairpins[1::2])),
    }


def load_results(folder: Path, samples: Path, finished: str = "") -> Results:
    """Everything a finished run has made. Raises OSError when a file is missing.

    samples: the sample sheet. Its reads need not exist any more.
    """
    folder = Path(folder)
    provenance = json.loads((folder / "provenance.json").read_text())
    samples = pd.read_csv(samples, dtype=str).set_index("sample")
    trimming, alignment = [], {}
    for sample in samples.index:
        trimming.append({**json.loads((folder / "trimmed" / f"{sample}.json").read_text()),
                         "sample": sample, "output_file": str(folder / "trimmed" / f"{sample}.fastq.gz")})
        qc = json.loads((folder / "alignment" / f"{sample}_qc.json").read_text())
        unaligned = folder / "alignment" / f"{sample}_unaligned.fq"
        alignment[sample] = {
            "sample": sample, "status": "success", "stats": qc["alignment"], "error": None,
            "bam_file": str(folder / "alignment" / f"{sample}_sorted.bam"),
            "bam_read_count": qc["alignment"]["aligned_reads"],
            "unaligned_file": str(unaligned) if unaligned.is_file() else None,
        }
    de = folder / "de" if provenance["config"].get("de") else None
    return Results(
        samples=samples, trimming=pd.DataFrame(trimming), alignment=alignment,
        counts=pd.read_csv(folder / "counts" / "counts.csv", index_col=0),
        isomirs=_table(folder / "counts" / "isomirs.csv", index_col=ISOMIR_KEYS),
        rna_types=_table(folder / "counts" / "rna_types.csv", index_col=0),
        trna_fragments=_table(folder / "counts" / "trna_fragments.csv", index_col=FRAGMENT_KEYS, keep_default_na=False),
        pirnas=_table(folder / "counts" / "pirnas.csv", index_col=0),
        pirna_check=_table(folder / "counts" / "pirna_check.csv", index_col=0),
        novel=load_novel(folder / "novel"),
        de=pd.read_csv(de / "differential_expression.csv", index_col=0) if de else None,
        normalized=pd.read_csv(de / "normalized_counts.csv", index_col=0) if de else None,
        config=provenance["config"], versions=provenance["versions"], finished=finished,
    )


def methods_log(results: Results, kit: str = "", data: Optional[Dict] = None) -> Dict[str, Dict]:
    """The log that ``core.methods.write_methods`` turns into text."""
    config = results.config
    trimming, alignment = config["trimming"], config["alignment"]
    aligned = [r["stats"] for r in results.alignment.values()]
    first = next(iter(results.alignment.values()))
    clip = trimming["clip_5p"] + trimming["clip_3p"]
    settings: Dict[str, Dict] = {
        "data": data or {"source": "upload", "samples": [Path(f).name for f in results.samples["fastq"]]},
        "trimming": {
            "kit": kit, "adapter_3": trimming["adapter"], "adapter_5": None, "error_rate": 0.1,
            "quality_cutoff": trimming["quality"], "min_length": trimming["min_length"],
            "max_length": trimming["max_length"], "clip_5p": trimming["clip_5p"], "clip_3p": trimming["clip_3p"],
            "trim_n": True, "discard_untrimmed": bool(clip) or trimming.get("umi") in (AFTER_ADAPTER, BEFORE_ADAPTER),
            **totals(results.trimming, trimming.get("umi"), trimming.get("umi_length")), "files": len(results.trimming),
            "reads_in": int(results.trimming["total_reads"].sum()),
            "reads_out": int(results.trimming["reads_written"].sum()),
            "commands": results.trimming["command"].iloc[0].split("\n"),
        },
        "alignment": {
            "reference_set": config.get("reference_info"), "reference": Path(config["reference"].get("fasta", "")).name,
            **alignment, "pirna": "pirna" in config["reference"], "suppress_multi": 0, "report_all": False, "best_mode": True, "strata": True,
            "forward_only": True, "samples": len(aligned), "reads_in": sum(s["total_reads"] for s in aligned),
            "reads_aligned": sum(s["aligned_reads"] for s in aligned),
            "commands": logged_commands(Path(first["bam_file"]).with_name(f"{first['sample']}_alignment.log")),
        },
        "counting": {
            "source": "reference set" if results.isomirs is not None else "alignment", "mode": "fractional",
            "min_mapq": 0, "features": len(results.counts), "samples": results.counts.shape[1], **ISOMIR_LIMITS,
            **trna_settings(results.trna_fragments), **pirna_settings(results.pirnas, results.pirna_check),
        },
    }
    if results.de is not None:
        de = config["de"]
        groups = results.samples[de["condition"]]
        groups = groups[groups.isin([de["reference"], de["test"]])]
        others = [t.strip() for t in de["design"].lstrip("~ ").split("+") if t.strip() != de["condition"]]
        settings["filtering"] = {"filters": [
            {**config["filtering"], "before": len(results.counts), "after": len(results.normalized)}]}
        settings["de"] = {
            "factor": de["condition"], "covariate": " + ".join(others) or None, "comparisons": [results.comparison],
            "failed": [], "alpha": 0.05, "global_fdr": False, "features": len(results.normalized),
            "groups": {g: list(names) for g, names in groups.groupby(groups).groups.items()},
        }

    def versions(tools: Sequence[str]) -> Dict[str, str]:
        own = {"sRNAtlas": results.versions["srnatlas"], "Python": results.versions["python"]}
        return {**own, **{t: results.versions[t] for t in tools}}

    log: Dict[str, Dict] = {}
    history: List[Dict] = []
    for step, values in settings.items():
        record = {"step": step, "settings": values, "finished": results.finished, "versions": versions(TOOLS[step])}
        log[step] = {"record": record, "history": list(history)}
        history.append(record)
    if results.novel:
        log["new_mirnas"] = {
            "record": {"step": "new_mirnas", "settings": {**results.novel["summary"], "samples": len(results.samples)},
                       "finished": results.finished, "versions": versions(TOOLS["new_mirnas"])},
            "history": [r for r in history if r["step"] in ("data", "trimming", "alignment")]}
    return log
