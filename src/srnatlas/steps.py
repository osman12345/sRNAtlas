"""Pipeline steps: files in, files out. Any failure raises."""

import json
import platform
import subprocess
from importlib.metadata import version
from pathlib import Path
from typing import Any, Dict, List

import pandas as pd

from . import __version__
from .config import load_samples
from .core.alignment import build_bowtie_index, prepare_reference, run_alignment
from .core.composition import align_by_priority, rna_composition
from .core.counting import count_reads_from_bam, filter_low_counts
from .core.differential import run_pydeseq2_analysis
from .core.isomirs import (
    ISOMIR_KEYS, analyze_arm_switching, differential_isomir_usage, isomir_matrix, mirna_matrix,
)
from .core.genomes import load_genome, prepare_genome
from .core.new_mirnas import find_new_mirnas, mirdeep_folder, mirdeep_version, require_mirdeep
from .core.pirnas import pirna_check, pirna_matrix
from .core.post_align_qc import analyze_bam_basic
from .core.reference_sets import related_matures
from .core.trna_fragments import fragment_matrix, group_matrix
from .core.trimming import run_cutadapt


def _check(result: Dict[str, Any], step: str) -> Dict[str, Any]:
    if result.get("status") != "success":
        raise RuntimeError(f"{step} failed: {result.get('error')}")
    return result


def _write_json(data: Dict[str, Any], path: Path) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(data, indent=2, default=str) + "\n")


def trim(config: Dict, sample: str, output: Path, threads: int) -> None:
    fastq = Path(load_samples(Path(config["samples"])).loc[sample, "fastq"])
    options = config["trimming"]
    output.parent.mkdir(parents=True, exist_ok=True)
    stats = _check(run_cutadapt(
        fastq, output, options["adapter"],
        min_length=options["min_length"], max_length=options["max_length"],
        quality_cutoff=options["quality"], cores=threads,
        clip_5p=options["clip_5p"], clip_3p=options["clip_3p"],
        umi=options["umi"], umi_length=options["umi_length"],
    ), "Trimming")
    _write_json(stats, output.with_name(f"{sample}.json"))


def index(config: Dict, prefix: Path, threads: int) -> None:
    """Build the Bowtie index from a DNA-alphabet copy of the reference.

    A prefix called ``other`` indexes the other RNAs, and ``pirna`` the piRNAs.
    """
    reference = config["reference"]
    source = reference[prefix.name] if prefix.name in ("other", "pirna") else reference.get("hairpin") or reference["fasta"]
    fasta = prefix.with_suffix(".fa")
    prepare_reference(Path(source), fasta)
    _check(build_bowtie_index(fasta, prefix, threads), "Index")


def align(config: Dict, sample: str, fastq: Path, prefix: Path, outdir: Path, threads: int) -> None:
    if "other" in config["reference"]:
        result = align_by_priority(
            fastq, prefix, prefix.with_name("other"), outdir, threads=threads,
            pirna_index=prefix.with_name("pirna") if "pirna" in config["reference"] else None, **config["alignment"])
    else:
        result = run_alignment(fastq, prefix, outdir, threads=threads, **config["alignment"])
    _check(result, "Alignment")
    reads = _check(analyze_bam_basic(Path(result["bam_file"])), "Alignment QC")
    for per_read_or_reference in ("lengths", "mapq_scores", "references"):
        reads.pop(per_read_or_reference)
    _write_json({
        "sample": sample,
        "alignment": result["stats"],
        "reads": reads,
    }, outdir / f"{sample}_qc.json")


def count(config: Dict, bams: Dict[str, Path], outdir: Path) -> None:
    outdir.mkdir(parents=True, exist_ok=True)
    reference = config["reference"]
    if "hairpin" in reference:
        isomirs = isomir_matrix(bams, Path(reference["hairpin"]), Path(reference["mature"]))
        isomirs.to_csv(outdir / "isomirs.csv")
        counts = mirna_matrix(isomirs)
        rna_composition(bams, counts).to_csv(outdir / "rna_types.csv")
        if "other" in reference:
            fragments = fragment_matrix(bams, Path(reference["other"]))
            fragments.to_csv(outdir / "trna_fragments.csv")
            group_matrix(fragments).to_csv(outdir / "trna_groups.csv")
        if "pirna" in reference:
            pirna_matrix(bams).to_csv(outdir / "pirnas.csv")
            pirna_check(bams).to_csv(outdir / "pirna_check.csv")
    else:
        columns = {s: count_reads_from_bam(Path(b)).iloc[:, 0] for s, b in bams.items()}
        counts = pd.concat(columns, axis=1).fillna(0.0)
    counts.index.name = "feature"
    counts.loc[counts.sum(axis=1).sort_values(ascending=False, kind="stable").index].to_csv(outdir / "counts.csv")


def differential(config: Dict, counts_dir: Path, outdir: Path) -> None:
    de = config["de"]
    metadata = load_samples(Path(config["samples"]))
    metadata = metadata[metadata[de["condition"]].isin([de["reference"], de["test"]])]
    samples: List[str] = list(metadata.index)
    counts = pd.read_csv(counts_dir / "counts.csv", index_col=0)[samples]

    kept = filter_low_counts(counts, **config["filtering"])
    if kept.empty:
        raise ValueError("No feature passes the count filter; lower filtering.min_cpm")
    result = _check(run_pydeseq2_analysis(
        kept, metadata, de["design"], [(de["condition"], de["test"], de["reference"])],
    ), "Differential expression")
    (table,) = result["results"].values()
    outdir.mkdir(parents=True, exist_ok=True)
    table.sort_values("pvalue").to_csv(outdir / "differential_expression.csv", index_label="feature")
    result["normalized_counts"].to_csv(outdir / "normalized_counts.csv", index_label="feature")

    if "hairpin" in config["reference"]:
        groups = (metadata, de["condition"], de["reference"], de["test"])
        isomirs = pd.read_csv(counts_dir / "isomirs.csv", index_col=ISOMIR_KEYS)
        differential_isomir_usage(isomirs, *groups).to_csv(outdir / "isomir_usage.csv", index=False)
        analyze_arm_switching(counts, *groups).to_csv(outdir / "arm_switching.csv", index=False)


def genome(config: Dict, output: Path, threads: int) -> None:
    """Make the genome when it is missing. It stays outside of the results, for other runs."""
    require_mirdeep()  # say so before a download of an hour
    folder = Path(config["novel"]["genome"])
    made = prepare_genome(folder.name, folder.parent, threads=threads, progress=lambda text: print(text, flush=True))
    _write_json(made.info, output)


def novel(config: Dict, bams: Dict[str, Path], outdir: Path, threads: int) -> None:
    reference = config["reference"]
    summary = find_new_mirnas(
        bams, load_genome(Path(config["novel"]["genome"])), Path(reference["hairpin"]), Path(reference["mature"]), outdir,
        related=related_matures((config.get("reference_info") or {}).get("code")), threads=threads,
        min_reads=config["novel"]["min_reads"], progress=lambda text: print(text, flush=True))
    _write_json(summary, outdir / "summary.json")


def provenance(config: Dict, output: Path) -> None:
    """Record the settings and versions behind the results."""
    def tool(*command: str) -> str:
        done = subprocess.run(command, capture_output=True, text=True, errors="replace", check=True)
        return done.stdout.splitlines()[0].split()[-1]

    mirdeep = mirdeep_folder() if config.get("novel") else None
    _write_json({
        "config": config,
        "versions": {
            "python": platform.python_version(),
            "srnatlas": __version__,
            **{p: version(p) for p in ("pydeseq2", "pysam", "pandas", "numpy", "scipy", "cutadapt")},
            "bowtie": tool("bowtie", "--version"),
            "samtools": tool("samtools", "--version"),
            **({"mirdeep2": mirdeep_version(mirdeep)} if mirdeep else {}),
        },
    }, output)
