"""Methods section of a report, written from the settings that were really used.

Every analysis leaves a record: ``{"step", "settings", "versions", "finished"}``.
A log entry is ``{"record": ..., "history": [...]}``. The history holds the records
of the steps the analysis was based on, as they were at that time, so a step that
was repeated later with other settings is not described by mistake.
"""

import importlib.metadata
import platform
import re
import shlex
import shutil
import subprocess
from functools import lru_cache
from html import escape
from pathlib import Path
from typing import Callable, Dict, List, NamedTuple, Optional, Sequence, Tuple

from .new_mirnas import (
    MIN_LENGTH as MIN_READ_LENGTH, MIN_LOOP, MIN_ON_ARMS, MIN_PAIRED, MIN_SAME_START, OVERHANG, STRONG,
)
from .pirnas import CHECKED_LENGTHS, FRAGMENT_OVERLAP, LIKELY, MIN_FIRST_U, PIRNA_LENGTHS
from .trna_fragments import MIN_LENGTH
from .umis import POSITIONS

REFERENCES = {
    "ena": "Burgin J, et al. The European Nucleotide Archive in 2022. Nucleic Acids Res. 2023;51(D1):D121-D125. doi:10.1093/nar/gkac1051",
    "demo": "Camps C, et al. Integrated analysis of microRNA and mRNA expression and association with HIF binding reveals the complexity of microRNA expression regulation under hypoxia. Mol Cancer. 2014;13:28. doi:10.1186/1476-4598-13-28",
    "cutadapt": "Martin M. Cutadapt removes adapter sequences from high-throughput sequencing reads. EMBnet.journal. 2011;17(1):10-12. doi:10.14806/ej.17.1.200",
    "bowtie": "Langmead B, Trapnell C, Pop M, Salzberg SL. Ultrafast and memory-efficient alignment of short DNA sequences to the human genome. Genome Biol. 2009;10:R25. doi:10.1186/gb-2009-10-3-r25",
    "samtools": "Danecek P, et al. Twelve years of SAMtools and BCFtools. GigaScience. 2021;10(2):giab008. doi:10.1093/gigascience/giab008",
    "mirbase": "Kozomara A, Birgaoanu M, Griffiths-Jones S. miRBase: from microRNA sequences to function. Nucleic Acids Res. 2019;47(D1):D155-D162. doi:10.1093/nar/gky1141",
    "gtrnadb": "Chan PP, Lowe TM. GtRNAdb 2.0: an expanded database of transfer RNA genes identified in complete and draft genomes. Nucleic Acids Res. 2016;44(D1):D184-D189. doi:10.1093/nar/gkv1309",
    "rnacentral": "RNAcentral Consortium. RNAcentral 2021: secondary structure integration, improved sequence search and new member databases. Nucleic Acids Res. 2021;49(D1):D212-D220. doi:10.1093/nar/gkaa921",
    "pirbase": "Wang J, et al. piRBase: integrating piRNA annotation in all aspects. Nucleic Acids Res. 2022;50(D1):D265-D272. doi:10.1093/nar/gkab1012",
    "mintmap": "Loher P, Telonis AG, Rigoutsos I. MINTmap: fast and exhaustive profiling of nuclear and mitochondrial tRNA fragments from short RNA-seq data. Sci Rep. 2017;7:41184. doi:10.1038/srep41184",
    "tosar": "Tosar JP, Rovira C, Cayota A. Non-coding RNA fragments account for the majority of annotated piRNAs expressed in somatic non-gonadal tissues. Commun Biol. 2018;1:2. doi:10.1038/s42003-017-0001-7",
    "mirdeep2": "Friedländer MR, Mackowiak SD, Li N, Chen W, Rajewsky N. miRDeep2 accurately identifies known and hundreds of novel microRNA genes in seven animal clades. Nucleic Acids Res. 2012;40(1):37-52. doi:10.1093/nar/gkr688",
    "kozomara": "Kozomara A, Griffiths-Jones S. miRBase: annotating high confidence microRNAs using deep sequencing data. Nucleic Acids Res. 2014;42(D1):D68-D73. doi:10.1093/nar/gkt1181",
    "fromm": "Fromm B, et al. The limits of human microRNA annotation have been met. RNA. 2022;28(6):781-785. doi:10.1261/rna.079098.122",
    "hackenberg": "Hackenberg M, Kalogeropoulos P, Peterson KJ, Friedländer MR, Fromm B. Knowing is not enough; we must apply: the case for rigorous microRNA annotation standards. Nucleic Acids Res. 2025;53(19):gkaf1049. doi:10.1093/nar/gkaf1049",
    "ensembl": "Martin FJ, et al. Ensembl 2023. Nucleic Acids Res. 2023;51(D1):D933-D941. doi:10.1093/nar/gkac958",
    "deseq2": "Love MI, Huber W, Anders S. Moderated estimation of fold change and dispersion for RNA-seq data with DESeq2. Genome Biol. 2014;15:550. doi:10.1186/s13059-014-0550-8",
    "pydeseq2": "Muzellec B, Teleńczuk M, Cabeli V, Andreux M. PyDESeq2: a python package for bulk RNA-seq differential expression analysis. Bioinformatics. 2023;39(9):btad547. doi:10.1093/bioinformatics/btad547",
    "bh": "Benjamini Y, Hochberg Y. Controlling the false discovery rate: a practical and powerful approach to multiple testing. J R Stat Soc B. 1995;57(1):289-300. doi:10.1111/j.2517-6161.1995.tb02031.x",
    "targetscan": "McGeary SE, et al. The biochemical basis of microRNA targeting efficacy. Science. 2019;366(6472):eaav1741. doi:10.1126/science.aav1741",
    "targetscanfish": "Ulitsky I, et al. Extensive alternative polyadenylation during zebrafish development. Genome Res. 2012;22(10):2054-2066. doi:10.1101/gr.139733.112",
    "miranda": "Enright AJ, et al. MicroRNA targets in Drosophila. Genome Biol. 2003;5(1):R1. doi:10.1186/gb-2003-5-1-r1",
    "gprofiler": "Kolberg L, et al. g:Profiler - interoperable web service for functional enrichment analysis and gene identifier mapping (2023 update). Nucleic Acids Res. 2023;51(W1):W207-W212. doi:10.1093/nar/gkad347",
}


class Section(NamedTuple):
    title: str
    text: str  # with [[key]] where a reference is cited
    settings: List[Tuple[str, str]]
    commands: List[str] = []


class Methods(NamedTuple):
    sections: List[Section]  # citations are numbers here
    software: List[Tuple[str, str]]
    references: List[str]
    notes: List[str]


# Versions and commands

@lru_cache(maxsize=None)
def tool_version(name: str) -> str:
    """Version of a command line tool or a Python package."""
    if name == "Python":
        return platform.python_version()
    if name in ("bowtie", "samtools", "cutadapt") and shutil.which(name):
        try:
            done = subprocess.run([name, "--version"], capture_output=True, text=True, errors="replace", timeout=30)
            found = re.search(r"\d+(\.\d+)+\S*", done.stdout.split("\n")[0])
            if found:
                return found.group()
        except (OSError, subprocess.TimeoutExpired):
            pass
    try:
        return importlib.metadata.version(name)
    except importlib.metadata.PackageNotFoundError:
        return "unknown"


def short_command(command: Sequence[str]) -> str:
    """The command with file names instead of full paths."""
    return " ".join(p if p == "|" else shlex.quote(Path(p).name if "/" in p else p) for p in map(str, command))


def logged_commands(log_file: Path) -> List[str]:
    """Commands in the alignment log of one sample, in the order they ran."""
    try:
        lines = Path(log_file).read_text(errors="replace").splitlines()
    except OSError:
        return []
    return [short_command(line.removeprefix("Command: ").split()) for line in lines if line.startswith("Command: ")]


# Wording

def _count(n: int, one: str, many: Optional[str] = None) -> str:
    return f"{n:,} {one if n == 1 else many or one + 's'}"


def _list(items: Sequence) -> str:
    items = [str(i) for i in items]
    return items[0] if len(items) == 1 else f"{', '.join(items[:-1])} and {items[-1]}" if items else ""


def _yes(value) -> str:
    return "yes" if value else "no"


def _data(s: Dict, v: Dict) -> Section:
    n = len(s["samples"])
    limit = s.get("reads_per_sample")
    settings: List[Tuple[str, str]] = []
    if s["source"] == "upload":
        text = f"The analysis started from {_count(n, 'FASTQ file')} supplied by the user."
        settings.append(("Files", ", ".join(s["samples"])))
    else:
        which = (f"the first {limit:,} reads of each of {_count(n, 'sample')}" if limit
                 else f"all reads of {_count(n, 'sample')}")
        studies = _list(s["studies"])
        cite = " [[demo]]" if s["source"] == "demo" else ""
        text = (f"Published reads were used: {which} from {studies}{cite}, downloaded from the European Nucleotide "
                f"Archive [[ena]].")
        if s.get("paired"):
            text += " Only read 1 of paired-end libraries was used."
        if any("+" in r for r in s["samples"].values()):
            text += " The runs of one library were joined."
        settings += [("Study", studies), ("Organism", s.get("organism") or "not given"),
                     ("Reads per sample", f"first {limit:,}" if limit else "all")]
        settings += [(f"Sample {name}", runs) for name, runs in s["samples"].items()]
    return Section("Sequencing data", text, settings)


def _qc(s: Dict, v: Dict) -> Section:
    return Section(
        "Read quality", f"Read length, base quality (Phred+33) and GC content were summarised from the first "
        f"{s['reads']:,} reads of each file" + (
            ", and signs of contamination (adapters, homopolymers and overrepresented sequences) from the first "
            f"{s['contamination_reads']:,} reads." if s.get("contamination_reads") else "."),
        [("Files", str(s["files"])), ("Reads examined per file", f"{s['reads']:,}")] + (
            [("Reads examined for contamination", f"{s['contamination_reads']:,}")] if s.get("contamination_reads") else []))


def _trimming(s: Dict, v: Dict) -> Section:
    adapters = f"The 3' adapter ({s['adapter_3']})"
    if s.get("adapter_5"):
        adapters += f" and the 5' adapter ({s['adapter_5']}) were"
    else:
        adapters += " was"
    text = (f"{adapters} removed with Cutadapt {v.get('cutadapt', '')} [[cutadapt]], allowing an error rate of "
            f"{s['error_rate']:g}.")
    clip = {"5'": s.get("clip_5p", 0), "3'": s.get("clip_3p", 0)}
    if any(clip.values()):
        text += (" Then "
                 + _list([f"{_count(n, 'base')} at the {end} end" for end, n in clip.items() if n])
                 + " of each read were removed, because the library kit adds random bases next to the adapters.")
    ends = []
    if s["quality_cutoff"]:
        ends.append(f"bases with a quality below {s['quality_cutoff']} were trimmed from the 3' end")
    if s["trim_n"]:
        ends.append("N bases were trimmed from the read ends")
    if ends:
        text += f" {'After adapter removal, ' if s['quality_cutoff'] else ''}{_list(ends)}."
    text += f" Reads of {s['min_length']} to {s['max_length']} nt were kept."
    if s["discard_untrimmed"]:
        text += f" Reads without {'the complete adapter and UMI' if s.get('umi') == 'after_adapter' else 'an adapter'} were discarded."
    if s.get("umi"):
        removed = 100 * (1 - s["umi_molecules"] / s["umi_reads"]) if s.get("umi_reads") else 0
        text += (f" PCR duplicates were removed with the unique molecular identifiers (UMIs) of {s['umi_length']} nt "
                 f"{POSITIONS[s['umi']]}: of the trimmed reads with the same UMI and the same sequence, one was kept. No "
                 f"mismatches were allowed, and reads with an unreadable base in the UMI were discarded. This removed "
                 f"{removed:.1f}% of the trimmed reads.")
    if s.get("reads_in"):
        text += (f" Of {s['reads_in']:,} reads in {_count(s['files'], 'file')}, {s['reads_out']:,} "
                 f"({100 * s['reads_out'] / s['reads_in']:.1f}%) were kept.")
    return Section("Adapter and quality trimming", text, [
        ("Library kit", s.get("kit") or "custom"), ("3' adapter", s["adapter_3"]),
        ("5' adapter", s.get("adapter_5") or "none"), ("Adapter error rate", f"{s['error_rate']:g}"),
        ("Quality cutoff, 3' end", str(s["quality_cutoff"]) if s["quality_cutoff"] else "off"),
        ("Minimum length", f"{s['min_length']} nt"), ("Maximum length", f"{s['max_length']} nt"),
        *([("Random bases removed, 5' and 3' end", " and ".join(map(str, clip.values())))] if any(clip.values()) else []),
        *([("UMI", f"{s['umi_length']} nt, {POSITIONS[s['umi']]}"), ("Same molecule", "identical UMI and sequence")] if s.get("umi") else []),
        ("Trim N bases", _yes(s["trim_n"])), ("Discard reads without adapter", _yes(s["discard_untrimmed"])),
    ], s.get("commands", []))


_SOURCES = (("miRBase", "mirbase"), ("GtRNAdb", "gtrnadb"), ("RNAcentral", "rnacentral"), ("piRBase", "pirbase"), ("Ensembl", "ensembl"))


def _source_text(source: Dict) -> str:
    """'Ensembl ncRNA, release 116 [[ensembl]]'"""
    release = re.search(r"ensembl\.org/pub/release-(\d+)", source["address"])
    name = source["name"] + (f", release {release[1]}" if release else "")
    if source["name"].startswith("NCBI"):
        name += f" ({source['address']})"
    cites = "".join(f" [[{key}]]" for word, key in _SOURCES if word in source["name"])
    return name + cites


def _alignment(s: Dict, v: Dict) -> Section:
    text = f"Reads were aligned with Bowtie {v.get('bowtie', '')} [[bowtie]] "
    info = s.get("reference_set")
    mismatches = s["mismatches"]
    settings: List[Tuple[str, str]] = []
    if info:
        pirnas = info["sequences"].get("piRNA", 0) if s.get("pirna") else 0
        used = [x for x in info.get("sources", []) if pirnas or "piRNA" not in x["name"]]
        sources = [_source_text(x) for x in used]
        others = {k: n for k, n in info["sequences"].items() if k not in ("hairpin", "mature", "piRNA")}
        text += (f"to the {info['sequences']['hairpin']:,} miRNA hairpins of {info['name']} "
                 f"({info['mirna_source']} [[mirbase]])")
        if others:
            text += (f" and to {sum(others.values()):,} sequences of other RNAs ({', '.join(others)}). Each read was "
                     "assigned to the first of these that it matched: a hairpin without mismatches, then another RNA "
                     "without mismatches")
            text += (f", and then, in the same order, with up to {_count(mismatches, 'mismatch', 'mismatches')}."
                     if mismatches else ".")
        else:
            text += f", allowing {_count(mismatches, 'mismatch', 'mismatches')}."
        if pirnas:
            text += (f" Reads of {PIRNA_LENGTHS[0]} to {PIRNA_LENGTHS[1]} nt without any such match were then compared with "
                     f"{pirnas:,} piRNAs, without mismatches.")
            if info.get("pirnas_left_out"):
                text += (f" Before, {info['pirnas_left_out']:,} annotated piRNAs were left out because they share at least "
                         f"{FRAGMENT_OVERLAP} nt with a miRNA hairpin or another RNA [[tosar]].")
        if sources:
            text += f" The reference sequences came from {_list(sources)}."
        if info.get("release"):
            text += f" They are release {info['release']} of the sRNAtlas reference."
            settings.append(("sRNAtlas reference release", info["release"]))
        settings += [("Species", info["name"]), ("Reference set made", info.get("created", "unknown"))]
        settings += [(f"Source: {x['name']}", f"{x['address']}, retrieved {x['retrieved']}, SHA-256 {x['sha256'][:16]}")
                     for x in used]
        settings += [(f"Sequences: {k}", f"{n:,}") for k, n in info["sequences"].items() if pirnas or k != "piRNA"]
    else:
        text += f"to {s['reference']}, allowing {_count(mismatches, 'mismatch', 'mismatches')}."
        settings.append(("Reference", s["reference"]))
    if s["forward_only"]:
        text += " Only alignments to the sense strand were accepted."
    limit = "all" if s["report_all"] else f"up to {s['max_alignments']}"
    if s["best_mode"] and s["strata"]:
        text += f" For reads that matched several places, {limit} alignments with the fewest mismatches were reported."
    else:
        text += f" For every read, {limit} alignments were reported."
    if s["suppress_multi"]:
        text += f" Reads with more than {s['suppress_multi']} alignments were discarded."
    text += f" Alignments were sorted and indexed with SAMtools {v.get('samtools', '')} [[samtools]]."
    if s.get("reads_in"):
        text += (f" Of {s['reads_in']:,} reads in {_count(s['samples'], 'sample')}, "
                 f"{100 * s['reads_aligned'] / s['reads_in']:.1f}% were aligned.")
    settings += [
        ("Mismatches (-v)", str(mismatches)),
        ("Alignments per read", "all (-a)" if s["report_all"] else f"{s['max_alignments']} (-k)"),
        ("Best alignments only (--best --strata)", _yes(s["best_mode"] and s["strata"])),
        ("Sense strand only (--norc)", _yes(s["forward_only"])),
        ("Discard above this number of alignments (-m)", str(s["suppress_multi"]) if s["suppress_multi"] else "off"),
    ]
    return Section("Alignment", text, settings, s.get("commands", []))


def _post_qc(s: Dict, v: Dict) -> Section:
    return Section(
        "Quality of the alignments", f"Mapping rate, strand, read length and RNA types were summarised for "
        f"{_count(s['files'], 'BAM file')} with SAMtools {v.get('samtools', '')} [[samtools]] and "
        f"pysam {v.get('pysam', '')}.", [("BAM files", str(s["files"]))])


_MODES = {
    "all": "every alignment of a read was counted",
    "unique_only": "only reads with a single alignment were counted",
    "fractional": "a read with n alignments added 1/n to each of them",
    "primary_only": "one alignment of each read was counted, chosen arbitrarily among equally good ones",
}


def trna_settings(fragments) -> Dict:
    """What the log of a run says about the table of ``trna_fragments.fragment_matrix``."""
    if fragments is None:
        return {}
    return {"trna": {"fragments": len(fragments), "reads": int(fragments.to_numpy().sum())}}


def pirna_settings(pirnas, check) -> Dict:
    """The same for the tables of ``pirnas.pirna_matrix`` and ``pirnas.pirna_check``."""
    if pirnas is None or check is None:
        return {}
    return {"pirna": {"pirnas": len(pirnas), "reads": int(round(pirnas.to_numpy().sum())), "check": {
        str(sample): [row["result"], float(row["starts_with_u_percent"])] for sample, row in check.iterrows()}}}


def _counting(s: Dict, v: Dict) -> Section:
    size = f"{_count(s['features'], 'RNA')} in {_count(s['samples'], 'sample')}"
    if s["source"] == "upload":
        return Section("Read counts", f"Counts were made outside sRNAtlas and uploaded as a table ({size}).",
                       [("Features", f"{s['features']:,}"), ("Samples", str(s["samples"]))])
    if s["source"] == "demo":
        return Section("Read counts", f"The demo counts included in sRNAtlas were used ({size}). They were made from "
                       "the first million reads of each sample of GSE47602 [[demo]].",
                       [("Features", f"{s['features']:,}"), ("Samples", str(s["samples"]))])
    if s["source"] == "reference set":
        text = (f"Reads on hairpins were assigned to the annotated mature miRNA at that position when they started "
                f"within {s['max_5p']} nt and ended within {s['max_3p']} nt of its ends, so that isomiRs were "
                "included. A read that fitted several miRNAs equally well was divided equally between them. miRNAs with "
                "identical sequences were counted as one. The counts of all isomiRs of a miRNA were added up. "
                "Reads on several other RNAs were divided equally between their types. "
                f"This gave {size.replace('RNA', 'miRNA', 1)}.")
        settings = [
            ("Largest difference at the 5' end", f"{s['max_5p']} nt"),
            ("Largest difference at the 3' end", f"{s['max_3p']} nt"),
            ("miRNAs", f"{s['features']:,}"), ("Samples", str(s["samples"]))]
        if s.get("trna"):
            text += (f" tRNA fragments were counted as in MINTmap [[mintmap]]: reads of at least {MIN_LENGTH} nt that matched a "
                     "mature tRNA without mismatches, including its CCA tail, were counted per sequence "
                     f"({_count(s['trna']['fragments'], 'fragment')}, {s['trna']['reads']:,} reads). They were called halves when "
                     "they ended or started in the anticodon loop, 5' or 3' tRFs when they reached one end of the tRNA, and "
                     "internal tRFs (i-tRFs) otherwise. Whether they also occur elsewhere in the genome was not tested.")
            settings += [("tRNA fragments", f"{s['trna']['fragments']:,}"), ("Shortest tRNA fragment", f"{MIN_LENGTH} nt")]
        if s.get("pirna"):
            check = s["pirna"]["check"]
            text += (f" Reads on piRNAs were assigned to the piRNA with the same 5' end and the most similar length "
                     f"({_count(s['pirna']['pirnas'], 'piRNA')}, {s['pirna']['reads']:,} reads). To see whether a sample contained "
                     f"piRNAs, the different sequences of {CHECKED_LENGTHS[0]} to {CHECKED_LENGTHS[1]} nt that matched no other "
                     f"RNA were examined: piRNAs were assumed when at least {MIN_FIRST_U}% of them started with U. This was so in "
                     f"{sum(r == LIKELY for r, _ in check.values())} of {_count(len(check), 'sample')}.")
            settings += [("piRNAs", f"{s['pirna']['pirnas']:,}")]
            settings += [(f"Start with U: {name}", f"{share:g}% ({result})") for name, (result, share) in check.items()]
        if s.get("analysed"):
            text += f" The analyses after this step used the counts of {s['analysed']}."
            settings.append(("Counts used in later steps", s["analysed"]))
        return Section("Counting of small RNAs" if s.get("trna") or s.get("pirna") else "Counting of miRNAs", text, settings)
    text = (f"Reads on the sense strand of each reference sequence were counted with pysam {v.get('pysam', '')}; "
            f"{_MODES.get(s['mode'], s['mode'])}.")
    if s["min_mapq"]:
        text += f" Alignments with a mapping quality below {s['min_mapq']} were ignored."
    return Section("Read counts", f"{text} This gave {size}.", [
        ("Reads with several alignments", s["mode"]), ("Minimum mapping quality", str(s["min_mapq"])),
        ("Features", f"{s['features']:,}"), ("Samples", str(s["samples"]))])


def _filtering(s: Dict, v: Dict) -> Section:
    parts, settings = [], []
    for f in s["filters"]:
        rule = f"at least {f['min_cpm']:g} counts per million in at least {_count(f['min_samples'], 'sample')}"
        parts.append(f"{rule} ({f['after']:,} of {f['before']:,})")
        settings.append(("Kept", rule))
        settings.append(("Features before and after", f"{f['before']:,} and {f['after']:,}"))
    return Section("Filter for low counts", f"Only features with {', and then '.join(parts)} were kept.", settings)


def _de(s: Dict, v: Dict) -> Section:
    alpha, comparisons = s["alpha"], s["comparisons"]
    together = s["global_fdr"] and len(comparisons) > 1
    design = f"~ {s['covariate']} + {s['factor']}" if s.get("covariate") else f"~ {s['factor']}"
    text = (f"Differential expression between groups of samples was tested with PyDESeq2 {v.get('pydeseq2', '')} "
            f"[[pydeseq2]], a Python implementation of DESeq2 [[deseq2]], with the design {design}. Counts were rounded "
            f"to whole numbers and normalised with median-of-ratios size factors. Dispersions were estimated with a "
            f"parametric trend (their mean where it could not be fitted), and {_list([c.replace('_vs_', ' against ') for c in comparisons])} "
            f"{'was' if len(comparisons) == 1 else 'were'} tested with two-sided Wald tests. Outlier counts were "
            "detected by Cook's distance: they were replaced and the feature fitted again in groups of seven or more "
            "samples, and otherwise the feature was given no p-value. ")
    if together:
        text += (f"P-values were adjusted with the Benjamini-Hochberg method [[bh]] across all {len(comparisons)} "
                 "comparisons together.")
    else:
        text += ("P-values were adjusted with the Benjamini-Hochberg method [[bh]]"
                 f"{' within each comparison' if len(comparisons) > 1 else ''}, after independent filtering of features "
                 "with low mean counts.")
    text += (f" An adjusted p-value (FDR) below {alpha:g} was called significant. Log2 fold changes are maximum "
             "likelihood estimates without shrinkage.")
    settings = [("Design", design), ("Comparisons", ", ".join(comparisons)), ("FDR threshold", f"{alpha:g}"),
                ("FDR across all comparisons", _yes(together)), ("Features tested", f"{s['features']:,}")]
    settings += [(f"Group {g}", f"{_count(len(names), 'sample')}: {', '.join(names)}") for g, names in s["groups"].items()]
    if s.get("failed"):
        settings.append(("Comparisons that failed", ", ".join(s["failed"])))
    return Section("Differential expression", text, settings)


def _selection(s: Optional[Dict]) -> Tuple[str, List[Tuple[str, str]]]:
    if not s:
        return "", []
    change = {"Both": "in either direction", "Up-regulated": "up", "Down-regulated": "down"}[s["direction"]]
    text = (f" from {s['comparison'].replace('_vs_', ' against ')} (FDR below {s['max_fdr']:g} and a log2 fold change "
            f"above {s['min_lfc']:g} {change})")
    return text, [("Comparison", s["comparison"]), ("miRNA FDR", f"below {s['max_fdr']:g}"),
                  ("miRNA log2 fold change", f"above {s['min_lfc']:g}, {change}")]


def _targets(s: Dict, v: Dict) -> Section:
    chosen, settings = _selection(s.get("selection"))
    text = f"Targets were predicted for {_count(s['mirnas'], 'miRNA')}{chosen}. "
    if s["method"] == "targetscan":
        cite = "targetscanfish" if "Fish" in s["label"] else "targetscan"
        text += (f"Predictions came from {s['label']} [[{cite}]], matched to the miRNAs by their seed (positions 2-8), "
                 f"with a {s['score'][0].lower() + s['score'][1:]} of {s['max_score']:g} or lower.")
        settings += [("Predictions", s["label"]), (s["score"], f"{s['max_score']:g} or lower")]
    elif s["method"] == "miranda":
        text += (f"miRanda {v.get('miRanda', '')} [[miranda]] searched {s['sequences']:,} supplied 3' UTR sequences with "
                 f"a minimum score of {s['min_score']:g} and a maximum energy of {s['max_energy']:g} kcal/mol"
                 f"{', with strict seed pairing' if s['strict'] else ''}.")
        settings += [("Sequences searched", f"{s['sequences']:,}"), ("Minimum score", f"{s['min_score']:g}"),
                     ("Maximum energy", f"{s['max_energy']:g} kcal/mol"), ("Strict seed pairing", _yes(s["strict"]))]
    else:
        text += (f"{s['sequences']:,} supplied 3' UTR sequences were searched for sites complementary to the seed "
                 "(positions 2-8) of the miRNAs.")
        settings.append(("Sequences searched", f"{s['sequences']:,}"))
    text += f" This gave {_count(s['targets'], 'target gene')}."
    return Section("miRNA targets", text, settings)


def _enrichment(s: Dict, v: Dict) -> Section:
    source, settings = s["input"], []
    text = f"{_count(s['genes'], 'gene')} "
    if source["kind"] == "targets":
        chosen, settings = _selection(source.get("selection"))
        text += f"{'was' if s['genes'] == 1 else 'were'} tested: the predicted targets of {_list(source['mirnas'])}{chosen}"
        if source.get("max_score") is not None:
            text += f", with a TargetScan score of {source['max_score']:g} or lower"
            settings.append(("TargetScan score", f"{source['max_score']:g} or lower"))
        settings.append(("miRNAs", ", ".join(source["mirnas"])))
    elif source["kind"] == "de":
        chosen, settings = _selection(source.get("selection"))
        text += f"were tested: the significant genes{chosen}"
    else:
        text += "from a list supplied by the user were tested"
    text += (f". Enrichment of {_list(s['sources'])} terms was calculated with g:Profiler [[gprofiler]] for "
             f"{s['organism']}. ")
    text += (f"The background was {'all genes with a TargetScan prediction' if s.get('targetscan_background') else 'a supplied list'}"
             f" ({s['background']:,} genes). " if s.get("background")
             else "The background was all annotated genes of the organism. ")
    text += (f"P-values were corrected with g:Profiler's g:SCS method, and terms below {s['threshold']:g} were called "
             f"significant. g:Profiler recognised {s['recognised']:,} of the genes.")
    settings += [("Organism", s["organism"]), ("Sources", ", ".join(s["sources"])), ("Genes tested", f"{s['genes']:,}"),
                 ("Genes recognised", f"{s['recognised']:,}"),
                 ("Background", f"{s['background']:,} genes" if s.get("background") else "all annotated genes"),
                 ("Corrected p-value", f"below {s['threshold']:g}"),
                 ("g:Profiler data version", s.get("data_version") or "not reported")]
    return Section("Functional enrichment", text, settings)


def _isomirs(s: Dict, v: Dict) -> Section:
    return Section(
        "isomiR overview", f"On the isomiR page, distinct read sequences on each reference RNA were compared in "
        f"{_count(s['files'], 'BAM file')} pooled together. The most abundant sequence was taken as the canonical form, "
        f"which can differ from the annotated miRNA, and sequences with at least {s['min_reads']} reads were classified by "
        "their difference in length and sequence from it. This overview is descriptive and has no statistical test.",
        [("Minimum reads per sequence", str(s["min_reads"])), ("BAM files", str(s["files"]))])


def _arms(s: Dict, v: Dict) -> Section:
    if not s.get("test"):
        text = ("For miRNAs with a 5p and a 3p form in the counts, the ratio (5p + 1) / (3p + 1) was calculated in every "
                "sample and averaged.")
        return Section("Use of the 5p and 3p arms", text, [("miRNA pairs", str(s["pairs"]))])
    text = (f"For {_count(s['pairs'], 'miRNA')} with a 5p and a 3p form, the log2 ratio (5p + 1) / (3p + 1) was compared "
            f"between {s['test']} and {s['reference']} with an unpaired two-sided t-test on unnormalised counts. Each "
            "p-value was multiplied by the number of tests and divided by its rank. An arm switch was reported when this "
            "value was below 0.05 and the dominant arm differed.")
    return Section("Arm switching", text, [("Groups", f"{s['test']} against {s['reference']}"),
                                           ("Grouping", s["factor"]), ("miRNA pairs", str(s["pairs"]))])


def _novel(s: Dict, v: Dict) -> Section:
    text = (f"Read sequences of {s['min_length']} to {s['max_length']} nt with at least {s['min_reads']} reads in "
            f"{_count(s['files'], 'file')} together were listed and ranked by read count"
            f"{', with half the score for sequences that do not start with U' if s['prefer_u'] else ''}. No precursor or "
            "hairpin structure was checked, so these sequences are not evidence of new miRNAs.")
    return Section("Frequent unaligned sequences", text, [
        ("Length", f"{s['min_length']} to {s['max_length']} nt"), ("Minimum reads", str(s["min_reads"])),
        ("Prefer a 5' U", _yes(s["prefer_u"]))])


def _new_mirnas(s: Dict, v: Dict) -> Section:
    genome = s["genome"]
    source = f"{genome['assembly']}" + (" [[ensembl]]" if "ensembl" in genome["address"] else "")
    cutoff = (f"The score cutoff was {s['score_cutoff']:g}, the lowest from which the estimated signal-to-noise ratio was at "
              f"least {s['signal_to_noise']}." if s["score_cutoff"] is not None else
              f"No score cutoff reached an estimated signal-to-noise ratio of {s['signal_to_noise']}, so no candidate was accepted.")
    text = (
        f"New miRNAs were searched in {_count(s['samples'], 'sample')} together with miRDeep2 [[mirdeep2]], using "
        f"{s['reads_used']:,} reads of at least {MIN_READ_LENGTH} nt without a match to another known RNA. Reads were aligned to the "
        f"genome {source} with the default settings of miRDeep2. {cutoff} A candidate was accepted only if it also met the "
        f"criteria for miRNA annotation [[kozomara]] [[fromm]]: at least {s['min_reads']} reads of the mature sequence; reads from both "
        f"arms; 3' ends {OVERHANG[0]} to {OVERHANG[1]} nt longer than the other arm; at least {MIN_SAME_START}% of the mature reads "
        f"with the same start; at least {MIN_ON_ARMS}% of the reads on the hairpin in one of the two arms; at least {MIN_PAIRED}% of the "
        f"mature sequence paired and a loop of at least {MIN_LOOP} nt; and no match to a known miRNA hairpin, rRNA or tRNA. Of "
        f"{_count(s['hairpins'], 'hairpin')} that miRDeep2 reported as new, {s['passed']} met all criteria. The evidence was called strong for {s['strong']} of them, with at least "
        f"{STRONG['same_start_percent']}% of the mature reads with the same start, {STRONG['star_reads']} reads from the other arm and "
        f"{STRONG['base_pairs']} base pairs between the arms [[hackenberg]]. For comparison, "
        f"{s['known_passed']} of {s['known_checked']} known miRNAs with enough reads met the same criteria, except for the score.")
    return Section("New miRNAs", text, [
        ("Genome", f"{genome['name']}, {genome['assembly']}"), ("Genome source", genome["address"]),
        ("Genome retrieved", genome["retrieved"]), ("Genome SHA-256", genome["sha256"]),
        ("Score cutoff", "none reached" if s["score_cutoff"] is None else f"{s['score_cutoff']:g}"),
        ("Minimum mature reads", str(s["min_reads"]))])


# Upstream steps, then the analyses that start from them
MAIN = ("data", "trimming", "alignment", "counting", "filtering", "de")
WRITERS: Dict[str, Callable[[Dict, Dict], Section]] = {
    "data": _data, "qc": _qc, "trimming": _trimming, "alignment": _alignment, "post_qc": _post_qc,
    "counting": _counting, "filtering": _filtering, "de": _de, "targets": _targets, "enrichment": _enrichment,
    "isomirs": _isomirs, "arms": _arms, "novel": _novel,
    "new_mirnas": _new_mirnas,
}


def used_records(log: Dict[str, Dict]) -> Dict[str, Dict]:
    """The records behind the results, by step."""
    used: Dict[str, Dict] = {}
    last = next((step for step in reversed(MAIN) if step in log), None)
    if last:
        used = {r["step"]: r for r in [*log[last]["history"], log[last]["record"]]}
    used.update({step: entry["record"] for step, entry in log.items() if step not in MAIN})
    return {step: used[step] for step in WRITERS if step in used}


def _titles(steps: Sequence[str]) -> str:
    names = {"data": "the data", "qc": "read quality", "post_qc": "alignment quality", "de": "differential expression",
             "targets": "target prediction", "isomirs": "the isomiR overview", "arms": "arm switching",
             "novel": "the unaligned sequences", "new_mirnas": "new miRNAs"}
    return _list([names.get(s, s) for s in steps])


def write_methods(log: Dict[str, Dict], unrecorded: Sequence[str] = ()) -> Methods:
    """Methods of the analyses in ``log``.

    ``unrecorded`` names steps with results but without a record, such as those of
    a project saved by an older version.
    """
    used = used_records(log)
    order: List[str] = []

    def number(found) -> str:
        keys = re.findall(r"\[\[(\w+)\]\]", found[0])
        order.extend(k for k in dict.fromkeys(keys) if k not in order)
        return " [" + ",".join(str(order.index(k) + 1) for k in keys) + "]"

    sections, software, notes = [], {}, []
    for step, record in used.items():
        section = WRITERS[step](record["settings"], record["versions"])
        text = re.sub(r"(?:\s*\[\[\w+\]\])+", number, section.text)
        sections.append(section._replace(text=re.sub(r"  +", " ", text)))
        for name, version in record["versions"].items():
            software.setdefault(name, [])
            if version not in software[name]:
                software[name].append(version)
        earlier = [r["step"] for r in log.get(step, {}).get("history", [])
                   if r["step"] in used and r["finished"] != used[r["step"]]["finished"]]
        if earlier:
            notes.append(f"{_titles([step]).capitalize()} used an earlier run of {_titles(earlier)}, not the one "
                         "described here. Run it again before you use the results.")
    if unrecorded:
        notes.append(f"No settings were recorded for {_titles(unrecorded)}. The results were made with an earlier version "
                     "of sRNAtlas or without its pages. Run these steps again to have them described.")
    return Methods(sections, [(n, " and ".join(v)) for n, v in software.items()], [REFERENCES[k] for k in order], notes)


def methods_markdown(methods: Methods) -> str:
    def cell(text: str) -> str:
        return text.replace("|", "\\|").replace("\n", " ")

    lines = ["# Methods", ""]
    for note in methods.notes:
        lines += [f"> **Note:** {note}", ""]
    for s in methods.sections:
        lines += [f"## {s.title}", "", s.text, ""]
    lines += ["## Settings", ""]
    for s in methods.sections:
        lines += [f"### {s.title}", "", "| Setting | Value |", "|---|---|"]
        lines += [f"| {cell(k)} | {cell(v)} |" for k, v in s.settings] + [""]
        if s.commands:
            lines += ["Commands for the first sample:", "", "```", *s.commands, "```", ""]
    lines += ["## Software", "", "| Software | Version |", "|---|---|"]
    lines += [f"| {cell(k)} | {cell(v)} |" for k, v in methods.software]
    lines += ["", "## References", ""] + [f"{i}. {r}" for i, r in enumerate(methods.references, 1)]
    return "\n".join(lines) + "\n"


def methods_html(methods: Methods) -> str:
    def table(head: Tuple[str, str], rows) -> str:
        body = "".join(f"<tr><td>{escape(k)}</td><td>{escape(v)}</td></tr>" for k, v in rows)
        return f"<table><tr><th>{head[0]}</th><th>{head[1]}</th></tr>{body}</table>"

    html = ["<h2>Methods</h2>"]
    html += [f"<p><strong>Note:</strong> {escape(n)}</p>" for n in methods.notes]
    html += [f"<h3>{escape(s.title)}</h3><p>{escape(s.text)}</p>" for s in methods.sections]
    html.append("<h2>Settings</h2>")
    for s in methods.sections:
        html.append(f"<h3>{escape(s.title)}</h3>{table(('Setting', 'Value'), s.settings)}")
        if s.commands:
            html.append("<p>Commands for the first sample:</p><pre style='white-space:pre-wrap;background:#f8f9fa;"
                        f"padding:10px'>{escape(chr(10).join(s.commands))}</pre>")
    html.append(f"<h2>Software</h2>{table(('Software', 'Version'), methods.software)}<h2>References</h2><ol>")
    html += [f"<li>{escape(r)}</li>" for r in methods.references]
    return "\n".join(html) + "</ol>"
