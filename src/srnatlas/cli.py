"""Command line interface.

``srnatlas run`` executes the whole workflow. The other commands are the single
steps the workflow calls.
"""

import argparse
import json
import logging
import subprocess
import sys
from pathlib import Path
from typing import List, Optional

from . import steps
from .config import ConfigError, load_config
from .core.demo import write_demo_project
from .core.genomes import prepare_genome
from .core.new_mirnas import require_mirdeep
from .core.reference_sets import add_pirnas, build_reference_set, load_reference_set, supported_species
from .jobs import package_environment, worker_main
from .workflow import workflow_command


def _parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(prog="srnatlas", description="Small RNA-seq analysis")
    commands = parser.add_subparsers(dest="command", required=True)

    def add(name: str, help_: str, *arguments: str) -> argparse.ArgumentParser:
        sub = commands.add_parser(name, help=help_)
        sub.add_argument("config", type=Path, help="YAML configuration file")
        for argument in arguments:
            sub.add_argument(f"--{argument}", required=True, type=str if argument == "sample" else Path)
        return sub

    run = add("run", "run the whole workflow")
    run.add_argument("--cores", type=int, default=4)
    run.add_argument("--dry-run", action="store_true", help="list the steps without running them")
    for sub in (
        add("trim", "remove adapters", "sample", "output"),
        add("index", "build the alignment index", "prefix"),
        add("align", "align one sample", "sample", "fastq", "prefix", "outdir"),
        add("novel-genome", "make the genome for the search for new miRNAs", "output"),
        novel := add("novel", "look for new miRNAs", "outdir"),
    ):
        sub.add_argument("--threads", type=int, default=1)
    for sub in (add("count", "count all samples", "outdir"), novel):
        sub.add_argument("--bams", nargs="+", required=True, metavar="SAMPLE=BAM")
    add("de", "differential expression", "counts", "outdir")
    add("provenance", "record settings and versions", "output")

    known = ", ".join(f"{code} ({s['common_name']})" for code, s in supported_species().items())
    reference = commands.add_parser(
        "reference", help="make a reference set",
        description=f"Make a reference set. Complete sets: {known}. Any other miRBase species code "
                    "gives miRNAs only, unless you add --other.")
    reference.add_argument("code", help="miRBase species code, or a name for your own files")
    reference.add_argument("--outdir", type=Path, default=Path("references"))
    reference.add_argument("--hairpin", type=Path, help="your own hairpin FASTA")
    reference.add_argument("--mature", type=Path, help="your own mature miRNA FASTA")
    reference.add_argument("--other", type=Path, help="FASTA of other RNAs, sequences named type|name")
    reference.add_argument("--pirna", nargs="?", const=True, default=False, type=Path, metavar="FASTA",
                           help="add piRNAs, from piRBase (human and mouse) or your own FASTA. Also works for a set that exists")
    reference.add_argument("--threads", type=int, default=4)

    genome = commands.add_parser(
        "genome", help="download and index a genome, to look for new miRNAs",
        description=f"Make a genome, which is only needed to look for new miRNAs. Available: {known}. "
                    "Takes an hour or more, and up to 12 GB of disk space while it is made.")
    genome.add_argument("code", help="miRBase species code, or a name for your own genome")
    genome.add_argument("--outdir", type=Path, default=Path("genomes"))
    genome.add_argument("--fasta", type=Path, help="your own genome sequence")
    genome.add_argument("--threads", type=int, default=4)

    demo = commands.add_parser("demo", help="download the demo data (MCF-7 cells, hypoxia)")
    demo.add_argument("reference", type=Path, help="human reference set, made with 'srnatlas reference hsa'")
    demo.add_argument("--outdir", type=Path, default=Path("srnatlas_demo"))

    worker = commands.add_parser("worker", help="run the waiting jobs of the app, then stop")
    worker.add_argument("folder", type=Path, help="folder with the jobs, normally 'jobs'")
    return parser


def _run(args: argparse.Namespace) -> int:
    config = load_config(args.config)
    if config.get("novel"):
        require_mirdeep()
    outdir = Path(config["outdir"])
    outdir.mkdir(parents=True, exist_ok=True)
    command = workflow_command(args.config, outdir, args.cores)
    if args.dry_run:
        command.append("--dry-run")
    return subprocess.run(command, env=package_environment()).returncode


def main(argv: Optional[List[str]] = None) -> int:
    args = _parser().parse_args(argv)
    logging.basicConfig(level=logging.INFO, format="%(levelname)s %(message)s", stream=sys.stderr)
    try:
        if args.command == "run":
            return _run(args)
        if args.command == "worker":
            worker_main(args.folder)
            return 0
        if args.command == "reference":
            existing = args.outdir / args.code
            if args.pirna and (existing / "reference.json").is_file() and not (args.hairpin or args.mature or args.other):
                made = add_pirnas(existing, None if args.pirna is True else args.pirna, args.threads)
            else:
                made = build_reference_set(
                    args.code, args.outdir, args.hairpin, args.mature, args.other, args.threads, pirna=args.pirna)
            print(json.dumps(made.info["sequences"], indent=2))
            print(f"Use it in your configuration:\n\nreference:\n  set: {made.path.resolve()}"
                  + ("\n  pirna: true" if made.pirna else ""))
            return 0
        if args.command == "genome":
            made = prepare_genome(args.code, args.outdir, args.fasta, args.threads)
            print(f"Use it in your configuration:\n\nnovel:\n  genome: {made.path.resolve()}")
            return 0
        if args.command == "demo":
            load_reference_set(args.reference)
            print(f"Run it with:\n\nsrnatlas run {write_demo_project(args.outdir, args.reference)}")
            return 0
        config = load_config(args.config)
        if args.command == "trim":
            steps.trim(config, args.sample, args.output, args.threads)
        elif args.command == "index":
            steps.index(config, args.prefix, args.threads)
        elif args.command == "align":
            steps.align(config, args.sample, args.fastq, args.prefix, args.outdir, args.threads)
        elif args.command in ("count", "novel"):
            bams = {s: Path(b) for s, b in (item.split("=", 1) for item in args.bams)}
            if args.command == "count":
                steps.count(config, bams, args.outdir)
            else:
                steps.novel(config, bams, args.outdir, args.threads)
        elif args.command == "novel-genome":
            steps.genome(config, args.output, args.threads)
        elif args.command == "de":
            if not config.get("de"):
                raise ConfigError("The config has no 'de' section")
            steps.differential(config, args.counts, args.outdir)
        elif args.command == "provenance":
            steps.provenance(config, args.output)
    except (ConfigError, OSError, RuntimeError, ValueError) as error:
        print(f"srnatlas {args.command}: {error}", file=sys.stderr)
        return 1
    return 0
