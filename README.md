<p align="center">
  <img src="assets/logo.svg" alt="sRNAtlas logo" width="120" height="120">
</p>

<h1 align="center">sRNAtlas</h1>

<p align="center">
  <strong>Small RNA-seq analysis from raw reads to target genes, in your browser or on the command line</strong>
</p>

<p align="center">
  <a href="https://github.com/osman12345/sRNAtlas/actions/workflows/tests.yml"><img src="https://github.com/osman12345/sRNAtlas/actions/workflows/tests.yml/badge.svg?branch=main" alt="Tests"></a>
  <img src="https://img.shields.io/badge/python-3.11+-blue.svg" alt="Python 3.11 or newer">
  <a href="LICENSE"><img src="https://img.shields.io/badge/license-AGPL--3.0--or--later-blue.svg" alt="License: AGPL-3.0-or-later"></a>
</p>

<p align="center">
  <a href="#quick-start">Quick start</a> •
  <a href="#what-it-does">What it does</a> •
  <a href="#command-line">Command line</a> •
  <a href="#documentation">Documentation</a> •
  <a href="#citation">Citation</a>
</p>

sRNAtlas is a free, open-source tool for small RNA sequencing data, mainly miRNAs. You need no programming skills to use the app. It trims and aligns your reads, counts miRNAs, isomiRs and tRNA fragments, finds differences between groups and predicts target genes. It then writes the methods text, with the settings and software versions you used.

## Quick start

With [Conda](https://conda-forge.org/download/) on Linux, macOS or Windows (WSL2):

```bash
git clone https://github.com/osman12345/sRNAtlas.git
cd sRNAtlas
conda create -n srnatlas -c conda-forge -c bioconda python=3.11 bowtie samtools
conda activate srnatlas
pip install -r requirements.txt
streamlit run app/main.py
```

Open http://localhost:8501 and click **Load demo**. The demo uses published human samples, and the app compares your result with the paper. The [Quick Start](docs/QUICK_START.md) explains each step.

With Docker, run `docker compose up -d` in the sRNAtlas folder instead. See [Installation](docs/INSTALLATION.md) for other ways.

## What it does

| Step | Page | How |
|---|---|---|
| Get reads | Project | Upload FASTQ files, or import a study from GEO, SRA, ENA, DDBJ or ArrayExpress by its accession |
| Check quality | Quality Control | Read length, quality, adapters and outlier samples |
| Trim | Trimming | Cutadapt, with adapters of common library kits. Optional removal of PCR duplicates with UMIs |
| Use a standard reference | Databases | Human, mouse and zebrafish are included, as one fixed release. Other miRBase species or your own files |
| Align | Alignment, Post-Align QC | Bowtie 1. Each read goes to its best match, miRNA or other RNA |
| Count | Counting | miRNAs with their isomiRs, tRNA fragments, piRNAs, and reads per RNA type |
| Compare groups | DE Analysis | pyDESeq2, with optional adjustment for batches |
| Look closer | isomiR, Unaligned Reads | isomiRs, arm switching and frequent unknown sequences |
| Find targets | Targets, GO/Pathway | TargetScan, seed sites or miRanda. GO and KEGG with g:Profiler |
| Find new miRNAs | New miRNAs, Batch | Genome alignment and miRDeep2, then a check of every candidate. Optional |
| Many samples | Batch | All steps from trimming to comparison in the background |
| Report | Reports | HTML report with methods, settings, versions and references |

### Species

| | miRNAs | Other RNAs (rRNA, tRNA, snoRNA, ...) | TargetScan |
|---|---|---|---|
| Human, mouse, zebrafish | miRBase 23.1 | Ensembl 116, NCBI, GtRNAdb | yes |
| Other miRBase species | current miRBase | no | no |
| Your own files | yes | yes | no |

### Limits

- Counts come from reads aligned to known RNAs. The genome is only used to look for new miRNAs, which is optional and needs miRDeep2. New piRNAs cannot be found.
- piRNAs are for ovary and testis of human and mouse. For other species, use your own piRNA file.
- siRNAs can only be counted with your own FASTA file.
- The app has no login. See [Use on a server](docs/INSTALLATION.md#use-on-a-server) before you share it on a network.

## Command line

The same analysis runs without the browser, as a Snakemake workflow:

```bash
pip install -e ".[workflow]"
srnatlas reference hsa --outdir references
srnatlas run config.yaml --cores 8
```

It gives counts, isomiRs, tRNA fragments, piRNAs, RNA types, differential expression, isomiR usage and arm switching. See [Command line](docs/COMMAND_LINE.md) for the configuration file and a demo.

## Documentation

| Document | Content |
|---|---|
| [Quick Start](docs/QUICK_START.md) | The demo, and the steps for your own data |
| [User Guide](docs/USER_GUIDE.md) | Every page, default settings, file formats, FAQ and troubleshooting |
| [Installation](docs/INSTALLATION.md) | Conda, Ubuntu, Docker and servers |
| [Command line](docs/COMMAND_LINE.md) | Configuration, output files and how reads are counted |
| [Changelog](CHANGELOG.md) | What changed in each version |

The Quick Start and User Guide are also in the app, on the **Help** page.

## Development

```
app/             Start of the Streamlit app
modules/         One file per page
src/srnatlas/    Analysis code, command line and Snakemake workflow
utils/, config/  Helpers and default settings of the app
tests/           Tests of the package (tests/package) and the app
```

Run the tests with Bowtie and SAMtools installed:

```bash
pip install -r requirements.txt
pip install -e ".[workflow,test]"
pytest
```

Questions and bug reports are welcome as [issues](https://github.com/osman12345/sRNAtlas/issues). To contribute code, read [CONTRIBUTING.md](CONTRIBUTING.md).

## Citation

```bibtex
@software{sRNAtlas,
  author  = {Osman, Ayman},
  title   = {sRNAtlas: A Comprehensive Platform for Small RNA-seq Analysis},
  year    = {2026},
  version = {1.4.0},
  url     = {https://github.com/osman12345/sRNAtlas}
}
```

Please also cite the tools and databases behind your results. The app lists them under *Reports > Methods*.

## License

Copyright (C) 2026 Ayman Osman. Licensed under the [GNU Affero General Public License, version 3 or later](LICENSE).

You may use, change and share sRNAtlas for free. If you share a changed version, or let others use one over a network, you must offer them its source code under the same license.

## Acknowledgments

sRNAtlas builds on [Bowtie](https://bowtie-bio.sourceforge.net/), [SAMtools](https://www.htslib.org/), [Cutadapt](https://cutadapt.readthedocs.io/), [PyDESeq2](https://github.com/owkin/PyDESeq2), [g:Profiler](https://biit.cs.ut.ee/gprofiler/), [Snakemake](https://snakemake.github.io/) and [Streamlit](https://streamlit.io/), and on data from [miRBase](https://www.mirbase.org/), [Ensembl](https://www.ensembl.org/), [RNAcentral](https://rnacentral.org/), [GtRNAdb](https://gtrnadb.ucsc.edu/), [TargetScan](https://www.targetscan.org/) and the [European Nucleotide Archive](https://www.ebi.ac.uk/ena/).
