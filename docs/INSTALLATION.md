# sRNAtlas Installation

sRNAtlas needs Python 3.11 or newer, Bowtie 1, SAMtools and Cutadapt. It runs on Linux and macOS, and on Windows through WSL2.

## Conda (recommended)

```bash
git clone https://github.com/osman12345/sRNAtlas.git
cd sRNAtlas
conda create -n srnatlas -c conda-forge -c bioconda python=3.11 bowtie samtools
conda activate srnatlas
pip install -r requirements.txt
streamlit run app/main.py
```

Open http://localhost:8501 in your browser. The next time, only `conda activate srnatlas` and the last line are needed.

- **Mac with Apple silicon:** if Bowtie or SAMtools is not found, put `CONDA_SUBDIR=osx-64` in front of the `conda create` command.
- **Windows:** install [WSL2](https://learn.microsoft.com/windows/wsl/install), open Ubuntu and follow the steps above.
- **miRanda** (optional, for the Targets page): `conda install -c bioconda miranda`

## Ubuntu and Debian without Conda

Python must be 3.11 or newer. Check with `python3 --version`.

```bash
sudo apt-get install bowtie samtools python3-venv
git clone https://github.com/osman12345/sRNAtlas.git
cd sRNAtlas
python3 -m venv venv
source venv/bin/activate
pip install -r requirements.txt
streamlit run app/main.py
```

## Docker

```bash
git clone https://github.com/osman12345/sRNAtlas.git
cd sRNAtlas
docker compose up -d
```

Open http://localhost:8501. Reference sets are kept in `data`, and saved projects and alignments in `output`. In Docker, a file can be up to 500 MB. Change `--server.maxUploadSize` in the `Dockerfile` to allow larger files.

## Command line only

```bash
pip install -e ".[workflow]"
srnatlas --help
```

Bowtie and SAMtools must be installed too. See [COMMAND_LINE.md](COMMAND_LINE.md).

## Check the installation

```bash
bowtie --version
samtools --version
cutadapt --version
```

Then click *Load demo* on the Home page and follow the [Quick Start](QUICK_START.md).

## Hardware

- **Disk:** allow several times the size of your FASTQ files. Trimmed reads and alignments are stored too.
- **Temporary files:** trimmed reads go to the temporary folder of the system. If that is small or in memory, start the app with `TMPDIR=/path/to/large/folder`.
- **Processor:** trimming and alignment use several cores. Set the number on the Trimming, Alignment and Batch pages.

## Use on a server

sRNAtlas has no login. Anyone who can reach the address can use it, and all users share the same output folder and see the same jobs. Use it on a trusted network or behind a proxy with a login.

The Batch page runs one job at a time. Jobs are kept in the `jobs` folder. Restarting the service or container stops the job that is running. Click **Continue** on the *Jobs* tab afterwards.

## Update

```bash
git pull
pip install -r requirements.txt --upgrade
```

With Docker: `git pull && docker compose up -d --build`

## Problems

| Message | Solution |
|---|---|
| `bowtie: command not found` | Activate the environment: `conda activate srnatlas` |
| `No module named 'pysam'` | `pip install pysam`, in the same environment |
| `No matching distribution found for pydeseq2` | Python is older than 3.11. Make a new environment |
| `This page needs Snakemake` | `pip install -r requirements.txt`, then start the app again |
| `Port 8501 is already in use` | `streamlit run app/main.py --server.port 8502` |

For other problems, open an [issue](https://github.com/osman12345/sRNAtlas/issues).
