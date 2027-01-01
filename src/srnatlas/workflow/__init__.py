"""The Snakemake workflow and the command that starts it."""

import sys
from pathlib import Path
from typing import List

SNAKEFILE = Path(__file__).parent / "Snakefile"


def workflow_command(config: Path, outdir: Path, cores: int) -> List[str]:
    """Runs the workflow for ``config`` and continues a run that was interrupted."""
    return [
        sys.executable, "-m", "snakemake", "--snakefile", str(SNAKEFILE),
        "--cores", str(cores), "--rerun-incomplete",
        "--config", f"config_file={Path(config).resolve()}",
        "--directory", str(outdir),
    ]
