"""miRNA targets.

* TargetScan: published predictions for human, mouse and zebrafish. miRNAs are
  matched by their seed (positions 2-8), so names from any miRBase release work.
* Seed sites or miRanda in 3' UTR sequences given by the user.
"""

import io
import logging
import os
import re
import shutil
import subprocess
import tempfile
from pathlib import Path
from typing import Dict, List, NamedTuple, Optional

import pandas as pd
import requests

logger = logging.getLogger(__name__)

SEED = slice(1, 8)


class TargetScanSource(NamedTuple):
    url: str
    taxid: int
    score: str
    label: str
    reference: str


_HOST = "https://www.targetscan.org"
_SCORE = "Cumulative weighted context++ score"
TARGETSCAN = {
    "hsa": TargetScanSource(
        f"{_HOST}/vert_80/vert_80_data_download/Summary_Counts.default_predictions.txt.zip",
        9606, _SCORE, "TargetScanHuman 8.0, conserved sites", "https://doi.org/10.1126/science.aav1741"),
    "mmu": TargetScanSource(
        f"{_HOST}/mmu_80/mmu_80_data_download/Summary_Counts.default_predictions.txt.zip",
        10090, _SCORE, "TargetScanMouse 8.0, conserved sites", "https://doi.org/10.1126/science.aav1741"),
    "dre": TargetScanSource(
        f"{_HOST}/fish_62/fish_62_data_download/Summary_Counts.txt.zip",
        7955, "Total context score", "TargetScanFish 6.2, all sites", "https://doi.org/10.1101/gr.139733.112"),
}


def seed_of(sequence: str) -> str:
    """miRNA positions 2-8 in RNA letters"""
    return sequence.upper().replace("T", "U")[SEED]


def targetscan_file(code: str, directory: Path) -> Path:
    return Path(directory) / f"targetscan_{code}.csv.gz"


def _read_targetscan(content: bytes, source: TargetScanSource) -> pd.DataFrame:
    raw = pd.read_csv(io.BytesIO(content), sep="\t", compression="zip", low_memory=False, na_values=["NULL"])
    raw.columns = raw.columns.str.strip()
    raw = raw[raw["Species ID"] == source.taxid]
    sites = "Total num conserved sites" if "Total num conserved sites" in raw else "Total number of sites"
    return pd.DataFrame({
        "seed": raw["miRNA family"].str.upper().str.replace("T", "U"),
        "Target": raw["Gene Symbol"].fillna(raw["Transcript ID"]).astype(str),
        "Gene_ID": raw["Transcript ID"].str.replace(r"\.\d+$", "", regex=True),
        "Sites": raw[sites].astype(int),
        "Score": pd.to_numeric(raw[source.score], errors="coerce"),
    }).dropna(subset=["Score"])


def download_targetscan(code: str, directory: Path) -> Path:
    """Download the predictions of one species once and keep the needed columns."""
    path = targetscan_file(code, directory)
    if path.is_file():
        return path
    source = TARGETSCAN[code]
    response = requests.get(source.url, timeout=(20, 120))
    response.raise_for_status()
    table = _read_targetscan(response.content, source)
    if table.empty:
        raise ValueError(f"{source.url} has no predictions for {code}")
    path.parent.mkdir(parents=True, exist_ok=True)
    handle, temporary = tempfile.mkstemp(dir=path.parent, suffix=".part")
    os.close(handle)
    try:
        table.to_csv(temporary, index=False, compression="gzip")
        os.chmod(temporary, 0o644)
        os.replace(temporary, path)
    finally:
        Path(temporary).unlink(missing_ok=True)
    return path


def load_targetscan(code: str, directory: Path) -> pd.DataFrame:
    # Genes called NA or NaN exist, so only empty fields may be missing values.
    return pd.read_csv(targetscan_file(code, directory), keep_default_na=False, na_values={"Score": [""]})


def targetscan_targets(mirnas: Dict[str, str], table: pd.DataFrame, max_score: float = -0.2) -> pd.DataFrame:
    """Predicted targets of the miRNAs (name: sequence), in the order given.

    A lower score means stronger predicted repression.
    """
    wanted = pd.DataFrame({"miRNA": list(mirnas), "seed": [seed_of(s) for s in mirnas.values()]})
    wanted["order"] = range(len(wanted))
    found = wanted.merge(table[table["Score"] <= max_score], on="seed")
    found = found.sort_values(["order", "Score"]).drop(columns="order")
    return found[["miRNA", "Target", "Gene_ID", "Sites", "Score", "seed"]].rename(
        columns={"seed": "Seed"}).reset_index(drop=True)


def read_fasta_text(text: str) -> Dict[str, str]:
    """Sequences by name (first word of the header)"""
    sequences: Dict[str, List[str]] = {}
    current = None
    for line in text.splitlines():
        line = line.strip()
        if line.startswith(">"):
            words = line[1:].split()
            current = sequences.setdefault(words[0], []) if words else None
        elif line and current is not None:
            current.append(line)
    return {name: "".join(parts) for name, parts in sequences.items()}


def _reverse_complement(rna: str) -> str:
    return rna[::-1].translate(str.maketrans("ACGU", "UGCA"))


def seed_sites(mirnas: Dict[str, str], utrs: Dict[str, str]) -> pd.DataFrame:
    """Canonical seed sites in 3' UTRs.

    8mer: pairs with positions 2-8 and has an A opposite position 1.
    7mer-m8: pairs with positions 2-8. 7mer-A1: pairs with 2-7 and has the A.
    """
    utrs = {name: seq.upper().replace("T", "U") for name, seq in utrs.items()}
    rows = []
    for mirna, sequence in mirnas.items():
        seed = seed_of(sequence)
        if len(seed) < 7:
            continue
        core = _reverse_complement(seed[:6])       # opposite positions 7..2
        eighth = _reverse_complement(seed[6])      # opposite position 8
        for target, utr in utrs.items():
            for match in re.finditer(f"(?={core})", utr):
                start, end = match.start(), match.start() + 6
                pairs_eighth = start > 0 and utr[start - 1] == eighth
                has_a = utr[end:end + 1] == "A"
                if not (pairs_eighth or has_a):
                    continue
                kind = "8mer" if pairs_eighth and has_a else "7mer-m8" if pairs_eighth else "7mer-A1"
                rows.append((mirna, target, kind, start + 1 - pairs_eighth, end + has_a))
    return pd.DataFrame(rows, columns=["miRNA", "Target", "Site", "Start", "End"])


def miranda_version() -> Optional[str]:
    """Version of the installed miRanda, or None"""
    if shutil.which("miranda") is None:
        return None
    done = subprocess.run(["miranda", "--version"], capture_output=True, text=True, errors="replace", timeout=10)
    found = re.search(r"v(\d[\w.]*)", done.stdout + done.stderr)
    return found.group(1) if found else "unknown"


#: >miRNA  target  score  energy  "2 21"  "19 40"  length  identity%  similarity%
_MIRANDA_HIT = re.compile(
    r"^>(?!>)(\S+)\t(\S+)\t([\d.]+)\t(-?[\d.]+)\t(\d+) (\d+)\t(\d+) (\d+)\t(\d+)\t([\d.]+)%\t([\d.]+)%", re.M)
_MIRANDA_COLUMNS = {
    "miRNA": str, "Target": str, "Score": float, "Energy": float, "miRNA_Start": int, "miRNA_End": int,
    "Target_Start": int, "Target_End": int, "Alignment_Length": int, "Identity": float, "Similarity": float,
}


def parse_miranda(text: str) -> pd.DataFrame:
    return pd.DataFrame(_MIRANDA_HIT.findall(text), columns=list(_MIRANDA_COLUMNS)).astype(_MIRANDA_COLUMNS)


def run_miranda(mirnas: Dict[str, str], utrs: Dict[str, str], min_score: float = 140.0,
                max_energy: float = -20.0, strict: bool = False) -> pd.DataFrame:
    """miRanda hits in the given 3' UTRs, best first"""
    with tempfile.TemporaryDirectory() as temporary:
        files = []
        for kind, sequences in (("mirnas", mirnas), ("utrs", utrs)):
            files.append(Path(temporary) / f"{kind}.fa")
            files[-1].write_text("".join(f">{name}\n{seq}\n" for name, seq in sequences.items()))
        output = Path(temporary) / "hits.txt"
        command = ["miranda", *map(str, files), "-sc", str(min_score), "-en", str(max_energy),
                   "-quiet", "-out", str(output)] + (["-strict"] if strict else [])
        done = subprocess.run(command, capture_output=True, text=True, errors="replace", timeout=3600)
        if done.returncode != 0 or not output.is_file():
            raise RuntimeError(f"miRanda failed: {(done.stderr or done.stdout)[-500:]}")
        hits = parse_miranda(output.read_text())
    return hits.sort_values(["Score", "Energy"], ascending=[False, True]).reset_index(drop=True)
