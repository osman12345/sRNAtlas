"""sRNAtlas: small RNA-seq analysis."""

from importlib.metadata import PackageNotFoundError, version as _version
from pathlib import Path

try:
    # A checkout that is used without installing it has its own version file.
    __version__ = (Path(__file__).resolve().parents[2] / "VERSION").read_text().strip()
except OSError:
    try:
        __version__ = _version("srnatlas")
    except PackageNotFoundError:
        __version__ = "unknown"
