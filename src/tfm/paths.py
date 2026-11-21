"""Project paths, resolved once from this file's own location.

The project lives under a directory containing spaces, so no
script hard-codes a path and none depends on the working directory it was
launched from. Everything resolves from here.

The one exception is the input/output root used by the stages that run
elsewhere (see ``runtime/``): that is passed in at the call, because on a rented
box or in a hosted notebook the data does not sit beside the code.
"""

from __future__ import annotations

import hashlib
from pathlib import Path

#: Repository root: three parents up from ``src/tfm/paths.py``.
ROOT = Path(__file__).resolve().parents[2]

CONFIG = ROOT / "config"
DATA = ROOT / "data"
RAW = DATA / "raw"
INTERIM = DATA / "interim"
PROCESSED = DATA / "processed"
RESULTS = ROOT / "results"
TABLES = RESULTS / "tables"
FIGURES = RESULTS / "figures"
LOGS = ROOT / "logs"
APP_DATA = ROOT / "app" / "public" / "data"


def ensure(*paths: Path) -> None:
    """Create each directory if it does not exist."""
    for p in paths:
        p.mkdir(parents=True, exist_ok=True)


def sha256(path: Path) -> str:
    """SHA-256 of a file, read in chunks so large downloads do not load whole."""
    h = hashlib.sha256()
    with path.open("rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()
