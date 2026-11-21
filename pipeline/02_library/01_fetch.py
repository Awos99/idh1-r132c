"""Stage 02, step 1: obtain the ChEMBL approved-drug set.

Chapter 3 §3.2.1. Writes to ``data/raw/chembl/``, which is the only tier any
script is allowed to write into, and only once.

**This script is normally a no-op, and that is the point.** ``data/raw/`` is
immutable. If the extract is already present, the script verifies every file
against the SHA-256 recorded in ``PROVENANCE.md`` and stops. It re-downloads
only when the files are absent.

The reason is not tidiness. ChEMBL issues new releases and the memoria states
what was true when the work ran, so a silent re-fetch would change the library
underneath results already reported. A verified no-op is the correct outcome of
running this script today.

Usage::

    uv run python pipeline/02_library/01_fetch.py            # verify or fetch
    uv run python pipeline/02_library/01_fetch.py --force    # fetch anyway
"""

from __future__ import annotations

import argparse
import json
import re
import sys
import urllib.parse
import urllib.request
from datetime import datetime, timezone
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "src"))

from tfm import paths  # noqa: E402
from tfm.run import Run, fail  # noqa: E402

STAGE = "02_library"
RAW = paths.RAW / "chembl"
PROVENANCE = RAW / "PROVENANCE.md"
STATUS_URL = "https://www.ebi.ac.uk/chembl/api/data/status.json"
USER_AGENT = "tfm-idh1-pipeline/0.1 (academic research; python-urllib)"


def _get(url: str) -> bytes:
    request = urllib.request.Request(url, headers={"User-Agent": USER_AGENT})
    with urllib.request.urlopen(request, timeout=120) as response:
        return response.read()


def recorded_hashes() -> dict[str, str]:
    """Filename to SHA-256, as recorded in PROVENANCE.md."""
    if not PROVENANCE.exists():
        return {}
    text = PROVENANCE.read_text(encoding="utf-8")
    pattern = re.compile(r"`([A-Za-z0-9_.\-]+\.json)`[^`]*`([0-9a-f]{64})`")
    return {name: digest for name, digest in pattern.findall(text)}


def verify(run: Run) -> bool:
    """Check every JSON file in the raw folder against its recorded hash."""
    claimed = recorded_hashes()
    present = sorted(RAW.glob("*.json"))

    if not claimed or not present:
        return False

    run.say(f"verifying {len(present)} files against {PROVENANCE.name}")
    ok = True
    for path in present:
        if path.name not in claimed:
            run.say(f"  UNRECORDED  {path.name}")
            ok = False
            continue
        digest = paths.sha256(path)
        if digest != claimed[path.name]:
            run.say(f"  MISMATCH    {path.name}")
            run.say(f"              recorded {claimed[path.name]}")
            run.say(f"              actual   {digest}")
            ok = False
        else:
            run.say(f"  ok          {path.name}")

    missing = set(claimed) - {p.name for p in present}
    for name in sorted(missing):
        run.say(f"  MISSING     {name}")
        ok = False

    return ok


def chembl_release(run: Run) -> tuple[str, str]:
    """Read the release from ChEMBL's own status endpoint, never assumed."""
    status = json.loads(_get(STATUS_URL))
    version = str(status.get("chembl_db_version", "unknown"))
    release_date = str(status.get("chembl_release_date", "unknown"))
    run.say(f"ChEMBL reports {version}, released {release_date}")
    return version, release_date


def build_url(cfg: dict, offset: int) -> str:
    params = {
        "max_phase": cfg["max_phase"],
        "limit": cfg["page_size"],
        "offset": offset,
        "only": ",".join(cfg["fields"]),
    }
    return f"{cfg['base_url']}?{urllib.parse.urlencode(params)}"


def fetch(run: Run, cfg: dict) -> None:
    """Page through the API, saving each page exactly as received."""
    paths.ensure(RAW)
    version, release_date = chembl_release(run)

    retrieved = datetime.now(timezone.utc).isoformat(timespec="seconds")
    pages: list[tuple[str, int, str]] = []
    molecules: list[dict] = []
    offset = 0

    while True:
        url = build_url(cfg, offset)
        run.say(f"  GET offset={offset}")
        payload = _get(url)
        name = f"molecule_max_phase_{cfg['max_phase']}_offset_{offset:05d}.json"
        path = RAW / name
        path.write_bytes(payload)

        parsed = json.loads(payload)
        batch = parsed.get("molecules", [])
        molecules.extend(batch)
        pages.append((name, len(batch), paths.sha256(path)))
        run.say(f"      {len(batch)} records -> {name}")

        if len(batch) < cfg["page_size"]:
            break
        offset += cfg["page_size"]

    combined = RAW / f"molecule_max_phase_{cfg['max_phase']}_combined.json"
    combined.write_text(
        json.dumps({"molecules": molecules}, ensure_ascii=False), encoding="utf-8"
    )
    run.count("records retrieved", len(molecules))

    first_url = build_url(cfg, 0)
    entry = [
        "",
        f"## max_phase = {cfg['max_phase']}, retrieved {retrieved}",
        "",
        f"- ChEMBL release: **{version}**, release date {release_date}",
        f"  (from `{STATUS_URL}`, not assumed)",
        f"- Query: `{first_url}`",
        f"- Records returned: {len(molecules)}",
        "- Terms: ChEMBL data are released under CC BY-SA 3.0.",
        f"- Definition: `max_phase = {cfg['max_phase']}` is ChEMBL's flag for a "
        "compound approved in at least one jurisdiction it tracks. It is not a "
        "single regulator's list.",
        f"- SHA-256 `{combined.name}`: `{paths.sha256(combined)}`",
        "- Pages, as received:",
    ]
    for name, count, digest in pages:
        entry.append(f"  - `{name}` ({count} records): `{digest}`")

    header = (
        "# Provenance: ChEMBL approved-drug set\n\n"
        f"Appended by `pipeline/{STAGE}/01_fetch.py`; do not edit by hand.\n\n"
    )
    if not PROVENANCE.exists():
        PROVENANCE.write_text(header, encoding="utf-8")
    with PROVENANCE.open("a", encoding="utf-8") as fh:
        fh.write("\n".join(entry) + "\n")
    run.say(f"\nprovenance appended to {PROVENANCE}")


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--force",
        action="store_true",
        help="fetch even if an extract is already present (writes a new "
        "provenance entry; the existing files are overwritten)",
    )
    args = parser.parse_args()

    with Run(STAGE, "01_fetch", config="library") as run:
        cfg = run.config["source"]

        already = sorted(RAW.glob("*.json"))
        if already and not args.force:
            if verify(run):
                run.count("files verified", len(already))
                run.say(
                    "\nExtract already present and verified. Nothing fetched.\n"
                    "data/raw/ is immutable: ChEMBL issues new releases and the\n"
                    "memoria states what was true when the work ran. Use --force\n"
                    "only if you intend to work against a different release."
                )
                return
            fail(
                "the raw extract does not match its recorded hashes. Investigate "
                "before continuing: every downstream count depends on these files."
            )

        if already and args.force:
            run.say("--force given: re-fetching over an existing extract")

        fetch(run, cfg)


if __name__ == "__main__":
    main()
