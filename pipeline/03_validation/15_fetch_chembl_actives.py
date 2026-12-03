"""Stage 03, step 15: fetch published human IDH1 biochemical activities from ChEMBL.

Supports the M1 enrichment validation (Chapter 3 §3.4.3, closing G6/G7/G10).
Writes raw API pages to ``data/raw/chembl_idh1_actives/`` with a dated
``PROVENANCE.md`` recording the ChEMBL release and SHA-256 of every file.

Like ``pipeline/02_library/01_fetch.py``, this script is a verified no-op once
the raw extract is present, unless ``--force`` is passed.

Usage::

    uv run python pipeline/03_validation/15_fetch_chembl_actives.py
    uv run python pipeline/03_validation/15_fetch_chembl_actives.py --force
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

STAGE = "03_validation"
RAW = paths.RAW / "chembl_idh1_actives"
PROVENANCE = RAW / "PROVENANCE.md"
BASE_URL = "https://www.ebi.ac.uk/chembl/api/data"
UNIPROT_ACCESSION = "O75874"
PAGE_SIZE = 1000
USER_AGENT = "tfm-idh1-pipeline/0.1 (academic research; python-urllib)"


def _get(url: str) -> bytes:
    req = urllib.request.Request(url, headers={"User-Agent": USER_AGENT})
    with urllib.request.urlopen(req, timeout=120) as resp:
        return resp.read()


def recorded_hashes() -> dict[str, str]:
    if not PROVENANCE.exists():
        return {}
    text = PROVENANCE.read_text(encoding="utf-8")
    pattern = re.compile(r"`([A-Za-z0-9_.\-]+\.json)`[^`]*`([0-9a-f]{64})`")
    return {name: digest for name, digest in pattern.findall(text)}


def verify(run: Run) -> bool:
    claimed = recorded_hashes()
    present = sorted(RAW.glob("*.json"))
    if not claimed or not present:
        return False
    run.say(f"verifying {len(present)} files against {PROVENANCE.name}")
    ok = True
    for p in present:
        if p.name not in claimed:
            run.say(f"  UNRECORDED  {p.name}")
            ok = False
            continue
        actual = paths.sha256(p)
        if actual != claimed[p.name]:
            run.say(f"  MISMATCH    {p.name}")
            ok = False
    if ok:
        run.say("all raw ChEMBL IDH1 activity files verified; nothing to fetch.")
    return ok


def fetch(run: Run) -> None:
    paths.ensure(RAW)
    status = json.loads(_get(f"{BASE_URL}/status.json"))
    release = status.get("chembl_db_version", "unknown")
    run.say(f"ChEMBL release: {release}")

    target_url = (
        f"{BASE_URL}/target.json?"
        + urllib.parse.urlencode({"target_components__accession": UNIPROT_ACCESSION})
    )
    target_bytes = _get(target_url)
    target_data = json.loads(target_bytes)
    single_targets = [
        t for t in target_data.get("targets", [])
        if t.get("target_type") == "SINGLE PROTEIN"
    ]
    if not single_targets:
        fail(f"no SINGLE PROTEIN target found for UniProt {UNIPROT_ACCESSION}")
    target = single_targets[0]
    target_id = target["target_chembl_id"]
    run.say(f"target: {target_id} ({target.get('pref_name')})")

    files: list[tuple[str, str, int]] = []
    target_path = RAW / "target.json"
    target_path.write_bytes(target_bytes)
    files.append((target_path.name, paths.sha256(target_path), len(target_bytes)))

    params = {
        "target_chembl_id": target_id,
        "standard_type__in": "IC50,Ki",
        "standard_units": "nM",
        "limit": PAGE_SIZE,
        "offset": 0,
    }
    query_url = f"{BASE_URL}/activity.json?{urllib.parse.urlencode(params)}"
    page_idx = 0
    total_records = 0
    next_url: str | None = query_url

    while next_url:
        raw_bytes = _get(next_url)
        data = json.loads(raw_bytes)
        acts = data.get("activities", [])
        total_records += len(acts)
        fname = f"activities_{page_idx:04d}.json"
        fpath = RAW / fname
        fpath.write_bytes(raw_bytes)
        files.append((fname, paths.sha256(fpath), len(raw_bytes)))
        run.say(f"  saved {fname}: {len(acts)} records (cumulative {total_records})")

        nxt = (data.get("page_meta") or {}).get("next")
        if nxt:
            next_url = urllib.parse.urljoin("https://www.ebi.ac.uk", nxt)
        else:
            next_url = None
        page_idx += 1

    now = datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")
    lines = [
        "# Provenance: ChEMBL human IDH1 biochemical activities",
        "",
        f"- **Retrieved:** {now}",
        f"- **ChEMBL release:** {release}",
        f"- **UniProt accession:** {UNIPROT_ACCESSION}",
        f"- **Target ChEMBL ID:** `{target_id}` ({target.get('pref_name')})",
        f"- **Query:** `{query_url}`",
        f"- **Total activity records:** {total_records}",
        "- **Script:** `pipeline/03_validation/15_fetch_chembl_actives.py`",
        "",
        "## Files and SHA-256 checksums",
        "",
        "| File | Bytes | SHA-256 |",
        "|---|---:|---|",
    ]
    for fname, digest, nbytes in files:
        lines.append(f"| `{fname}` | {nbytes} | `{digest}` |")
    lines.append("")
    PROVENANCE.write_text("\n".join(lines), encoding="utf-8")
    run.say(f"wrote {PROVENANCE} ({len(files)} files, {total_records} records)")


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--force", action="store_true", help="re-download even if present")
    args = ap.parse_args()
    with Run(STAGE, "15_fetch_chembl_actives") as run:
        if not args.force and verify(run):
            return
        fetch(run)


if __name__ == "__main__":
    main()
