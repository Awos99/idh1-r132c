"""Stage 05, step 2: retrieve the FDA prescribing information. SO3.1.

Chapter 3 §3.8. Writes to ``data/raw/openfda/``, which is immutable, and only
once per compound.

**This script is a verified no-op once it has run, and that is the point.**
Prescribing information is revised without notice: chapter 1 §1.1 already
states that its label claims "refer to the versions in effect on the retrieval
date". A silent re-fetch would change the regulatory status of a candidate
underneath a number already reported in the memoria. So the script verifies
what is present against the SHA-256 recorded in ``PROVENANCE.md`` and fetches
only what is absent, unless ``--force`` is given.

**Which label, and why it matters.** A molecule has many labels. On 28 November
2026 miconazole returned 286 and fluoxetine 170. They are not independent
documents: an ANDA generic's label copies the innovator's, so counting them
would multiply one regulatory finding by the number of its manufacturers. The
reference document is the application holder's label, and
``config/safety.yaml`` sets three tiers tried in order, NDA or BLA first.

**More than one innovator label is normal and is not collapsed.** Celecoxib
returned three NDAs: two establish paediatric use from age 2 for juvenile
rheumatoid arthritis, and ELYXYB, approved for migraine, states that paediatric
use is not established. Both are true. Paediatric establishment attaches to an
indication, not to a molecule, so every label is kept and step 3 reports the
disagreement rather than choosing a winner.

**A compound with no label is a result, not a failure.** 16 of the 100 are
flagged withdrawn in ChEMBL and a withdrawn drug has no current FDA label;
others are approved only outside the United States, which §3.2.1 anticipated.
Both come back ``no_label`` with the tier that was tried, and the run does not
stop.

Usage::

    uv run python pipeline/05_safety/02_fetch_labels.py           # verify or fetch
    uv run python pipeline/05_safety/02_fetch_labels.py --force   # fetch anyway
    uv run python pipeline/05_safety/02_fetch_labels.py --only IVOSIDENIB
"""

from __future__ import annotations

import argparse
import csv
import json
import re
import sys
import time
import urllib.error
import urllib.parse
import urllib.request
from datetime import datetime, timezone
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "src"))

from tfm import paths  # noqa: E402
from tfm.labels import is_single_substance, is_wrong_depot_ester  # noqa: E402
from tfm.run import Run, fail, load_config  # noqa: E402

STAGE = "05_safety"
RAW = paths.RAW / "openfda"
PROVENANCE = RAW / "PROVENANCE.md"
CANDIDATES = paths.TABLES / "safety_candidates.csv"
OUT_TABLE = paths.TABLES / "safety_label_fetch.csv"

#: Deliberately carries no contact address. openFDA asks nothing of anonymous
#: callers, and an email in a User-Agent would attach the author's identity to
#: every request for no benefit.
USER_AGENT = "tfm-idh1-pipeline/0.1 (academic research; python-urllib)"


def slug(name: str) -> str:
    """A filesystem-safe stem for a compound name."""
    return re.sub(r"[^A-Za-z0-9]+", "_", name).strip("_").upper()


def recorded_hashes() -> dict[str, str]:
    """Filename to SHA-256, as recorded in PROVENANCE.md."""
    if not PROVENANCE.exists():
        return {}
    pattern = re.compile(r"^\|\s*`([^`]+)`\s*\|\s*([0-9a-f]{64})\s*\|", re.M)
    return dict(pattern.findall(PROVENANCE.read_text(encoding="utf-8")))


def search_clause(cfg: dict, name: str) -> str:
    """The name half of the query, over both name fields openFDA exposes."""
    quoted = name.replace('"', "")
    fields = cfg["regulatory"]["search_fields"]
    return "(" + " OR ".join(f'{f}:"{quoted}"' for f in fields) + ")"


def request_labels(cfg: dict, name: str, tier: dict, limit: int) -> tuple[dict | None, int]:
    """One query. Returns (payload, total_available); (None, 0) on NOT_FOUND."""
    reg = cfg["regulatory"]
    terms = [search_clause(cfg, name)]
    if tier["filter"]:
        terms.append(tier["filter"])
    params = {"search": " AND ".join(terms), "limit": str(limit)}
    if reg.get("api_key"):
        params["api_key"] = reg["api_key"]
    url = reg["base_url"] + "?" + urllib.parse.urlencode(params)

    request = urllib.request.Request(url, headers={"User-Agent": USER_AGENT})
    try:
        with urllib.request.urlopen(request, timeout=reg["timeout_s"]) as response:
            payload = json.loads(response.read().decode("utf-8"))
    except urllib.error.HTTPError as exc:
        if exc.code == 404:
            return None, 0
        # 429 and 5xx are transient and must not be mistaken for "no label".
        fail(f"openFDA returned HTTP {exc.code} for {name} tier {tier['name']}: {exc.reason}")
    except urllib.error.URLError as exc:
        fail(f"openFDA unreachable for {name}: {exc.reason}")

    total = payload.get("meta", {}).get("results", {}).get("total", 0)
    return payload, int(total)


def fetch_one(cfg: dict, run: Run, name: str) -> dict:
    """Try each tier in order, falling through to prescription if NDA/BLA only
    returned combination products or depot esters of another formulation.
    """
    reg = cfg["regulatory"]
    limit = cfg["regulatory"]["max_labels_per_compound"]
    collected: list[dict] = []
    seen_ids: set[str] = set()
    used_tiers: list[str] = []
    total_avail = 0
    meta = None

    for tier in reg["label_tiers"]:
        payload, total = request_labels(cfg, name, tier, limit)
        time.sleep(reg["request_pause_s"])
        if not payload or not payload.get("results"):
            continue
        if meta is None:
            meta = payload.get("meta")
        used_tiers.append(tier["name"])
        total_avail = max(total_avail, total)
        for lab in payload["results"]:
            sid = lab.get("set_id") or lab.get("id") or ""
            if sid and sid in seen_ids:
                continue
            if sid:
                seen_ids.add(sid)
            collected.append(lab)
        total_avail = max(total_avail, total, len(collected))
        # Stop once we have at least one single-substance label for this exact
        # moiety (not only combination products or a wrong depot ester).
        has_clean_single = any(
            is_single_substance(lab) and not is_wrong_depot_ester(lab, name)
            for lab in collected
        )
        if has_clean_single or tier["name"] != "nda_bla":
            break

    if not collected:
        return {"tier": "none", "total_available": 0, "payload": None, "n_retrieved": 0}
    return {
        "tier": "+".join(used_tiers),
        "total_available": total_avail,
        "payload": {"meta": meta or {}, "results": collected},
        "n_retrieved": len(collected),
    }


def write_provenance(entries: dict[str, str]) -> None:
    """Write a deduplicated PROVENANCE.md table, preserving any re-retrieval notes."""
    history = ""
    if PROVENANCE.exists():
        existing = PROVENANCE.read_text(encoding="utf-8")
        m = re.search(r"(## Re-retrieval record.*?)(?=\n\| file \| sha256 \|)", existing, re.S)
        if m:
            history = m.group(1).strip() + "\n\n"
    header = (
        "# data/raw/openfda\n\n"
        "**What.** FDA prescribing information for the stage 04 top 100, one JSON\n"
        "per compound as returned by the openFDA Drug Product Labeling API.\n"
        "Each file carries a `_tfm` block recording the compound, the tier of the\n"
        "query that found it, how many labels the API reported available, and the\n"
        "retrieval date.\n\n"
        "**Whence.** https://api.fda.gov/drug/label.json\n\n"
        "**Under what terms.** https://open.fda.gov/terms/ . openFDA's own\n"
        "disclaimer travels inside every file in `meta.disclaimer` and is not to be\n"
        "stripped: the data is explicitly unvalidated and not for clinical use.\n\n"
        "**By which script.** `pipeline/05_safety/02_fetch_labels.py`, parameters in\n"
        "`config/safety.yaml`.\n\n"
        "**Why these files are never refreshed in place.** Prescribing information is\n"
        "revised without notice and the memoria states what was true on the\n"
        "retrieval date. The script verifies these hashes and re-fetches only what\n"
        "is absent.\n\n"
        + history
        + "| file | sha256 |\n|---|---|\n"
    )
    lines = [header] + [f"| `{fn}` | {dg} |\n" for fn, dg in sorted(entries.items())]
    PROVENANCE.write_text("".join(lines), encoding="utf-8")


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--force", action="store_true", help="re-fetch even if present")
    parser.add_argument("--only", help="one compound name, for a single check")
    args = parser.parse_args()

    with Run(STAGE, "02_fetch_labels", config="safety") as run:
        cfg = run.config
        if not CANDIDATES.exists():
            fail(f"no candidate table at {CANDIDATES}; run 01_candidates.py first")

        with CANDIDATES.open(newline="", encoding="utf-8") as fh:
            candidates = list(csv.DictReader(fh))
        if args.only:
            candidates = [c for c in candidates if c["pref_name"].upper() == args.only.upper()]
            if not candidates:
                fail(f"{args.only} is not in {CANDIDATES.name}")

        paths.ensure(RAW)
        known = recorded_hashes()
        run.say(f"raw tier     {RAW}")
        run.say(f"provenance   {len(known)} files already recorded")
        run.say(f"candidates   {len(candidates)}")
        run.say(f"tiers        {[t['name'] for t in cfg['regulatory']['label_tiers']]}")
        run.say(f"cap          {cfg['regulatory']['max_labels_per_compound']} labels per compound")
        run.say("")

        rows: list[dict] = []
        fetched = verified = 0
        new_files: list[tuple[str, str]] = []

        for cand in candidates:
            name = cand["pref_name"]
            stem = f"{cand['parent_chembl_id']}_{slug(name)}"
            target = RAW / f"{stem}.json"
            retrieved_on = datetime.now(timezone.utc).strftime("%Y-%m-%d")

            if target.exists() and not args.force:
                digest = paths.sha256(target)
                if target.name not in known:
                    fail(
                        f"{target.name} exists in {RAW} but is absent from PROVENANCE.md; "
                        "re-run with --force or restore provenance"
                    )
                if known[target.name] != digest:
                    fail(
                        f"{target.name} does not match the hash in PROVENANCE.md; "
                        "data/raw is immutable and has been altered"
                    )
                payload = json.loads(target.read_text(encoding="utf-8"))
                record = {
                    "tier": payload.get("_tfm", {}).get("tier", "unknown"),
                    "total_available": payload.get("_tfm", {}).get("total_available", 0),
                    "n_retrieved": len(payload.get("results") or []),
                }
                verified += 1
                state = "verified"
            else:
                found = fetch_one(cfg, run, name)
                payload = found["payload"] or {"results": []}
                # Provenance travels inside the file, so a later reader of one
                # JSON knows which query produced it without the index table.
                payload["_tfm"] = {
                    "compound": name,
                    "parent_chembl_id": cand["parent_chembl_id"],
                    "tier": found["tier"],
                    "total_available": found["total_available"],
                    "retrieved_on": retrieved_on,
                    "source": cfg["regulatory"]["source"],
                    "terms": cfg["regulatory"]["terms"],
                }
                target.write_text(json.dumps(payload, indent=1), encoding="utf-8")
                new_files.append((target.name, paths.sha256(target)))
                record = found
                fetched += 1
                state = "fetched"

            effective = sorted(
                {r.get("effective_time", "") for r in (payload.get("results") or [])}
            )
            rows.append(
                {
                    "rank": cand["rank"],
                    "pref_name": name,
                    "parent_chembl_id": cand["parent_chembl_id"],
                    "withdrawn_flag": cand["withdrawn_flag"],
                    "label_tier": record["tier"],
                    "labels_available": record["total_available"],
                    "labels_retrieved": record["n_retrieved"],
                    "effective_times": ";".join(e for e in effective if e),
                    "file": target.name,
                    "retrieved_on": payload.get("_tfm", {}).get("retrieved_on", retrieved_on),
                    "state": state,
                }
            )
            flag = "" if record["n_retrieved"] else "   NO LABEL"
            run.say(
                f"  {cand['rank']:>3}  {name[:30]:<30}  {record['tier']:<12}"
                f"  {record['n_retrieved']:>2} of {record['total_available']:<5}{flag}"
            )

        if new_files:
            updated = dict(known)
            for filename, digest in new_files:
                updated[filename] = digest
            write_provenance(updated)
            run.say(f"\nprovenance   {len(new_files)} hash(es) updated in {PROVENANCE.name} "
                    f"({len(updated)} total)")

        paths.ensure(OUT_TABLE.parent)
        out_rows = rows
        if args.only and OUT_TABLE.exists():
            by_id = {
                r["parent_chembl_id"]: r
                for r in csv.DictReader(OUT_TABLE.open(newline="", encoding="utf-8"))
            }
            for r in rows:
                by_id[r["parent_chembl_id"]] = r
            out_rows = sorted(by_id.values(), key=lambda r: int(r["rank"]))
        with OUT_TABLE.open("w", newline="", encoding="utf-8") as fh:
            writer = csv.DictWriter(fh, fieldnames=list(rows[0].keys()))
            writer.writeheader()
            writer.writerows(out_rows)

        run.say("")
        run.count("compounds fetched this run", fetched)
        run.count("compounds verified against provenance", verified)
        run.count("compounds with at least one label", sum(1 for r in rows if r["labels_retrieved"]))
        run.count("compounds with no FDA label at all", sum(1 for r in rows if not r["labels_retrieved"]))
        for tier in sorted({r["label_tier"] for r in rows}):
            n = sum(1 for r in rows if r["label_tier"] == tier)
            if n:
                run.count(f"resolved at tier: {tier}", n)
        run.count(
            "sampled, more labels available than retrieved",
            sum(1 for r in rows if r["labels_available"] > r["labels_retrieved"]),
        )

        no_label = [r for r in rows if not r["labels_retrieved"]]
        if no_label:
            run.say("")
            run.say("no FDA label, with ChEMBL withdrawn status beside it")
            run.say("-" * 72)
            for r in no_label:
                mark = "withdrawn" if r["withdrawn_flag"] == "1" else "approved elsewhere?"
                run.say(f"  rank {r['rank']:>3}  {r['pref_name'][:34]:<34}  {mark}")

        run.say("")
        run.say(f"written      {OUT_TABLE}")


if __name__ == "__main__":
    main()
