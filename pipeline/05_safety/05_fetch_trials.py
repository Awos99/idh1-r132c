"""Stage 05, step 5: documented paediatric exposure from the registry. SO3.2.

Chapter 3 §3.8. Writes to ``data/raw/clinicaltrials/``, which is immutable.

**The registry search proposes; this pipeline disposes.** Every matching
strategy was measured on 28 November 2026 before this one was chosen.
``EXPANSION[None]`` is a literal match and is case sensitive: "ivosidenib"
returns 64 studies and "IVOSIDENIB" returns 0, while celecoxib gives 422
lowercase, 632 in title case and 12 in upper case. Whether a compound is found
at all would depend on how a sponsor happened to type an intervention name.
``EXPANSION[Term]`` is case insensitive but not specific: methyldopa returns 92
studies under Term, under ``COVERAGE[Contains]``, and under its trade name
Aldomet alike, and **only 17 of those 92 name methyldopa or Aldomet in their own
intervention list**. The other 75 are levodopa and carbidopa trials reached by
concept expansion.

So the query is generous and case insensitive, and membership is decided here,
by matching each study's own listed intervention names against the names step 4
recorded for that exact molecule. Both counts are kept: what the registry
returned, and what survived confirmation. The gap between them is reported
rather than buried.

**Two passes, because the evidence that matters is expensive.** Pass 1 screens
every returned study on a small field list, 367 bytes each. Pass 2 fetches
posted baseline characteristics by NCT id, about 3 kB each, only for confirmed
paediatric studies that have results. That second pass is the only place the
registry says who was actually *enrolled* rather than who the protocol
*admitted*, and the only source of the sex breakdown chapter 1 §1.8 requires.

Usage::

    uv run python pipeline/05_safety/05_fetch_trials.py
    uv run python pipeline/05_safety/05_fetch_trials.py --only CELECOXIB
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
from tfm.run import Run, fail  # noqa: E402

STAGE = "05_safety"
RAW = paths.RAW / "clinicaltrials"
PROVENANCE = RAW / "PROVENANCE.md"
NAMES_TABLE = paths.TABLES / "safety_search_names.csv"
OUT_TABLE = paths.TABLES / "safety_trial_fetch.csv"

USER_AGENT = "tfm-idh1-pipeline/0.1 (academic research; python-urllib)"


def recorded_hashes() -> dict[str, str]:
    if not PROVENANCE.exists():
        return {}
    pattern = re.compile(r"^\|\s*`([^`]+)`\s*\|\s*([0-9a-f]{64})\s*\|", re.M)
    return dict(pattern.findall(PROVENANCE.read_text(encoding="utf-8")))


def get(cfg: dict, params: dict) -> dict:
    exposure = cfg["exposure"]
    url = exposure["base_url"] + "?" + urllib.parse.urlencode(params)
    request = urllib.request.Request(url, headers={"User-Agent": USER_AGENT})
    try:
        with urllib.request.urlopen(request, timeout=exposure["timeout_s"]) as response:
            return json.loads(response.read().decode("utf-8"))
    except urllib.error.HTTPError as exc:
        body = exc.read().decode("utf-8", "replace")[:300]
        fail(f"ClinicalTrials.gov returned HTTP {exc.code}: {exc.reason}\n  {body}")
    except urllib.error.URLError as exc:
        fail(f"ClinicalTrials.gov unreachable: {exc.reason}")
    return {}


def name_clause(cfg: dict, names: list[str]) -> str:
    exposure = cfg["exposure"]
    quoted = " OR ".join(f'"{n}"' for n in names if '"' not in n)
    return f'AREA[{exposure["search_area"]}]EXPANSION[{exposure["expansion"]}]({quoted})'


def screen(cfg: dict, clause: str) -> tuple[list[dict], int]:
    """Pass 1: every study the query returns, on the small field list."""
    exposure = cfg["exposure"]
    studies: list[dict] = []
    token = None
    total = 0
    while True:
        params = {
            "filter.advanced": clause,
            "countTotal": "true",
            "pageSize": str(exposure["page_size"]),
            "fields": ",".join(exposure["fields_screen"]),
        }
        if token:
            params["pageToken"] = token
        page = get(cfg, params)
        time.sleep(exposure["request_pause_s"])
        total = int(page.get("totalCount", total))
        studies.extend(page.get("studies") or [])
        token = page.get("nextPageToken")
        if not token:
            break
    return studies, total


def baselines(cfg: dict, nct_ids: list[str]) -> dict[str, dict]:
    """Pass 2: posted baseline characteristics, by NCT id."""
    exposure = cfg["exposure"]
    out: dict[str, dict] = {}
    step = exposure["ids_per_request"]
    for start in range(0, len(nct_ids), step):
        batch = nct_ids[start : start + step]
        page = get(
            cfg,
            {
                "filter.ids": ",".join(batch),
                "pageSize": str(len(batch)),
                "fields": ",".join(exposure["fields_results"]),
            },
        )
        time.sleep(exposure["request_pause_s"])
        for study in page.get("studies") or []:
            nct = study["protocolSection"]["identificationModule"]["nctId"]
            out[nct] = study
    return out


def intervention_names(study: dict) -> list[str]:
    arms = study.get("protocolSection", {}).get("armsInterventionsModule", {})
    return [str(i.get("name", "")) for i in arms.get("interventions") or []]


def std_ages(study: dict) -> list[str]:
    return study.get("protocolSection", {}).get("eligibilityModule", {}).get("stdAges") or []


def boundary_patterns(names: set[str]) -> list[re.Pattern]:
    """One pattern per name, matching only at a word boundary.

    A bare substring test confirms the wrong molecule whenever one drug's name
    sits inside another's, and this set contains five such pairs: amprenavir
    inside FOSamprenavir, amlodipine inside LEVamlodipine, lorazepam inside
    methylLORAZEPAM (a lormetazepam synonym), and miconazole inside both
    "miconazole 2,6-isomer" (isoconazole) and "Monistat Tioconazole 1". Measured
    on 28 November 2026 it had let two fosamprenavir studies into amprenavir's
    set, NCT00040664 and NCT00296504, and in each pair both molecules are
    separately in the top 100, so the conflation would be invisible.
    """
    # Lookarounds rather than \b, because a name may itself begin or end with a
    # non-word character ("(S)-amlodipine", "Monistat 1") and \b would then
    # demand a word character outside it and never match at all.
    return [
        re.compile(rf"(?<![A-Za-z0-9]){re.escape(n)}(?![A-Za-z0-9])")
        for n in sorted(names)
    ]


_VACCINE_TEXT = re.compile(r"\b(?:vaccin\w*|influenza|immuniz\w*|immunis\w*)\b", re.I)


def confirmed(study: dict, patterns: list[re.Pattern]) -> bool:
    """Does the study's own non-biological intervention list name this small molecule?"""
    arms = study.get("protocolSection", {}).get("armsInterventionsModule", {})
    kept_names = []
    for iv in arms.get("interventions") or []:
        iv_type = (iv.get("type") or "").upper()
        iv_name = str(iv.get("name", ""))
        # Exclude vaccines and biologicals so trade-name collisions (e.g.
        # "Fluval", a Hungarian influenza vaccine colliding with a fluoxetine
        # synonym) never enter a small-molecule candidate's exposure count.
        if iv_type == "BIOLOGICAL" or _VACCINE_TEXT.search(iv_name):
            continue
        kept_names.append(iv_name)
    blob = " | ".join(kept_names).upper()
    return any(p.search(blob) for p in patterns)


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--force", action="store_true")
    parser.add_argument("--only", help="one compound, for a single check")
    args = parser.parse_args()

    with Run(STAGE, "05_fetch_trials", config="safety") as run:
        cfg = run.config
        exposure = cfg["exposure"]
        if not NAMES_TABLE.exists():
            fail(f"no names table at {NAMES_TABLE}; run 04_fetch_names.py first")

        with NAMES_TABLE.open(newline="", encoding="utf-8") as fh:
            name_rows = list(csv.DictReader(fh))

        by_compound: dict[str, dict] = {}
        for r in name_rows:
            entry = by_compound.setdefault(
                r["pref_name"],
                {"rank": int(r["rank"]), "chembl_id": r["parent_chembl_id"], "names": []},
            )
            entry["names"].append(r["search_name"])

        order = sorted(by_compound.items(), key=lambda kv: kv[1]["rank"])
        if args.only:
            order = [kv for kv in order if kv[0].upper() == args.only.upper()]
            if not order:
                fail(f"{args.only} is not in {NAMES_TABLE.name}")

        paths.ensure(RAW)
        known = recorded_hashes()
        child = exposure["paediatric_std_age"]
        run.say(f"raw tier     {RAW}")
        run.say(f"query        EXPANSION[{exposure['expansion']}] over AREA[{exposure['search_area']}], "
                "generous and case insensitive")
        run.say(f"confirmation {'on' if exposure['confirm_against_intervention_names'] else 'OFF'}, "
                "against each study's own intervention names")
        run.say(f"paediatric   stdAges contains {child}, applied to the confirmed set")
        run.say("")

        rows: list[dict] = []
        new_files: list[tuple[str, str]] = []
        fetched = verified = 0

        for pref_name, entry in order:
            target = RAW / f"{entry['chembl_id']}.json"
            upper_names = {n.upper() for n in entry["names"]}
            patterns = boundary_patterns(upper_names)

            if target.exists() and not args.force:
                digest = paths.sha256(target)
                if target.name in known and known[target.name] != digest:
                    fail(f"{target.name} does not match PROVENANCE.md; data/raw was altered")
                payload = json.loads(target.read_text(encoding="utf-8"))
                verified += 1
            else:
                clause = name_clause(cfg, entry["names"])
                returned, total = screen(cfg, clause)
                if total > exposure["warn_above_studies"]:
                    run.say(
                        f"  WARNING {pref_name}: the query returned {total:,} studies, "
                        "which suggests a name in the list is matching something generic"
                    )

                kept = [s for s in returned if confirmed(s, patterns)] \
                    if exposure["confirm_against_intervention_names"] else returned
                paed = [s for s in kept if child in std_ages(s)]
                with_results = [
                    s["protocolSection"]["identificationModule"]["nctId"]
                    for s in paed
                    if s.get("hasResults")
                ]
                baseline = baselines(cfg, with_results) if with_results else {}

                payload = {
                    "query": clause,
                    "returned_by_query": total,
                    "confirmed": len(kept),
                    "paediatric": len(paed),
                    # Only confirmed studies are stored. The rejected ones are
                    # counted, not kept: 75 of methyldopa's 92 were trials of a
                    # different drug and keeping them would invite their reuse.
                    "studies": paed,
                    "baseline": baseline,
                    "_tfm": {
                        "compound": pref_name,
                        "parent_chembl_id": entry["chembl_id"],
                        "names_searched": entry["names"],
                        "retrieved_on": datetime.now(timezone.utc).strftime("%Y-%m-%d"),
                        "source": exposure["source"],
                    },
                }
                target.write_text(json.dumps(payload, indent=1), encoding="utf-8")
                new_files.append((target.name, paths.sha256(target)))
                fetched += 1

            rows.append(
                {
                    "rank": entry["rank"],
                    "pref_name": pref_name,
                    "parent_chembl_id": entry["chembl_id"],
                    "names_searched": len(entry["names"]),
                    "returned_by_query": payload["returned_by_query"],
                    "confirmed": payload["confirmed"],
                    "rejected": payload["returned_by_query"] - payload["confirmed"],
                    "paediatric": payload["paediatric"],
                    "paediatric_with_results": len(payload.get("baseline") or {}),
                    "file": target.name,
                    "retrieved_on": payload["_tfm"]["retrieved_on"],
                }
            )
            mark = ""
            if not payload["confirmed"]:
                mark = "   NO CONFIRMED RECORD"
            elif not payload["paediatric"]:
                mark = "   adults only"
            run.say(
                f"  {entry['rank']:>3}  {pref_name[:24]:<24}"
                f"  query {payload['returned_by_query']:>5}"
                f"  confirmed {payload['confirmed']:>4}"
                f"  paediatric {payload['paediatric']:>3}"
                f"  posted {len(payload.get('baseline') or {}):>2}{mark}"
            )

        if new_files:
            updated = dict(known)
            for filename, digest in new_files:
                updated[filename] = digest
            history = ""
            if PROVENANCE.exists():
                existing = PROVENANCE.read_text(encoding="utf-8")
                m = re.search(r"(## Re-retrieval record.*?)(?=\n\| file \| sha256 \|)", existing, re.S)
                if m:
                    history = m.group(1).strip() + "\n\n"
            header = (
                "# data/raw/clinicaltrials\n\n"
                "**What.** ClinicalTrials.gov records for the stage 04 top 100, one JSON per\n"
                "compound. Each file carries the exact query, how many studies the query\n"
                "returned, how many of those named the molecule in their own intervention\n"
                "list, and the full record of every confirmed study classified\n"
                "`StdAge: CHILD`, plus posted baseline characteristics where they exist.\n\n"
                "**Whence.** https://clinicaltrials.gov/api/v2/studies\n\n"
                "**Under what terms.** ClinicalTrials.gov terms and conditions. The records\n"
                "are US Government work; the data is submitted by study sponsors, who are\n"
                "responsible for its accuracy.\n\n"
                "**By which script.** `pipeline/05_safety/05_fetch_trials.py`, parameters in\n"
                "`config/safety.yaml`, names from `04_fetch_names.py`.\n\n"
                "**What is deliberately NOT stored.** Studies the query returned but whose\n"
                "intervention list does not name the molecule. 75 of methyldopa's 92 matches\n"
                "were levodopa and carbidopa trials reached by concept expansion; they are\n"
                "counted in `rejected` and discarded, because keeping them in the raw tier\n"
                "would invite their reuse as if they were exposure data.\n\n"
                "**Why these files are never refreshed in place.** The registry grows\n"
                "continuously, so a count of paediatric studies is true only on its\n"
                "retrieval date.\n\n"
                + history
                + "| file | sha256 |\n|---|---|\n"
            )
            lines = [header] + [f"| `{fn}` | {dg} |\n" for fn, dg in sorted(updated.items())]
            PROVENANCE.write_text("".join(lines), encoding="utf-8")
            run.say(f"\nprovenance   {len(new_files)} hash(es) updated ({len(updated)} total)")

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
        run.count("studies returned by the queries", sum(r["returned_by_query"] for r in rows))
        run.count("studies confirmed by their own intervention names", sum(r["confirmed"] for r in rows))
        run.count("studies rejected as a different drug", sum(r["rejected"] for r in rows))
        run.count("compounds in no confirmed study at all", sum(1 for r in rows if not r["confirmed"]))
        run.count("compounds with studies but none paediatric", sum(1 for r in rows if r["confirmed"] and not r["paediatric"]))
        run.count("compounds with at least one paediatric study", sum(1 for r in rows if r["paediatric"]))
        run.count("compounds with posted paediatric baseline data", sum(1 for r in rows if r["paediatric_with_results"]))
        run.say("")
        run.say(f"written      {OUT_TABLE}")


if __name__ == "__main__":
    main()
