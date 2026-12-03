"""Stage 05, step 4: the names under which to search for each compound.

Chapter 3 §3.8. Writes to ``data/raw/chembl_synonyms/``, which is immutable,
and reuses the openFDA labels already in ``data/raw/openfda/``.

**Why this step exists at all.** ClinicalTrials.gov does not know these
compounds by ChEMBL's ``pref_name``. Searched exactly, METHYLDOPATE returns
nothing, because the registry records that drug as methyldopa. Searched
loosely, it returns 92 studies of which the first is about levodopa and
carbidopa. Neither number is about the compound in the shortlist.

**The rule this step obeys.** No equivalence between two drug names is asserted
by this pipeline unless ChEMBL or openFDA asserts it first, for that exact
molecule. Every search name carries the source that supplied it, so a later
reader can see that "Aldomet" came from ChEMBL's ``TRADE_NAME`` synonym for
CHEMBL1200432 and not from anybody's recollection. Guessing that methyldopate
and methyldopa are the same drug would be correct and would still be the wrong
way to build this.

**What is deliberately left out.** ``RESEARCH_CODE`` synonyms such as
NSC-760088 are not how a registry records an intervention, and ``MERCK_INDEX``
entries are descriptive chemistry rather than names. Names shorter than
``min_name_chars`` are dropped, because a short string matches too much even
under exact phrase matching.

Usage::

    uv run python pipeline/05_safety/04_fetch_names.py
    uv run python pipeline/05_safety/04_fetch_names.py --force
"""

from __future__ import annotations

import argparse
import csv
import json
import re
import sys
import time
import urllib.error
import urllib.request
from datetime import datetime, timezone
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "src"))

from tfm import paths  # noqa: E402
from tfm.labels import is_single_substance, is_wrong_depot_ester  # noqa: E402
from tfm.run import Run, fail  # noqa: E402

STAGE = "05_safety"
RAW = paths.RAW / "chembl_synonyms"
PROVENANCE = RAW / "PROVENANCE.md"
OPENFDA = paths.RAW / "openfda"
CANDIDATES = paths.TABLES / "safety_candidates.csv"
FETCH_TABLE = paths.TABLES / "safety_label_fetch.csv"
OUT_TABLE = paths.TABLES / "safety_search_names.csv"

USER_AGENT = "tfm-idh1-pipeline/0.1 (academic research; python-urllib)"


def recorded_hashes() -> dict[str, str]:
    if not PROVENANCE.exists():
        return {}
    pattern = re.compile(r"^\|\s*`([^`]+)`\s*\|\s*([0-9a-f]{64})\s*\|", re.M)
    return dict(pattern.findall(PROVENANCE.read_text(encoding="utf-8")))


def fetch_molecule(url: str) -> dict:
    request = urllib.request.Request(url, headers={"User-Agent": USER_AGENT})
    try:
        with urllib.request.urlopen(request, timeout=120) as response:
            return json.loads(response.read().decode("utf-8"))
    except urllib.error.HTTPError as exc:
        if exc.code in (404, 500, 502, 503, 504):
            return {}
        fail(f"ChEMBL returned HTTP {exc.code} for {url}: {exc.reason}")
    except urllib.error.URLError as exc:
        fail(f"ChEMBL unreachable: {exc.reason}")
    return {}


def openfda_names(chembl_id: str, pref_name: str, single_only: bool) -> tuple[list[tuple[str, str]], int]:
    """Names from this molecule's own FDA labels, and how many labels were skipped.

    A label covering more than one active substance is skipped when
    ``single_only`` is set, because its substance list is the product's full
    ingredient list rather than a set of names for the candidate. Benzyl
    benzoate's topical label supplied WATER, GLYCERIN and FD&C YELLOW NO. 5
    this way, and WATER then matched 502 registry studies.
    """
    stem = f"{chembl_id}_{re.sub(r'[^A-Za-z0-9]+', '_', pref_name).strip('_').upper()}"
    path = OPENFDA / f"{stem}.json"
    if not path.exists():
        return [], 0
    payload = json.loads(path.read_text(encoding="utf-8"))
    out: list[tuple[str, str]] = []
    skipped = 0
    for label in payload.get("results") or []:
        if single_only and not is_single_substance(label):
            skipped += 1
            continue
        if is_wrong_depot_ester(label, pref_name):
            skipped += 1
            continue
        openfda = label.get("openfda", {})
        for field, source in (
            ("generic_name", "openfda:generic_name"),
            ("brand_name", "openfda:brand_name"),
            ("substance_name", "openfda:substance_name"),
        ):
            for value in openfda.get(field) or []:
                out.append((str(value), source))
    return out, skipped


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--force", action="store_true")
    args = parser.parse_args()

    with Run(STAGE, "04_fetch_names", config="safety") as run:
        cfg = run.config
        names_cfg = cfg["names"]

        if not CANDIDATES.exists():
            fail(f"no candidate table at {CANDIDATES}; run 01_candidates.py first")
        with CANDIDATES.open(newline="", encoding="utf-8") as fh:
            candidates = list(csv.DictReader(fh))

        paths.ensure(RAW)
        known = recorded_hashes()
        wanted_types = set(names_cfg["chembl_syn_types"])
        min_chars = names_cfg["min_name_chars"]

        run.say(f"raw tier     {RAW}")
        run.say(f"syn types    {sorted(wanted_types)}")
        run.say(f"min chars    {min_chars}")
        run.say(f"openfda      {'reused' if names_cfg['use_openfda_names'] else 'not used'}")
        run.say("")

        rows: list[dict] = []
        new_files: list[tuple[str, str]] = []
        skipped_total: dict[str, int] = {}
        fetched = verified = 0

        for cand in candidates:
            chembl_id = cand["parent_chembl_id"]
            pref_name = cand["pref_name"]
            target = RAW / f"{chembl_id}.json"

            if target.exists() and not args.force:
                digest = paths.sha256(target)
                if target.name in known and known[target.name] != digest:
                    fail(f"{target.name} does not match PROVENANCE.md; data/raw was altered")
                molecule = json.loads(target.read_text(encoding="utf-8"))
                verified += 1
            else:
                url = names_cfg["chembl_molecule_url"].format(chembl_id=chembl_id)
                molecule = fetch_molecule(url)
                molecule["_tfm"] = {
                    "compound": pref_name,
                    "parent_chembl_id": chembl_id,
                    "retrieved_on": datetime.now(timezone.utc).strftime("%Y-%m-%d"),
                    "url": url,
                }
                target.write_text(json.dumps(molecule, indent=1), encoding="utf-8")
                new_files.append((target.name, paths.sha256(target)))
                fetched += 1
                time.sleep(names_cfg["request_pause_s"])

            # Candidates, each with the source that supplied it. The pref_name
            # is always searched, so a compound is never searched under a
            # synonym alone.
            proposed: list[tuple[str, str]] = [(pref_name, "chembl:pref_name")]
            for syn in molecule.get("molecule_synonyms") or []:
                syn_type = syn.get("syn_type") or "OTHER"
                if syn_type in wanted_types and syn.get("molecule_synonym"):
                    proposed.append((str(syn["molecule_synonym"]), f"chembl:{syn_type}"))
            skipped_labels = 0
            if names_cfg["use_openfda_names"]:
                extra, skipped_labels = openfda_names(
                    chembl_id, pref_name, names_cfg["openfda_single_substance_only"]
                )
                proposed.extend(extra)

            # De-duplicated case-insensitively, first source kept, order stable.
            seen: dict[str, str] = {}
            dropped_short = 0
            for name, source in proposed:
                cleaned = " ".join(str(name).split())
                key = cleaned.upper()
                if len(cleaned) < min_chars:
                    dropped_short += 1
                    continue
                if key not in seen:
                    seen[key] = source

            for name_upper, source in seen.items():
                rows.append(
                    {
                        "rank": cand["rank"],
                        "pref_name": pref_name,
                        "parent_chembl_id": chembl_id,
                        "search_name": name_upper,
                        "source": source,
                    }
                )
            notes = []
            if dropped_short:
                notes.append(f"{dropped_short} too short")
            if skipped_labels:
                notes.append(f"{skipped_labels} multi-substance labels skipped")
            run.say(
                f"  {cand['rank']:>3}  {pref_name[:28]:<28}  {len(seen):>2} names"
                + (f"  ({', '.join(notes)})" if notes else "")
            )
            skipped_total[pref_name] = skipped_labels

        if new_files:
            updated = dict(known)
            for filename, digest in new_files:
                updated[filename] = digest
            header = (
                "# data/raw/chembl_synonyms\n\n"
                "**What.** ChEMBL's full molecule record for each of the stage 04 top 100,\n"
                "retrieved for its `molecule_synonyms` list. The names in it are what\n"
                "`pipeline/05_safety/05_fetch_trials.py` searches ClinicalTrials.gov under.\n\n"
                "**Whence.** https://www.ebi.ac.uk/chembl/api/data/molecule/{id}.json\n\n"
                "**Under what terms.** ChEMBL is released under CC BY-SA 3.0.\n\n"
                "**By which script.** `pipeline/05_safety/04_fetch_names.py`, parameters in\n"
                "`config/safety.yaml`.\n\n"
                "**Why a separate source from `data/raw/chembl/`.** The stage 02 extract\n"
                "pinned its field list in `config/library.yaml` and `molecule_synonyms` is\n"
                "not in it. Re-fetching that extract with an extra field would change the\n"
                "library underneath results already reported, so the synonyms are a new\n"
                "source with their own provenance rather than an edit to an old one.\n\n"
                "| file | sha256 |\n|---|---|\n"
            )
            lines = [header] + [f"| `{fn}` | {dg} |\n" for fn, dg in sorted(updated.items())]
            PROVENANCE.write_text("".join(lines), encoding="utf-8")
            run.say(f"\nprovenance   {len(new_files)} hash(es) updated ({len(updated)} total)")

        paths.ensure(OUT_TABLE.parent)
        with OUT_TABLE.open("w", newline="", encoding="utf-8") as fh:
            writer = csv.DictWriter(fh, fieldnames=list(rows[0].keys()))
            writer.writeheader()
            writer.writerows(rows)

        run.say("")
        run.count("molecules fetched this run", fetched)
        run.count("molecules verified against provenance", verified)
        run.count("search names in total", len(rows))
        per = {}
        for r in rows:
            per.setdefault(r["pref_name"], 0)
            per[r["pref_name"]] += 1
        run.count("compounds with only their pref_name", sum(1 for v in per.values() if v == 1))
        run.say(f"  median names per compound: {sorted(per.values())[len(per) // 2]}")
        run.say(f"  most names: {max(per.items(), key=lambda kv: kv[1])}")

        by_source: dict[str, int] = {}
        for r in rows:
            by_source[r["source"]] = by_source.get(r["source"], 0) + 1
        run.say("")
        run.say("where the search names came from")
        run.say("-" * 72)
        for source, n in sorted(by_source.items(), key=lambda kv: -kv[1]):
            run.count(source, n)

        run.count(
            "multi-substance labels skipped as name sources",
            sum(skipped_total.values()),
        )
        run.count(
            "compounds for which every label was multi-substance",
            sum(1 for name, n in skipped_total.items() if n and not any(
                r["pref_name"] == name and r["source"].startswith("openfda") for r in rows)),
        )

        benzyl = [r["search_name"] for r in rows if r["pref_name"] == "BENZYL BENZOATE"]
        if benzyl:
            run.say("")
            run.say(f"the case that motivated the single-substance rule: BENZYL BENZOATE -> {benzyl}")

        methyldopate = [r["search_name"] for r in rows if r["pref_name"] == "METHYLDOPATE"]
        if methyldopate:
            run.say("")
            run.say(f"the case that motivated this step: METHYLDOPATE -> {methyldopate}")

        run.say("")
        run.say(f"written      {OUT_TABLE}")


if __name__ == "__main__":
    main()
