"""Stage 05, step 3: what does each label say about children? SO3.1.

Chapter 3 §3.8. Reads the labels retrieved in step 2 and places each on a
ladder. Retrieves nothing.

**Polarity before age, and the order is load-bearing.** Oxiconazole's
NDA019828 label reads: "these indications for which oxiconazole nitrate cream
has been shown to be effective rarely occur in children below the age of 12".
A rule that looks for an age first reads that as "established from age 12",
which is the reverse of what the sentence says. So the sentence's polarity is
settled first, and an age is extracted only from inside a clause already found
to establish use. The trap is recorded in ``config/safety.yaml`` beside the
patterns.

**One rung per label, not per molecule.** Celecoxib's three innovator labels
disagree: CELEBREX and VYSCOXA establish use from age 2 for juvenile
rheumatoid arthritis, ELYXYB states that paediatric use is not established for
migraine. Both are correct, because paediatric establishment attaches to an
indication. A molecule whose labels disagree is reported as ``mixed`` with the
breakdown, never collapsed to a single verdict, and the disagreement is split
by whether anything establishes use: ``mixed_establishing`` against
``mixed_not_establishing``. One status for both was wrong, and measurably so.
14 of the 22 disagreeing compounds establish nothing, among them sitagliptin
(``not_established=23;silent=2``) and chlorpheniramine, whose mix contains a
contraindication, and a single ``mixed`` placed them one rung below an approved
paediatric indication on the axis step 7 cross-tabulates.

**Silence is not an unreadable statement.** A label with no paediatric section
is ``silent``. A label with one this rule cannot parse is ``mentioned_only``,
and it carries that section's text so a reader can settle it. The broader
sections are still read for a verdict, because Ecoza's indications clause ("in
patients 12 years of age and older") and Tuxarin's ("contraindicated in
pediatric patients under 12") are genuine findings, but a non-paediatric
section can no longer make a label ``mentioned_only``: that quoted an
indications sentence which never mentions children as the evidence for a
paediatric verdict, in 108 of 146 rows, and the evidence column is the only
check this step offers.

**A regex over prose is not evidence, so it does not have to be believed.**
Every classification carries the verbatim sentence it was made from into
``safety_label_statements.csv``, one row per label, and any label matching both
a positive and a negative pattern, or neither, is flagged for reading. The
project convention is to verify anything load-bearing a second, independent
way; here the second way is the sentence itself, printed beside the verdict.
The four calibration cases below are checked on every run and the step stops if
any of them moves, so a later edit to a pattern cannot silently change a
verdict that chapter 1 already quotes.

Usage::

    uv run python pipeline/05_safety/03_label_status.py
    uv run python pipeline/05_safety/03_label_status.py --show CELECOXIB
"""

from __future__ import annotations

import argparse
import csv
import json
import re
import sys
from collections import Counter
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "src"))

from tfm import paths  # noqa: E402
from tfm.labels import substances  # noqa: E402
from tfm.run import Run, fail, load_config  # noqa: E402

STAGE = "05_safety"
RAW = paths.RAW / "openfda"
FETCH_TABLE = paths.TABLES / "safety_label_fetch.csv"
PER_LABEL = paths.TABLES / "safety_label_statements.csv"
PER_COMPOUND = paths.TABLES / "safety_regulatory_status.csv"

#: Checked on every run. Three are the positive controls, whose label wording
#: chapter 1 §1.1 already quotes, and the fourth is the polarity trap. If any
#: of these moves, a pattern edit has changed a published claim and the step
#: stops rather than writing a table.
CALIBRATION = {
    "IVOSIDENIB": "not_established",
    "VORASIDENIB": "established",
    "OLUTASIDENIB": "not_established",
    "OXICONAZOLE": "mixed_not_establishing",
}

#: Vorasidenib's label establishes paediatric use with an age, and chapter 1
#: states that age. Amlodipine is the combination-label regression guard: before
#: ``combination_labels`` was honoured this step reported 10, read off Caduet's
#: statement about atorvastatin, where amlodipine's own labels say 6 to 17.
CALIBRATION_AGE = {"VORASIDENIB": 12.0, "AMLODIPINE": 6.0}


def sentence_around(text: str, start: int, end: int, cap: int) -> str:
    """The sentence containing a match, so a verdict can be read against it."""
    left = max(text.rfind(". ", 0, start), text.rfind("\n", 0, start))
    left = 0 if left < 0 else left + 1
    right = text.find(". ", end)
    right = len(text) if right < 0 else right + 1
    out = " ".join(text[left:right].split())
    return out[:cap].strip()


def first_match(patterns: list[str], text: str) -> re.Match | None:
    for pattern in patterns:
        match = re.search(pattern, text, re.I)
        if match:
            return match
    return None


def age_from(clause: str, patterns: list[str]) -> tuple[float | None, str]:
    """Minimum age in years, read only from inside an establishing clause."""
    best: float | None = None
    raw = ""
    for pattern in patterns:
        for match in re.finditer(pattern, clause, re.I):
            value = float(match.group(1))
            years = value / 12.0 if re.search(r"months?", match.group(0), re.I) else value
            if best is None or years < best:
                best, raw = years, " ".join(match.group(0).split())
    return best, raw


def classify_label(label: dict, cls: dict, sections: list[str]) -> dict:
    """Place one label on the ladder, carrying its own evidence."""
    text_by_section = {}
    for name in sections:
        value = label.get(name)
        if value:
            text_by_section[name] = " ".join(value) if isinstance(value, list) else str(value)
    if not text_by_section:
        return {
            "rung": "silent",
            "section": "",
            "age_years": "",
            "age_text": "",
            "evidence": "",
            "ambiguous": 0,
            "ambiguous_why": "no paediatric section on this label",
        }

    cap = cls["verbatim_chars"]
    # Sections are consulted in the configured order, so the dedicated
    # paediatric section decides when it exists and the broader sections are
    # only reached when it does not.
    for name, text in text_by_section.items():
        contra = first_match(cls["contraindicated_patterns"], text)
        positive = first_match(cls["positive_patterns"], text)
        negative = first_match(cls["negative_patterns"], text)

        if contra:
            return {
                "rung": "contraindicated",
                "section": name,
                "age_years": "",
                "age_text": "",
                "evidence": sentence_around(text, *contra.span(), cap),
                "ambiguous": 0,
                "ambiguous_why": "",
            }
        if positive:
            clause = sentence_around(text, *positive.span(), cap)
            age, age_text = age_from(clause, cls["age_patterns"])
            return {
                "rung": "established",
                "section": name,
                "age_years": "" if age is None else round(age, 2),
                "age_text": age_text,
                "evidence": clause,
                "ambiguous": 1 if negative else 0,
                # A negative alongside a positive is usually a scope limit on an
                # established use ("not studied beyond six months"), not a
                # contradiction, but it is never assumed to be.
                "ambiguous_why": (
                    "also matches a not-established pattern: "
                    + sentence_around(text, *negative.span(), cap)
                )
                if negative
                else "",
            }
        if negative:
            return {
                "rung": "not_established",
                "section": name,
                "age_years": "",
                "age_text": "",
                "evidence": sentence_around(text, *negative.span(), cap),
                "ambiguous": 0,
                "ambiguous_why": "",
            }

    # Nothing matched anywhere. Whether that is silence or paediatric prose this
    # rule failed to recognise depends on whether the label HAS a paediatric
    # section, and the two must not be confused: one is a label that says
    # nothing about children, the other is a label that says something this
    # step could not read. Quoting whichever section came first made the second
    # claim with the first label's evidence, and for 108 of 146 rows the
    # evidence was an indications sentence that never mentions children.
    present = [n for n in cls["paediatric_sections"] if n in text_by_section]
    if present:
        name = present[0]
        return {
            "rung": "mentioned_only",
            "section": name,
            "age_years": "",
            "age_text": "",
            "evidence": " ".join(text_by_section[name].split())[:cap],
            "ambiguous": 1,
            "ambiguous_why": "paediatric section present but matched no pattern; read it",
        }
    return {
        "rung": "silent",
        "section": "",
        "age_years": "",
        "age_text": "",
        "evidence": "",
        "ambiguous": 0,
        "ambiguous_why": (
            "no paediatric section on this label; the broader sections were read "
            "for a verdict and gave none"
        ),
    }


def aggregate(label_rows: list[dict]) -> dict:
    """One compound's answer, keeping disagreement visible."""
    if not label_rows:
        return {
            "status": "no_label",
            "min_age_years": "",
            "age_text": "",
            "n_labels": 0,
            "rung_breakdown": "",
            "n_ambiguous": 0,
            "evidence": "",
            "evidence_label": "",
            "evidence_effective": "",
            "evidence_substances": "",
            "age_from_combination": 0,
            "n_combination_labels": 0,
        }

    rungs = Counter(r["rung"] for r in label_rows)
    distinct = set(rungs)
    established = [r for r in label_rows if r["rung"] == "established"]
    # Disagreement is split by whether anything establishes paediatric use. One
    # status for both cases ranked sitagliptin (not_established=23;silent=2) and
    # chlorpheniramine (whose mix holds a contraindication) one rung below an
    # approved paediatric indication; 14 of 22 established nothing.
    if len(distinct) == 1:
        status = next(iter(distinct))
    elif established:
        status = "mixed_establishing"
    else:
        status = "mixed_not_establishing"

    aged = [r for r in established if r["age_years"] != ""]
    # A single-substance label is preferred for the age, because a combination
    # product's paediatric section may be establishing the other ingredient.
    single = [r for r in aged if r["n_substances"] <= 1]
    age_from_combination = 0
    if single:
        decisive = min(single, key=lambda r: float(r["age_years"]))
    elif aged:
        decisive = min(aged, key=lambda r: float(r["age_years"]))
        age_from_combination = 1
    elif established:
        decisive = established[0]
    else:
        # No establishing label: quote the most restrictive thing on record.
        order = {"contraindicated": 0, "not_established": 1, "mentioned_only": 2, "silent": 3}
        decisive = sorted(label_rows, key=lambda r: order.get(r["rung"], 9))[0]

    return {
        "status": status,
        "min_age_years": decisive["age_years"] if decisive["rung"] == "established" else "",
        "age_text": decisive["age_text"] if decisive["rung"] == "established" else "",
        "n_labels": len(label_rows),
        "rung_breakdown": ";".join(f"{k}={v}" for k, v in sorted(rungs.items())),
        "n_ambiguous": sum(r["ambiguous"] for r in label_rows),
        "evidence": decisive["evidence"],
        "evidence_label": decisive["label_id"],
        "evidence_effective": decisive["effective_time"],
        "evidence_substances": "+".join(decisive["substances"]),
        "age_from_combination": age_from_combination,
        "n_combination_labels": sum(1 for r in label_rows if r["n_substances"] > 1),
    }


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--show", help="print every label statement for one compound")
    args = parser.parse_args()

    with Run(STAGE, "03_label_status", config="safety") as run:
        cfg = run.config
        cls = cfg["classification"]
        sections = cfg["regulatory"]["sections"]

        if not FETCH_TABLE.exists():
            fail(f"no fetch table at {FETCH_TABLE}; run 02_fetch_labels.py first")
        with FETCH_TABLE.open(newline="", encoding="utf-8") as fh:
            fetched = list(csv.DictReader(fh))

        run.say(f"labels from  {RAW}")
        run.say(f"sections     {sections}")
        run.say(f"ladder       {cls['rungs']}")
        run.say(f"polarity     {'before age' if cls['polarity_first'] else 'AFTER AGE, WRONG'}")
        run.say("")

        per_label: list[dict] = []
        per_compound: list[dict] = []

        for row in fetched:
            path = RAW / row["file"]
            if not path.exists():
                fail(f"{row['file']} is missing; data/raw/openfda has been altered")
            payload = json.loads(path.read_text(encoding="utf-8"))
            labels = payload.get("results") or []

            rows_here = []
            for label in labels:
                openfda = label.get("openfda", {})
                verdict = classify_label(label, cls, sections)
                subs = substances(label)
                verdict.update(
                    {
                        "substances": subs,
                        "n_substances": len(subs),
                        "rank": row["rank"],
                        "pref_name": row["pref_name"],
                        "label_id": (openfda.get("application_number") or ["?"])[0],
                        "brand_name": (openfda.get("brand_name") or [""])[0],
                        "route": "+".join(openfda.get("route") or []),
                        "effective_time": label.get("effective_time", ""),
                        "set_id": label.get("set_id", ""),
                    }
                )
                rows_here.append(verdict)

            per_label.extend(rows_here)
            summary = aggregate(rows_here)
            summary.update(
                {
                    "rank": int(row["rank"]),
                    "pref_name": row["pref_name"],
                    "parent_chembl_id": row["parent_chembl_id"],
                    "withdrawn_flag": row["withdrawn_flag"],
                    "label_tier": row["label_tier"],
                    "labels_available": row["labels_available"],
                    "retrieved_on": row["retrieved_on"],
                }
            )
            per_compound.append(summary)

        # -- the calibration gate, before anything is written ---------------
        by_name = {r["pref_name"].upper(): r for r in per_compound}
        problems = []
        for name, expected in CALIBRATION.items():
            got = by_name.get(name, {}).get("status")
            if got != expected:
                problems.append(f"{name}: expected {expected}, got {got}")
        for name, expected_age in CALIBRATION_AGE.items():
            got_age = by_name.get(name, {}).get("min_age_years")
            if got_age == "" or float(got_age) != expected_age:
                problems.append(f"{name}: expected minimum age {expected_age}, got {got_age!r}")
        if problems:
            fail(
                "the calibration cases moved, so a pattern edit has changed a "
                "verdict chapter 1 already quotes:\n  " + "\n  ".join(problems)
            )
        run.say(f"calibration  {len(CALIBRATION)} cases hold, including the oxiconazole trap")
        run.say("")

        per_compound.sort(key=lambda r: r["rank"])
        per_label.sort(key=lambda r: (int(r["rank"]), r["label_id"]))

        paths.ensure(PER_LABEL.parent)
        label_fields = [
            "rank", "pref_name", "label_id", "brand_name", "route", "effective_time",
            "rung", "age_years", "age_text", "section", "n_substances", "ambiguous",
            "ambiguous_why", "evidence", "set_id",
        ]
        with PER_LABEL.open("w", newline="", encoding="utf-8") as fh:
            writer = csv.DictWriter(fh, fieldnames=label_fields, extrasaction="ignore")
            writer.writeheader()
            writer.writerows(per_label)

        compound_fields = [
            "rank", "pref_name", "parent_chembl_id", "withdrawn_flag", "status",
            "min_age_years", "age_text", "n_labels", "labels_available", "label_tier",
            "rung_breakdown", "n_ambiguous", "n_combination_labels",
            "age_from_combination", "evidence_label", "evidence_substances",
            "evidence_effective", "evidence", "retrieved_on",
        ]
        with PER_COMPOUND.open("w", newline="", encoding="utf-8") as fh:
            writer = csv.DictWriter(fh, fieldnames=compound_fields, extrasaction="ignore")
            writer.writeheader()
            writer.writerows(per_compound)

        # -- report ----------------------------------------------------------
        run.count("compounds classified", len(per_compound))
        run.count("labels classified", len(per_label))
        statuses = Counter(r["status"] for r in per_compound)
        run.say("")
        run.say("regulatory paediatric status of the top 100")
        run.say("-" * 72)
        for status in cls["compound_statuses"]:
            if statuses.get(status):
                run.count(status, statuses[status])
        unknown = set(statuses) - set(cls["compound_statuses"])
        if unknown:
            fail(f"statuses missing from config classification.compound_statuses: {sorted(unknown)}")

        aged = [r for r in per_compound if r["min_age_years"] != ""]
        run.say("")
        run.say("labels that establish paediatric use, with the age they establish it from")
        run.say("-" * 72)
        for r in sorted(aged, key=lambda r: float(r["min_age_years"])):
            run.say(
                f"  rank {r['rank']:>3}  {r['pref_name'][:26]:<26}"
                f"  from {float(r['min_age_years']):>5.2f} y  ({r['age_text']})"
            )
        run.count("compounds with an establishing age on the label", len(aged))
        under12 = [r for r in aged if float(r["min_age_years"]) < 12]
        run.count("of those, established below age 12", len(under12))

        mixed = [r for r in per_compound if r["status"].startswith("mixed")]
        run.say("")
        run.say("molecules whose own labels disagree, split by whether any establishes")
        run.say("-" * 72)
        for r in mixed:
            mark = "establishes" if r["status"] == "mixed_establishing" else "establishes NOTHING"
            run.say(
                f"  rank {r['rank']:>3}  {r['pref_name'][:22]:<22}  {mark:<19}"
                f"  {r['rung_breakdown']}"
            )
        run.count("compounds with disagreeing labels", len(mixed))
        run.count(
            "of those, at least one label establishes paediatric use",
            sum(1 for r in mixed if r["status"] == "mixed_establishing"),
        )
        run.count(
            "of those, no label establishes anything",
            sum(1 for r in mixed if r["status"] == "mixed_not_establishing"),
        )

        combo = [r for r in per_compound if r["age_from_combination"]]
        if combo:
            run.say("")
            run.say("ages read off a combination label, which may belong to the other ingredient")
            run.say("-" * 72)
            for r in combo:
                run.say(
                    f"  rank {r['rank']:>3}  {r['pref_name'][:22]:<22}"
                    f"  {r['min_age_years']} y from {r['evidence_label']}"
                    f"  ({r['evidence_substances']})"
                )
        run.count("compounds whose age came only from a combination label", len(combo))
        run.count(
            "compounds with at least one combination label among theirs",
            sum(1 for r in per_compound if r["n_combination_labels"]),
        )

        flagged = [r for r in per_compound if r["n_ambiguous"]]
        run.count("compounds with at least one label flagged for reading", len(flagged))

        run.say("")
        run.say("the three controls, whose wording chapter 1 quotes")
        run.say("-" * 72)
        for name in ("OLUTASIDENIB", "IVOSIDENIB", "VORASIDENIB"):
            r = by_name[name]
            run.say(f"  {name:<14} {r['status']:<16} {r['evidence'][:150]}")

        if args.show:
            run.say("")
            run.say(f"every label statement for {args.show.upper()}")
            run.say("-" * 72)
            for r in per_label:
                if r["pref_name"].upper() == args.show.upper():
                    run.say(f"  {r['label_id']}  {r['brand_name'][:22]:<22} {r['route'][:10]:<10} {r['rung']}")
                    run.say(f"      {r['evidence'][:300]}")

        run.say("")
        run.say(f"written      {PER_LABEL}")
        run.say(f"written      {PER_COMPOUND}")


if __name__ == "__main__":
    main()
