"""Stage 05, step 7: the safety axis, reported beside the binding axis. SO3.3.

Chapter 3 §3.8. Joins steps 1, 3 and 6. Retrieves nothing.

**This step deliberately computes no combined score, and that is the
requirement rather than an omission.** Chapter 1 commits the work to keeping
the axes apart "rather than merged into a single weighted score, since
arbitrary weights are the standard failure mode of multi-criteria screening".
So the output is a table with a binding column and safety columns, and a
cross-tabulation. Any later step that multiplies them together has broken
SO3.3.

**What the safety axis is made of.** Two independent sources, neither of which
reaches all 100 compounds:

    SO3.1  the FDA label      reaches 68 of 100; 32 have no US label
    SO3.2  the registry       reaches 82 of 100; 18 are in no confirmed study

**Dominance, not ranking**, and it does not carry the whole decision. A
compound is *not dominated* when no other compound is at least as good on every
safety axis and better on one. Measured on this set the frontier is **4
compounds**: pantoprazole and glycopyrronium with counted under-18 enrolment,
bosutinib with a label establishing use from age 1, and fosaprepitant with the
youngest label age of all at 6 months. Note what it does to the comparator.
Bosutinib dominates **vorasidenib**, establishing from age 1 where the approved
inhibitor establishes from 12, which is the comparison this thesis exists to
make. Four compounds is still too narrow to be the shortlist, so the
cross-tabulation below is what the shortlist is drawn from.

**No bands, no strata, no weights.** The step prints the cross-tab and the
cumulative count of compounds as the cells are taken in order of evidence
strength. Choosing where to stop is an authorial decision that belongs in the
memoria with its justification, not a threshold buried in a script.

Usage::

    uv run python pipeline/05_safety/07_safety_axis.py
"""

from __future__ import annotations

import argparse
import csv
import sys
from collections import Counter
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "src"))

from tfm import paths  # noqa: E402
from tfm.run import Run, fail  # noqa: E402

STAGE = "05_safety"
CANDIDATES = paths.TABLES / "safety_candidates.csv"
REGULATORY = paths.TABLES / "safety_regulatory_status.csv"
EXPOSURE = paths.TABLES / "safety_exposure.csv"
OUT_TABLE = paths.TABLES / "safety_axis.csv"

# Both orders are read from ``config/safety.yaml``, not defined here, so that
# the ladder a reader finds in the config is the ladder this step reports and
# the two cannot drift. They order the reporting and nothing else: no column is
# multiplied by a position, and no two positions are ever added.


def load(path: Path, key: str = "pref_name") -> dict[str, dict]:
    if not path.exists():
        fail(f"no table at {path}; the earlier steps of stage 05 must run first")
    with path.open(newline="", encoding="utf-8") as fh:
        return {r[key]: r for r in csv.DictReader(fh)}


def not_dominated(rows: list[dict], reg_order: list[str], exp_order: list[str]) -> list[dict]:
    """Rows no other row beats on every axis while beating them on one.

    The axes compared are the two safety ones plus the establishing age, which
    is the only quantity on the axis. Binding rank is deliberately NOT one of
    them: dominance is computed within the safety axis, and the binding axis is
    reported alongside rather than folded in.
    """

    def vector(row: dict) -> tuple[int, int, float]:
        age = row["min_age_years"]
        return (
            reg_order.index(row["regulatory_status"]),
            exp_order.index(row["exposure_tier"]),
            # A lower establishing age is better for this indication, since the
            # lesions form before 12. No age on the label is the worst case.
            float(age) if age not in ("", None) else 99.0,
        )

    out = []
    for row in rows:
        mine = vector(row)
        beaten = False
        for other in rows:
            if other is row:
                continue
            theirs = vector(other)
            if all(t <= m for t, m in zip(theirs, mine)) and any(
                t < m for t, m in zip(theirs, mine)
            ):
                beaten = True
                break
        if not beaten:
            out.append(row)
    return out


def main() -> None:
    argparse.ArgumentParser(description=__doc__).parse_args()

    with Run(STAGE, "07_safety_axis", config="safety") as run:
        reg_order = run.config["classification"]["compound_statuses"]
        exp_order = run.config["classification_exposure"]["tiers"]
        candidates = load(CANDIDATES)
        regulatory = load(REGULATORY)
        exposure = load(EXPOSURE)

        for name, table in (("regulatory", regulatory), ("exposure", exposure)):
            missing = sorted(set(candidates) - set(table))
            if missing:
                fail(f"{len(missing)} candidates missing from the {name} table: {missing[:5]}")

        rows: list[dict] = []
        for name, cand in candidates.items():
            reg, exp = regulatory[name], exposure[name]
            rows.append(
                {
                    # -- the binding axis, as stage 04 left it ----------------
                    "rank": int(cand["rank"]),
                    "pref_name": name,
                    "parent_chembl_id": cand["parent_chembl_id"],
                    "site_verdict": cand["site_verdict"],
                    "cnn_score": cand["cnn_score"],
                    # -- context that is neither axis ------------------------
                    "routes": cand["routes"],
                    "withdrawn_flag": cand["withdrawn_flag"],
                    "black_box_warning": cand["black_box_warning"],
                    "control_role": cand["control_role"],
                    # -- the safety axis, SO3.1 ------------------------------
                    "regulatory_status": reg["status"],
                    "min_age_years": reg["min_age_years"],
                    "n_labels": reg["n_labels"],
                    "label_disagreement": (
                        reg["rung_breakdown"] if reg["status"].startswith("mixed") else ""
                    ),
                    # -- the safety axis, SO3.2 ------------------------------
                    "exposure_tier": exp["exposure_tier"],
                    "paediatric_studies": int(exp["paediatric_studies"]),
                    "under18_ceiling": exp["under18_ceiling_any_study"],
                    "under18_floor": exp["under18_floor_sole_intervention"],
                    "youngest_trial_age_years": exp["youngest_minimum_age_years"],
                    "female": exp["female"],
                    "male": exp["male"],
                    "female_sole_intervention": exp.get("female_sole_intervention", ""),
                    "male_sole_intervention": exp.get("male_sole_intervention", ""),
                    "sex_reported_in_n_studies": int(exp["sex_reported_in_n_studies"]),
                    "sex_sole_reported_in_n_studies": int(exp.get("sex_sole_reported_in_n_studies") or 0),
                    "labels_retrieved_on": reg["retrieved_on"],
                    "retrieved_on": exp["retrieved_on"],
                }
            )

        for row in rows:
            if row["regulatory_status"] not in reg_order:
                fail(f"unknown regulatory status {row['regulatory_status']!r} for {row['pref_name']}")
            if row["exposure_tier"] not in exp_order:
                fail(f"unknown exposure tier {row['exposure_tier']!r} for {row['pref_name']}")

        rows.sort(key=lambda r: r["rank"])
        frontier = not_dominated(rows, reg_order, exp_order)
        names_frontier = {r["pref_name"] for r in frontier}
        for row in rows:
            row["not_dominated"] = int(row["pref_name"] in names_frontier)

        paths.ensure(OUT_TABLE.parent)
        with OUT_TABLE.open("w", newline="", encoding="utf-8") as fh:
            writer = csv.DictWriter(fh, fieldnames=list(rows[0].keys()))
            writer.writeheader()
            writer.writerows(rows)

        run.count("compounds on both axes", len(rows))
        run.say("")
        run.say("THE TWO AXES, CROSS-TABULATED. No weights, no combined score.")
        run.say("-" * 72)
        grid: Counter = Counter(
            (r["regulatory_status"], r["exposure_tier"]) for r in rows
        )
        header = "  " + "label \\ registry".ljust(18) + "".join(t[:11].rjust(13) for t in exp_order)
        run.say(header)
        for reg in reg_order:
            if not any(grid.get((reg, e)) for e in exp_order):
                continue
            line = "  " + reg.ljust(18)
            for exp in exp_order:
                n = grid.get((reg, exp), 0)
                line += (str(n) if n else ".").rjust(13)
            run.say(line)
        run.say("  " + "total".ljust(18) + "".join(
            str(sum(grid.get((r, e), 0) for r in reg_order)).rjust(13) for e in exp_order
        ))

        run.say("")
        run.say("WHERE THE EVIDENCE IS STRONGEST: a label establishing use below age 12,")
        run.say("and at least one paediatric study that posted its baseline characteristics.")
        run.say("The floor column is the under-18 count from sole-intervention studies only,")
        run.say("so a floor of 0 means no such study counted children, not that none did.")
        run.say("-" * 72)
        best = [
            r
            for r in rows
            if r["min_age_years"] not in ("", None)
            and float(r["min_age_years"]) < 12
            and r["exposure_tier"] == "enrolled_children"
        ]
        best.sort(key=lambda r: float(r["min_age_years"]))
        for r in best:
            run.say(
                f"  rank {r['rank']:>3}  {r['pref_name'][:22]:<22}"
                f"  label from {float(r['min_age_years']):>5.2f} y"
                f"  {r['paediatric_studies']:>3} paed studies"
                f"  floor {str(r['under18_floor'] or 0):>5}"
                f"  {r['routes']}"
            )
        run.count("compounds with a sub-12 label AND documented enrolment", len(best))

        run.say("")
        run.say("WHERE THERE IS NOTHING: neither source says anything about children")
        run.say("-" * 72)
        nothing = [
            r
            for r in rows
            if r["regulatory_status"] == "no_label"
            and r["exposure_tier"] in ("no_registry_record", "adults_only")
        ]
        for r in nothing:
            tag = "never studied" if r["exposure_tier"] == "no_registry_record" else "adults only"
            wd = ", withdrawn" if r["withdrawn_flag"] == "1" else ""
            run.say(f"  rank {r['rank']:>3}  {r['pref_name'][:26]:<26}  no US label, {tag}{wd}")
        run.count("compounds with no paediatric evidence from either source", len(nothing))

        run.say("")
        run.say("THE CONTROLS, as the filter test")
        run.say("-" * 72)
        for r in rows:
            if r["control_role"]:
                run.say(
                    f"  rank {r['rank']:>3}  {r['pref_name'][:14]:<14}"
                    f"  {r['regulatory_status']:<16} {r['exposure_tier']:<18}"
                    f"  not_dominated={r['not_dominated']}"
                )

        run.say("")
        run.say("NOT DOMINATED ON THE SAFETY AXIS, with the binding rank beside it")
        run.say("-" * 72)
        for r in sorted(frontier, key=lambda r: r["rank"]):
            age = r["min_age_years"]
            run.say(
                f"  rank {r['rank']:>3}  {r['pref_name'][:22]:<22}"
                f"  {r['regulatory_status']:<15} {r['exposure_tier']:<18}"
                f"  age {age if age != '' else '-':>5}  {r['routes']}"
            )
        run.count("compounds not dominated on the safety axis", len(frontier))

        run.say("")
        run.say("IF THE SHORTLIST IS DRAWN FROM THE STRONGEST CELLS, how many it holds.")
        run.say("Cells taken in order of evidence strength; where to stop is a decision")
        run.say("for the memoria to make and justify, not for this script.")
        run.say("-" * 72)
        running = 0
        for reg in reg_order:
            for exp in exp_order:
                n = grid.get((reg, exp), 0)
                if not n:
                    continue
                running += n
                run.say(
                    f"  + {n:>3}  {reg:<16} x {exp:<18}  cumulative {running:>3}"
                )

        run.say("")
        run.say("sex disaggregation, as chapter 1 section 1.8 requires it be stated")
        run.say("-" * 72)
        run.count(
            "compounds whose paediatric studies report a sex breakdown",
            sum(1 for r in rows if r["sex_reported_in_n_studies"]),
        )
        run.count(
            "compounds with paediatric studies but no sex breakdown posted",
            sum(1 for r in rows if r["paediatric_studies"] and not r["sex_reported_in_n_studies"]),
        )
        run.count(
            "compounds with no paediatric study to disaggregate",
            sum(1 for r in rows if not r["paediatric_studies"]),
        )

        n_labelled = sum(1 for r in rows if r["regulatory_status"] != "no_label")
        run.say("")
        run.say("NOT BUILT, and the memoria must say so:")
        run.say("  SO2.4, the properties bearing on reaching the target tissue, is a third")
        run.say("  characterisation this table does not carry. Gap G13 records that the")
        run.say(f"  regulatory axis is US-only and reaches {n_labelled} of {len(rows)}.")
        run.say("")
        run.say(f"written      {OUT_TABLE}")


if __name__ == "__main__":
    main()
