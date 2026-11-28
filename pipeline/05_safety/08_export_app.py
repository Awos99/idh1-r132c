"""Stage 05, step 8: export the safety axis for the viewer.

Same contract as the other stages: this writes its own view data into
``app/public/data/safety/`` and registers itself in the manifest, so adding a
stage to the viewer never means editing another stage's export.

Nothing here measures anything. It reshapes what steps 3, 6 and 7 wrote.

**The evidence travels with the verdict, or the export is pointless.** Every
rung on the regulatory ladder was assigned by matching a pattern against label
prose, and the project's rule is that a pattern over prose is not evidence and
does not have to be believed. So ``ladder.json`` carries the verbatim sentence
behind every one of the label classifications, with its application number and
effective date, and the viewer shows it next to the rung. A reader who doubts
a verdict can read the sentence it was made from without leaving the page.

**No combined score crosses this boundary either.** SO3.3 keeps the binding
axis and the safety axis apart, so what is exported is a cross-tabulation and
two independent orders, both read from ``config/safety.yaml`` rather than
written here. If a later view multiplies a regulatory position by an exposure
tier, it will have to invent the weights itself, which is the failure the
design forbids.

**The cumulative column is exported, the threshold is not.** Where to stop is
an authorial decision for the memoria. The viewer shows how many compounds
each cell adds, in the configured order of evidence strength, and draws no
line.

Usage::

    uv run python pipeline/05_safety/08_export_app.py
"""

from __future__ import annotations

import csv
import json
import sys
from collections import Counter, defaultdict
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "src"))

from tfm import paths  # noqa: E402
from tfm.run import Run, fail  # noqa: E402

STAGE = "05_safety"
SLUG = "safety"
OUT = paths.APP_DATA / SLUG
FACTS = paths.APP_DATA / "facts.json"

AXIS = paths.TABLES / "safety_axis.csv"
STATEMENTS = paths.TABLES / "safety_label_statements.csv"
STUDIES = paths.TABLES / "safety_trial_studies.csv"
EXPOSURE = paths.TABLES / "safety_exposure.csv"
REGULATORY = paths.TABLES / "safety_regulatory_status.csv"

#: One line per rung and per tier, for the viewer's own legend. These mirror
#: the comments in ``config/safety.yaml``; they are prose, not measurements,
#: and they are exported so the legend cannot drift from the ladder it labels.
REG_MEANING = {
    "established": "the label states paediatric use is established",
    "mixed_establishing": "labels disagree; at least one establishes use",
    "mentioned_only": "a paediatric section that establishes nothing",
    "mixed_not_establishing": "labels disagree; none of them establishes use",
    "not_established": "the label states it is not established",
    "silent": "no paediatric section on any label",
    "no_label": "no FDA label at all",
    "mixed_contraindicated": "labels disagree; none establishes and at least one contraindicates",
    "contraindicated": "the label forbids use in children",
}
EXP_MEANING = {
    "enrolled_children": "a posted baseline counting participants under 18",
    "paediatric_results": "a posted baseline, but with no under-18 band in it",
    "paediatric_study": "a study admitting children, nothing posted",
    "adults_only": "confirmed studies exist, none admitting children",
    "no_registry_record": "no confirmed study names this molecule",
}


def read_csv(path: Path) -> list[dict]:
    if not path.exists():
        fail(f"no table at {path}; stage 05 must run before its export")
    with path.open("r", newline="", encoding="utf-8") as fh:
        return list(csv.DictReader(fh))


def num(value: str, cast=float):
    """A CSV cell as a number, or None. '' and 'not reported' are not zero."""
    if value is None or value == "" or value == "not reported":
        return None
    try:
        return cast(value)
    except ValueError:
        return None


def update_manifest(entry: dict) -> None:
    paths.ensure(paths.APP_DATA)
    p = paths.APP_DATA / "manifest.json"
    manifest = {"stages": []}
    if p.exists():
        try:
            manifest = json.loads(p.read_text(encoding="utf-8"))
        except json.JSONDecodeError as exc:
            fail(f"malformed {p}: {exc}")
    stages = [s for s in manifest.get("stages", []) if s.get("slug") != SLUG]
    stages.append(entry)
    stages.sort(key=lambda s: s.get("order", 99))
    p.write_text(json.dumps({"stages": stages}, indent=2) + "\n", encoding="utf-8")


def merge_facts(key: str, value: dict) -> None:
    """Contribute this stage's figures to the one file the prose reads.

    Read-modify-write, matching ``03_validation/10_facts.py``: each stage owns
    its own key and no other, so neither export can delete the other's numbers.
    """
    paths.ensure(FACTS.parent)
    facts: dict = {}
    if FACTS.exists():
        try:
            facts = json.loads(FACTS.read_text(encoding="utf-8"))
        except json.JSONDecodeError as exc:
            fail(f"malformed {FACTS}: {exc}")
    if not isinstance(facts, dict):
        fail(f"unexpected non-object JSON in {FACTS}")
    facts[key] = value
    FACTS.write_text(json.dumps(facts, indent=2) + "\n", encoding="utf-8")


def main() -> None:
    with Run(STAGE, "08_export_app", config="safety") as run:
        reg_order = run.config["classification"]["compound_statuses"]
        exp_order = run.config["classification_exposure"]["tiers"]

        axis = read_csv(AXIS)
        statements = read_csv(STATEMENTS)
        studies = read_csv(STUDIES)
        exposure = {r["pref_name"]: r for r in read_csv(EXPOSURE)}
        regulatory = {r["pref_name"]: r for r in read_csv(REGULATORY)}

        for row in axis:
            if row["regulatory_status"] not in reg_order:
                fail(f"status {row['regulatory_status']!r} is not in the configured order")
            if row["exposure_tier"] not in exp_order:
                fail(f"tier {row['exposure_tier']!r} is not in the configured order")

        # -- the 100 compounds, both axes side by side ---------------------
        compounds = []
        for row in sorted(axis, key=lambda r: int(r["rank"])):
            name = row["pref_name"]
            exp = exposure[name]
            reg = regulatory[name]
            compounds.append(
                {
                    "rank": int(row["rank"]),
                    "name": name,
                    "chembl": row["parent_chembl_id"],
                    # the binding axis, carried but never combined
                    "siteVerdict": row["site_verdict"],
                    "cnnScore": num(row["cnn_score"]),
                    "routes": row["routes"],
                    "withdrawn": row["withdrawn_flag"] == "1",
                    "boxedWarning": row["black_box_warning"] == "1",
                    "control": row["control_role"] or None,
                    # the safety axis, SO3.1
                    "regulatory": row["regulatory_status"],
                    "minAge": num(row["min_age_years"]),
                    "ageText": reg["age_text"] or None,
                    "labels": int(row["n_labels"] or 0),
                    "labelTier": reg["label_tier"],
                    "disagreement": row["label_disagreement"] or None,
                    "ambiguous": int(reg["n_ambiguous"] or 0),
                    "ageFromCombination": reg["age_from_combination"] == "1",
                    # the safety axis, SO3.2
                    "exposure": row["exposure_tier"],
                    "paedStudies": int(row["paediatric_studies"] or 0),
                    "withResults": int(exp["paediatric_with_posted_results"] or 0),
                    "under18Ceiling": num(row["under18_ceiling"], int),
                    "under18Floor": num(row["under18_floor"], int),
                    "youngestTrialAge": num(row["youngest_trial_age_years"]),
                    "soleStudies": int(exp["sole_intervention_studies"] or 0),
                    "female": num(row["female"], int),
                    "male": num(row["male"], int),
                    "femaleSole": num(row.get("female_sole_intervention", ""), int),
                    "maleSole": num(row.get("male_sole_intervention", ""), int),
                    "sexStudies": int(row["sex_reported_in_n_studies"] or 0),
                    "sexSoleStudies": int(row.get("sex_sole_reported_in_n_studies") or 0),
                    "sexSilentStudies": int(exp["sex_silent_in_n_studies"] or 0),
                    "notDominated": row["not_dominated"] == "1",
                    "labelsRetrievedOn": row.get("labels_retrieved_on") or reg["retrieved_on"],
                    "retrievedOn": row["retrieved_on"],
                }
            )

        # -- the cross-tab and the cumulative walk, in the configured order -
        grid = Counter((r["regulatory_status"], r["exposure_tier"]) for r in axis)
        crosstab = [
            {"regulatory": reg, "exposure": exp, "n": grid.get((reg, exp), 0)}
            for reg in reg_order
            for exp in exp_order
        ]
        cumulative = []
        running = 0
        for reg in reg_order:
            for exp in exp_order:
                n = grid.get((reg, exp), 0)
                if not n:
                    continue
                running += n
                cumulative.append(
                    {"regulatory": reg, "exposure": exp, "n": n, "cumulative": running}
                )
        if running != len(axis):
            fail(f"the cumulative walk covers {running} of {len(axis)} compounds")

        # -- the evidence behind every label verdict -----------------------
        ladder: dict[str, list[dict]] = defaultdict(list)
        for row in statements:
            ladder[row["pref_name"]].append(
                {
                    "labelId": row["label_id"],
                    "brand": row["brand_name"],
                    "route": row["route"],
                    "effective": row["effective_time"],
                    "rung": row["rung"],
                    "age": num(row["age_years"]),
                    "ageText": row["age_text"] or None,
                    "section": row["section"],
                    "substances": int(row["n_substances"] or 0),
                    "ambiguous": row["ambiguous"] == "1",
                    "why": row["ambiguous_why"] or None,
                    "evidence": row["evidence"],
                }
            )

        # -- the paediatric studies behind every exposure tier -------------
        trials: dict[str, list[dict]] = defaultdict(list)
        for row in studies:
            trials[row["pref_name"]].append(
                {
                    "nct": row["nct_id"],
                    "title": row["brief_title"],
                    "status": row["overall_status"],
                    "phases": row["phases"],
                    "enrollment": num(row["enrollment"], int),
                    "enrollmentType": row["enrollment_type"],
                    "minAge": row["minimum_age"],
                    "maxAge": row["maximum_age"],
                    "stdAges": row["std_ages"],
                    "hasResults": row["has_results"] == "1",
                    "interventions": int(row["n_interventions"] or 0),
                    "under18": num(row["under18_upper"], int),
                    "female": num(row["female"], int),
                    "male": num(row["male"], int),
                    "interventionNames": row["interventions"],
                    "conditions": row["conditions"],
                }
            )

        # -- summary, every figure the view states in prose ----------------
        reg_counts = Counter(r["regulatory_status"] for r in axis)
        exp_counts = Counter(r["exposure_tier"] for r in axis)
        aged = [c for c in compounds if c["minAge"] is not None]
        nothing = [
            c for c in compounds
            if c["regulatory"] == "no_label"
            and c["exposure"] in ("no_registry_record", "adults_only")
        ]
        # THE AGE BELOW WHICH NO APPROVED INHIBITOR IS AUTHORISED, measured
        # from the controls' own labels in this run rather than written down.
        # Chapter 2 states it as 12 from the three approvals; deriving it here
        # means the figure moves by itself if an approval ever lowers it, and
        # that no view has to type a number the data already contains.
        control_ages = [
            c["minAge"] for c in compounds if c["control"] and c["minAge"] is not None
        ]
        gate_age = min(control_ages) if control_ages else None
        if gate_age is None:
            run.say("  NOTE no control carries an establishing age; the gate is not drawn")

        summary = {
            "compounds": len(compounds),
            "gateAge": gate_age,
            "controlsWithAge": len(control_ages),
            "regulatory": {k: reg_counts.get(k, 0) for k in reg_order},
            "exposure": {k: exp_counts.get(k, 0) for k in exp_order},
            "regulatoryReaches": len(compounds) - reg_counts.get("no_label", 0),
            "registryReaches": len(compounds) - exp_counts.get("no_registry_record", 0),
            "withAge": len(aged),
            # "below the gate", not "below 12": the threshold is the measured
            # control age above, so this count cannot drift from the line the
            # figures draw beside it.
            "withAgeUnder12": (
                sum(1 for c in aged if c["minAge"] < gate_age) if gate_age is not None else None
            ),
            "youngestAge": min((c["minAge"] for c in aged), default=None),
            "noEvidenceEither": len(nothing),
            "notDominated": sum(1 for c in compounds if c["notDominated"]),
            "labelStatements": len(statements),
            "paediatricStudies": len(studies),
            "withUnder18Count": sum(1 for c in compounds if c["under18Ceiling"] is not None),
            "withFloor": sum(1 for c in compounds if c["under18Floor"]),
            "sexReported": sum(1 for c in compounds if c["sexStudies"]),
            "sexSilent": sum(1 for c in compounds if c["paedStudies"] and not c["sexStudies"]),
            "noPaedStudy": sum(1 for c in compounds if not c["paedStudies"]),
            "retrievedOn": compounds[0]["retrievedOn"] if compounds else None,
        }

        paths.ensure(OUT)
        (OUT / "axis.json").write_text(
            json.dumps(
                {
                    "orders": {"regulatory": reg_order, "exposure": exp_order},
                    "meaning": {"regulatory": REG_MEANING, "exposure": EXP_MEANING},
                    "crosstab": crosstab,
                    "cumulative": cumulative,
                    "summary": summary,
                    "compounds": compounds,
                },
                indent=1,
            )
            + "\n",
            encoding="utf-8",
        )
        (OUT / "ladder.json").write_text(
            json.dumps({"compounds": ladder}, indent=1) + "\n", encoding="utf-8"
        )
        (OUT / "studies.json").write_text(
            json.dumps({"compounds": trials}, indent=1) + "\n", encoding="utf-8"
        )

        merge_facts(
            "safety",
            {
                "compounds": summary["compounds"],
                "established": summary["regulatory"]["established"],
                "mixedEstablishing": summary["regulatory"]["mixed_establishing"],
                "noLabel": summary["regulatory"]["no_label"],
                "enrolledChildren": summary["exposure"]["enrolled_children"],
                "noRegistryRecord": summary["exposure"]["no_registry_record"],
                "withAge": summary["withAge"],
                "withAgeUnder12": summary["withAgeUnder12"],
                "youngestAge": summary["youngestAge"],
                "gateAge": summary["gateAge"],
                "noEvidenceEither": summary["noEvidenceEither"],
                "notDominated": summary["notDominated"],
                "labelStatements": summary["labelStatements"],
                "paediatricStudies": summary["paediatricStudies"],
                "regulatoryReaches": summary["regulatoryReaches"],
                "registryReaches": summary["registryReaches"],
            },
        )

        update_manifest(
            {
                "slug": SLUG,
                "order": 6,
                "title": "Safety",
                "subtitle": "Paediatric regulatory and exposure evidence",
                "stage": STAGE,
                "chapter": "3.8",
                "ready": True,
            }
        )

        run.count("compounds exported", len(compounds))
        run.count("label statements exported, each with its sentence", len(statements))
        run.count("paediatric study records exported", len(studies))
        run.count("cross-tab cells, of which non-empty",
                  sum(1 for c in crosstab if c["n"]))
        run.say("")
        for name in ("axis.json", "ladder.json", "studies.json"):
            size = (OUT / name).stat().st_size
            run.say(f"written      {OUT / name}  ({size / 1024:.0f} KiB)")
        run.say(f"merged       {FACTS}  key 'safety'")
        run.say(f"registered   {paths.APP_DATA / 'manifest.json'}  slug {SLUG!r}, order 6")


if __name__ == "__main__":
    main()
