"""Stage 05, step 6: what the registry documents about children. SO3.2.

Chapter 3 §3.8. Reads the records retrieved in step 5. Retrieves nothing.

**Admitted is not enrolled, and the two never share a column.** A protocol
classified ``StdAge: CHILD`` admitted someone under 18. Whether anyone under 18
actually joined is a different claim, and only posted baseline characteristics
support it. Of the 389 paediatric baselines retrieved on 28 November 2026, 152
carry the registry's standard ``<=18 years`` age category and 376 carry a
participant sex breakdown.

**The paediatric enrolment figure is an upper bound and is labelled one**, for
two separate reasons. The registry's category is ``<=18 years``, which includes
18-year-olds, who are adults. And posted baseline counts are per STUDY, never
per intervention: NCT03155620 is the NCI-COG Pediatric MATCH trial, 1,377
participants with 1,211 in the under-18 band, and ivosidenib is one of its many
targeted-therapy arms. Attributed to ivosidenib that figure is wrong by orders
of magnitude, and ivosidenib's own label says paediatric use is not
established, so the error is not harmless.

Two figures are therefore kept and never conflated. The **ceiling** counts
participants in studies that included the compound. The **floor** counts only
studies where the compound is the sole registered intervention. The memoria may
quote either, named as such.

**Four kinds of evidence, three of them kinds of silence.** Collapsing them to
a blank would lose exactly the distinction the memoria has to draw, since a
drug never studied in anyone is not in the same position as one studied only in
adults:

    enrolled_children     a posted baseline carrying an under-18 count
    paediatric_results    a posted baseline, but with no under-18 band in it
    paediatric_study      a study admitting children, nothing posted
    adults_only           confirmed studies exist, none admitting children
    no_registry_record    no confirmed study names this molecule at all

**Five tiers, because posted results are not an under-18 count.** Until 28
November 2026 ``enrolled_children`` tested only whether some paediatric study
had posted a baseline of any kind, and 17 of its 44 compounds had no under-18
count at all, bosutinib and vorasidenib among them. Those studies do report
age, as a continuous mean or in their own custom bands, so the evidence is real
and weaker than the tier name claimed. The tier now means what it says: it
holds 27 compounds, exactly the number with an under-18 figure.

**A sex measure must count the participants.** NCT02793544 posts "Sex: Female,
Male", "Donor Sex" and "Donor/recipient sex", all three as
``COUNT_OF_PARTICIPANTS``. Summing every title that mentions sex added 36
donors to busulfan's 38 female participants, and a transplant trial's donors
are not its subjects.

**Sex disaggregation is a recorded value, never a blank.** Chapter 1 §1.8
commits the work to stating the absence rather than passing over it, so a
compound whose studies posted no sex breakdown gets the configured
``absent_value`` and a count of how many of its studies were silent.

Usage::

    uv run python pipeline/05_safety/06_trial_exposure.py
    uv run python pipeline/05_safety/06_trial_exposure.py --show CELECOXIB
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
from tfm.run import Run, fail  # noqa: E402

STAGE = "05_safety"
RAW = paths.RAW / "clinicaltrials"
FETCH_TABLE = paths.TABLES / "safety_trial_fetch.csv"
PER_STUDY = paths.TABLES / "safety_trial_studies.csv"
PER_COMPOUND = paths.TABLES / "safety_exposure.csv"

#: The registry's own category label for the under-18 band. Matched exactly,
#: because "<=18 years" and "Adolescents (12-17 years)" are different claims and
#: a loose match on "18" would conflate them with "Between 18 and 65 years".
UNDER_18_LABEL = "<=18 years"

#: Months are recorded as "6 Months", years as "2 Years", and a few studies give
#: weeks or days. Parsed to years so a minimum age can be compared across them.
AGE_UNITS = {
    "year": 1.0, "years": 1.0,
    "month": 1 / 12, "months": 1 / 12,
    "week": 1 / 52.18, "weeks": 1 / 52.18,
    "day": 1 / 365.25, "days": 1 / 365.25,
    "hour": 1 / 8766, "hours": 1 / 8766,
    "minute": 1 / 525960, "minutes": 1 / 525960,
}


def age_years(text: str | None) -> float | None:
    """'6 Months' -> 0.5. Returns None for an absent or unparsable age."""
    if not text:
        return None
    match = re.match(r"\s*(\d+(?:\.\d+)?)\s*([A-Za-z]+)", str(text))
    if not match:
        return None
    factor = AGE_UNITS.get(match.group(2).lower())
    return None if factor is None else float(match.group(1)) * factor


def total_group(baseline: dict) -> str | None:
    """The baseline group id that already totals the arms, if the study has one.

    Baseline measures are reported per arm and sometimes with a Total column as
    well (including titles like "Total Title" in NCT03510884). Summing every
    group would then count each participant twice, so the Total column is used
    alone where it exists.
    """
    for group in baseline.get("groups") or []:
        title = (group.get("title") or "").strip().lower()
        if title == "all participants" or title == "overall" or title.startswith("total"):
            return group.get("id")
    return None


#: Multi-drug string inside a single registered intervention entry (e.g.
#: "Busulfan; Fludarabine; cyclosporine A and MMF" or "lopinavir/ritonavir").
_MULTI_DRUG_IV = re.compile(
    r";|\+|/(?!\s*(?:ml|mg|kg|m2|day|hr|min|wk)\b)|\b(?:and|with|plus|vs\.?|versus|combination)\b",
    re.I,
)

#: Biological/vaccine intervention filter for small-molecule exposure counts.
_VACCINE_IV = re.compile(r"\b(?:vaccin\w*|influenza|immuniz\w*|immunis\w*)\b", re.I)


def is_sole_monotherapy(interventions: list[dict]) -> bool:
    """True when the study registers one intervention naming a single drug."""
    if len(interventions) != 1:
        return False
    name = str(interventions[0].get("name", ""))
    return not _MULTI_DRUG_IV.search(name)


#: A measure can count somebody other than the participants. NCT02793544
#: (busulfan) posts "Sex: Female, Male", "Donor Sex" AND "Donor/recipient sex",
#: all three as COUNT_OF_PARTICIPANTS, so summing every title that mentions sex
#: added 36 donors to the 38 female participants. A transplant trial's donors
#: are not its subjects.
NOT_PARTICIPANT = re.compile(
    r"\b(donor|recipient|partner|caregiver|parent|mother|father|sibling|"
    r"spouse|household|physician|clinician|investigator|staff)\b",
    re.I,
)


def measure_counts(
    baseline: dict,
    want_title: re.Pattern,
    want_category: str | None,
    first_only: bool = True,
) -> dict[str, int]:
    """Participant counts from one baseline measure, by category title.

    ``first_only`` takes the first measure that yields a value and stops, rather
    than summing across measures. Summing is wrong whenever a baseline reports
    the same characteristic twice, and a baseline that does so is reporting two
    different populations, not two halves of one.
    """
    totals: dict[str, int] = {}
    only = total_group(baseline)
    for measure in baseline.get("measures") or []:
        title = measure.get("title") or ""
        if not want_title.search(title):
            continue
        if NOT_PARTICIPANT.search(title):
            continue
        if (measure.get("paramType") or "") != "COUNT_OF_PARTICIPANTS":
            continue
        before = len(totals)
        for klass in measure.get("classes") or []:
            for category in klass.get("categories") or []:
                cat_title = (category.get("title") or "").strip()
                if want_category is not None and cat_title != want_category:
                    continue
                for measurement in category.get("measurements") or []:
                    if only is not None and measurement.get("groupId") != only:
                        continue
                    try:
                        value = int(float(str(measurement.get("value", "")).replace(",", "")))
                    except ValueError:
                        continue
                    totals[cat_title] = totals.get(cat_title, 0) + value
        if first_only and len(totals) > before:
            break
    return totals


SEX_TITLE = re.compile(r"\b(sex|gender)\b", re.I)
AGE_CAT_TITLE = re.compile(r"\bage\b", re.I)


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--show", help="list every paediatric study for one compound")
    args = parser.parse_args()

    with Run(STAGE, "06_trial_exposure", config="safety") as run:
        cfg = run.config
        tiers = cfg["classification_exposure"]["tiers"]
        absent = cfg["reporting"]["absent_value"]

        if not FETCH_TABLE.exists():
            fail(f"no fetch table at {FETCH_TABLE}; run 05_fetch_trials.py first")
        with FETCH_TABLE.open(newline="", encoding="utf-8") as fh:
            fetched = list(csv.DictReader(fh))

        run.say(f"records      {RAW}")
        run.say(f"tiers        {tiers}")
        run.say(f"under-18     exact category {UNDER_18_LABEL!r}, an upper bound")
        run.say(f"absent value {absent!r}")
        run.say("")

        per_study: list[dict] = []
        per_compound: list[dict] = []

        for row in fetched:
            path = RAW / row["file"]
            if not path.exists():
                fail(f"{row['file']} is missing; data/raw/clinicaltrials has been altered")
            payload = json.loads(path.read_text(encoding="utf-8"))
            studies = payload.get("studies") or []
            baseline_by_nct = payload.get("baseline") or {}

            youngest: float | None = None
            under18_upper = 0
            under18_studies = 0
            under18_sole = 0
            under18_sole_studies = 0
            sole_studies = 0
            posted_total = 0
            female = male = 0
            female_sole = male_sole = 0
            sex_studies = 0
            sex_sole_studies = 0
            valid_paed_studies = 0
            valid_posted_ncts: set[str] = set()
            phases: Counter = Counter()

            for study in studies:
                protocol = study["protocolSection"]
                interventions = protocol.get("armsInterventionsModule", {}).get("interventions") or []
                # Guard against vaccine/biological collisions in cached raw files.
                if interventions and all(
                    (i.get("type") or "").upper() == "BIOLOGICAL"
                    or _VACCINE_IV.search(str(i.get("name", "")))
                    for i in interventions
                ):
                    continue
                valid_paed_studies += 1
                nct = protocol["identificationModule"]["nctId"]
                eligibility = protocol.get("eligibilityModule", {})
                design = protocol.get("designModule", {})
                minimum = age_years(eligibility.get("minimumAge"))
                if minimum is not None and (youngest is None or minimum < youngest):
                    youngest = minimum
                for phase in design.get("phases") or ["NA"]:
                    phases[phase] += 1

                baseline = (
                    baseline_by_nct.get(nct, {})
                    .get("resultsSection", {})
                    .get("baselineCharacteristicsModule", {})
                )
                if baseline:
                    valid_posted_ncts.add(nct)
                under18 = measure_counts(baseline, AGE_CAT_TITLE, UNDER_18_LABEL) if baseline else {}
                sexes = measure_counts(baseline, SEX_TITLE, None) if baseline else {}
                f = sum(v for k, v in sexes.items() if k.lower().startswith("female"))
                m = sum(v for k, v in sexes.items() if k.lower().startswith("male"))

                n_interventions = len(interventions)
                sole = is_sole_monotherapy(interventions)
                if sole:
                    sole_studies += 1
                u18_val = under18.get(UNDER_18_LABEL, 0) if under18 else 0
                if u18_val > 0:
                    under18_upper += u18_val
                    under18_studies += 1
                    if sole:
                        under18_sole += u18_val
                        under18_sole_studies += 1
                if f or m:
                    female += f
                    male += m
                    sex_studies += 1
                    if sole:
                        female_sole += f
                        male_sole += m
                        sex_sole_studies += 1
                enrol = (design.get("enrollmentInfo") or {}).get("count")
                if baseline and isinstance(enrol, int):
                    posted_total += enrol

                per_study.append(
                    {
                        "rank": row["rank"],
                        "pref_name": row["pref_name"],
                        "nct_id": nct,
                        "brief_title": (protocol["identificationModule"].get("briefTitle") or "")[:150],
                        "overall_status": protocol.get("statusModule", {}).get("overallStatus", ""),
                        "phases": "+".join(design.get("phases") or []),
                        "enrollment": enrol if enrol is not None else "",
                        "enrollment_type": (design.get("enrollmentInfo") or {}).get("type", ""),
                        "minimum_age": eligibility.get("minimumAge", ""),
                        "maximum_age": eligibility.get("maximumAge", ""),
                        "std_ages": "+".join(eligibility.get("stdAges") or []),
                        "sex_eligible": eligibility.get("sex", ""),
                        "has_results": int(bool(study.get("hasResults"))),
                        "n_interventions": n_interventions,
                        "sole_monotherapy": int(sole),
                        "under18_upper": u18_val if under18 else "",
                        "female": f if (f or m) else "",
                        "male": m if (f or m) else "",
                        "interventions": "; ".join(
                            str(i.get("name", ""))
                            for i in interventions
                        )[:200],
                        "conditions": "; ".join(protocol.get("conditionsModule", {}).get("conditions") or [])[:150],
                    }
                )

            confirmed = int(row["confirmed"])
            n_paed = valid_paed_studies
            if not confirmed:
                tier = "no_registry_record"
            elif not n_paed:
                tier = "adults_only"
            elif under18_upper > 0:
                tier = "enrolled_children"
            elif valid_posted_ncts:
                # Results were posted, but none of them counts anyone > 0 under 18.
                tier = "paediatric_results"
            else:
                tier = "paediatric_study"
            if tier not in tiers:
                fail(f"tier {tier!r} is not one of config classification_exposure.tiers")
            # Bidirectional invariant: enrolled_children <-> under18_upper > 0.
            if (tier == "enrolled_children") != (under18_upper > 0):
                fail(f"invariant violated for {row['pref_name']}: tier={tier}, under18={under18_upper}")

            per_compound.append(
                {
                    "rank": int(row["rank"]),
                    "pref_name": row["pref_name"],
                    "parent_chembl_id": row["parent_chembl_id"],
                    "exposure_tier": tier,
                    "studies_returned_by_query": int(row["returned_by_query"]),
                    "studies_confirmed": confirmed,
                    "studies_rejected_other_drug": int(row["rejected"]),
                    "paediatric_studies": n_paed,
                    "paediatric_with_posted_results": len(valid_posted_ncts),
                    "youngest_minimum_age_years": "" if youngest is None else round(youngest, 3),
                    "under18_ceiling_any_study": under18_upper if under18_upper > 0 else "",
                    "under18_floor_sole_intervention": under18_sole if under18_sole_studies > 0 else "",
                    "under18_from_n_studies": under18_studies,
                    "sole_intervention_studies": sole_studies,
                    "posted_enrolment_total": posted_total if posted_total else "",
                    "female": female if sex_studies else absent,
                    "male": male if sex_studies else absent,
                    "female_sole_intervention": female_sole if sex_sole_studies else absent,
                    "male_sole_intervention": male_sole if sex_sole_studies else absent,
                    "sex_reported_in_n_studies": sex_studies,
                    "sex_sole_reported_in_n_studies": sex_sole_studies,
                    "sex_silent_in_n_studies": n_paed - sex_studies,
                    "phases": ";".join(f"{k}={v}" for k, v in sorted(phases.items())),
                    "retrieved_on": row["retrieved_on"],
                }
            )

        per_compound.sort(key=lambda r: r["rank"])
        per_study.sort(key=lambda r: (int(r["rank"]), r["nct_id"]))

        paths.ensure(PER_STUDY.parent)
        with PER_STUDY.open("w", newline="", encoding="utf-8") as fh:
            writer = csv.DictWriter(fh, fieldnames=list(per_study[0].keys()))
            writer.writeheader()
            writer.writerows(per_study)
        with PER_COMPOUND.open("w", newline="", encoding="utf-8") as fh:
            writer = csv.DictWriter(fh, fieldnames=list(per_compound[0].keys()))
            writer.writeheader()
            writer.writerows(per_compound)

        run.count("compounds classified", len(per_compound))
        run.count("paediatric study records", len(per_study))
        run.say("")
        run.say("documented paediatric exposure of the top 100")
        run.say("-" * 72)
        counts = Counter(r["exposure_tier"] for r in per_compound)
        for tier in tiers:
            run.count(tier, counts.get(tier, 0))

        run.say("")
        run.say("the strongest end: compounds with posted paediatric baseline data")
        run.say("-" * 72)
        strong = [r for r in per_compound if r["exposure_tier"] == "enrolled_children"]
        strong.sort(key=lambda r: -(r["under18_floor_sole_intervention"] or 0))
        run.say("  ceiling counts anyone under 18 in a study that included the drug;")
        run.say("  floor counts only studies where the drug is the sole intervention")
        run.say("")
        for r in strong[:22]:
            age = r["youngest_minimum_age_years"]
            run.say(
                f"  rank {r['rank']:>3}  {r['pref_name'][:22]:<22}"
                f"  {r['paediatric_studies']:>3} paed"
                f"  ceiling {str(r['under18_ceiling_any_study'] or '?'):>6}"
                f"  floor {str(r['under18_floor_sole_intervention'] or 0):>6}"
                f"  from age {age if age != '' else '?'}"
            )

        run.say("")
        run.count(
            "compounds with an under-18 enrolment figure at all",
            sum(1 for r in per_compound if r["under18_from_n_studies"]),
        )
        run.count(
            "compounds with a sole-intervention under-18 figure (the floor)",
            sum(1 for r in per_compound if r["under18_floor_sole_intervention"]),
        )
        run.count(
            "compounds whose paediatric studies posted no sex breakdown",
            sum(1 for r in per_compound if r["sex_reported_in_n_studies"] == 0 and r["paediatric_studies"]),
        )
        run.say("")
        run.say("sex disaggregation, summed over posted paediatric baselines")
        run.say("-" * 72)
        total_f = sum(r["female_sole_intervention"] for r in per_compound if isinstance(r["female_sole_intervention"], int))
        total_m = sum(r["male_sole_intervention"] for r in per_compound if isinstance(r["male_sole_intervention"], int))
        run.say("  counted over sole-intervention studies only, for the same reason")
        run.count("female participants recorded", total_f)
        run.count("male participants recorded", total_m)
        run.say(
            f"  female share {total_f / (total_f + total_m):.1%}"
            if (total_f + total_m)
            else "  no sex data at all"
        )

        if args.show:
            run.say("")
            run.say(f"paediatric studies for {args.show.upper()}")
            run.say("-" * 72)
            for r in per_study:
                if r["pref_name"].upper() == args.show.upper():
                    run.say(
                        f"  {r['nct_id']}  {r['std_ages'][:22]:<22} min {r['minimum_age'][:9]:<9}"
                        f" n={str(r['enrollment']):<6} results={r['has_results']}"
                        f"  <=18 {str(r['under18_upper']):<5} F/M {r['female']}/{r['male']}"
                    )

        run.say("")
        run.say(f"written      {PER_STUDY}")
        run.say(f"written      {PER_COMPOUND}")


if __name__ == "__main__":
    main()
