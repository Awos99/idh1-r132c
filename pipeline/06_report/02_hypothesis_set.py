"""Stage 06, step 2: three-axis hypothesis set and chronic paediatric dossier (SO3.3).

Joins Binding (Stage 04), Target-tissue properties (Stage 06
step 1 / SO2.4), and Paediatric safety (Stage 05 / SO3.1-SO3.2) strictly as
separate axes with NO combined weighted score.

Also compiles the dedicated clinical review of every shortlisted compound
approved by the FDA below age 12 (the age gate below which no approved
mutant-IDH1 inhibitor is authorised), distinguishing compounds with confirmed
paediatric studies on ClinicalTrials.gov from those without, and pairing
every clinical summary in
``config/report.yaml`` with the verbatim FDA label sections read directly from
``data/raw/openfda/*.json`` (indications, contraindications, boxed warning,
dosage, warnings, and paediatric use).

Exports:
  - ``results/tables/report_three_axes.csv``
  - ``results/tables/report_paediatric_sub12_clinical.csv``
  - ``app/public/data/report/report.json``
  - merges key ``report`` into ``app/public/data/facts.json``
  - registers slug ``report`` (order 7) in ``app/public/data/manifest.json``

Usage::

    uv run python pipeline/06_report/02_hypothesis_set.py
"""

from __future__ import annotations

import argparse
import csv
import json
import sys
from collections import Counter
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "src"))

from tfm import paths  # noqa: E402
from tfm.labels import is_single_substance, is_wrong_depot_ester  # noqa: E402
from tfm.run import Run, fail  # noqa: E402

STAGE = "06_report"
SLUG = "report"

SITE_TABLE = paths.TABLES / "screen_site_rule.csv"
BOLTZ_TABLE = paths.TABLES / "boltz_results.csv"
TISSUE_TABLE = paths.TABLES / "report_tissue_properties.csv"
AXIS_TABLE = paths.TABLES / "safety_axis.csv"
REG_TABLE = paths.TABLES / "safety_regulatory_status.csv"
FETCH_TABLE = paths.TABLES / "safety_label_fetch.csv"
RAW_FDA = paths.RAW / "openfda"

OUT_THREE_AXES = paths.TABLES / "report_three_axes.csv"
OUT_SUB12 = paths.TABLES / "report_paediatric_sub12_clinical.csv"
OUT_DIR = paths.APP_DATA / SLUG
OUT_JSON = OUT_DIR / "report.json"
FACTS = paths.APP_DATA / "facts.json"
MANIFEST = paths.APP_DATA / "manifest.json"


def read_csv(path: Path) -> list[dict]:
    if not path.exists():
        fail(f"required table missing: {path}")
    with path.open("r", newline="", encoding="utf-8") as fh:
        return list(csv.DictReader(fh))


def num(val: str | None, cast=float):
    if val in (None, "", "not reported"):
        return None
    try:
        return cast(val)
    except ValueError:
        return None


def clean_text(raw: list[str] | str | None, cap: int = 1200) -> str:
    if not raw:
        return ""
    s = " ".join(raw) if isinstance(raw, list) else str(raw)
    s = " ".join(s.split())
    return s[:cap].strip()


def extract_fda_sections(pref_name: str, filename: str, preferred_app: str = "") -> dict:
    """Pull verbatim clinical sections from data/raw/openfda/<filename>."""
    path = RAW_FDA / filename
    if not path.exists():
        return {}
    payload = json.loads(path.read_text(encoding="utf-8"))
    labs = payload.get("results") or []
    if not labs:
        return {}

    clean = [l for l in labs if not is_wrong_depot_ester(l, pref_name)] or labs
    single = [l for l in clean if is_single_substance(l)]

    # Prefer the specific application cited in config/report.yaml if present,
    # otherwise the first single-substance label carrying both indications and
    # paediatric use.
    pref_apps = [a.strip().upper() for a in preferred_app.split("/") if a.strip()]
    chosen = None
    if pref_apps:
        for app in pref_apps:
            for l in clean:
                oids = [x.upper() for x in (l.get("openfda", {}).get("application_number") or [])]
                if app in oids:
                    chosen = l
                    break
            if chosen:
                break
    if chosen is None:
        for pool in (single, clean):
            for l in pool:
                if l.get("indications_and_usage") and l.get("pediatric_use"):
                    chosen = l
                    break
            if chosen:
                break
    if chosen is None:
        chosen = single[0] if single else clean[0]

    openfda = chosen.get("openfda", {})
    warnings_text = clean_text(
        chosen.get("warnings_and_cautions") or chosen.get("warnings"), cap=1200
    )
    return {
        "applicationNumber": (openfda.get("application_number") or ["?"])[0],
        "brandName": (openfda.get("brand_name") or [""])[0],
        "labelRoute": "+".join(openfda.get("route") or []),
        "effectiveTime": chosen.get("effective_time", ""),
        "indications": clean_text(chosen.get("indications_and_usage"), cap=1200),
        "contraindications": clean_text(chosen.get("contraindications"), cap=1200),
        "boxedWarning": clean_text(chosen.get("boxed_warning"), cap=1200),
        "dosage": clean_text(chosen.get("dosage_and_administration"), cap=1000),
        "warnings": warnings_text,
        "pediatricUse": clean_text(chosen.get("pediatric_use"), cap=1200),
    }


def update_manifest(entry: dict) -> None:
    paths.ensure(paths.APP_DATA)
    manifest = {"stages": []}
    if MANIFEST.exists():
        manifest = json.loads(MANIFEST.read_text(encoding="utf-8"))
    stages = [s for s in manifest.get("stages", []) if s.get("slug") != SLUG]
    stages.append(entry)
    stages.sort(key=lambda s: s.get("order", 99))
    MANIFEST.write_text(json.dumps({"stages": stages}, indent=2) + "\n", encoding="utf-8")


def merge_facts(key: str, value: dict) -> None:
    paths.ensure(FACTS.parent)
    facts = json.loads(FACTS.read_text(encoding="utf-8")) if FACTS.exists() else {}
    facts[key] = value
    FACTS.write_text(json.dumps(facts, indent=2) + "\n", encoding="utf-8")


def main() -> None:
    argparse.ArgumentParser(description=__doc__).parse_args()

    with Run(STAGE, "02_hypothesis_set", config="report") as run:
        rcfg = run.config["paediatric_sub12_review"]
        age_cut = float(rcfg["age_cutoff_years"])
        tiers = rcfg["chronic_tiers"]
        tier_order = [t["id"] for t in tiers]
        profiles = rcfg["profiles"]

        axis_rows = read_csv(AXIS_TABLE)
        reg_by = {r["pref_name"]: r for r in read_csv(REG_TABLE)}
        fetch_by = {r["pref_name"]: r for r in read_csv(FETCH_TABLE)}
        tissue_by = {r["parent_chembl_id"]: r for r in read_csv(TISSUE_TABLE)}
        site_by = {r["parent_chembl_id"]: r for r in read_csv(SITE_TABLE)}
        boltz_by = (
            {r["parent_chembl_id"]: r for r in read_csv(BOLTZ_TABLE)}
            if BOLTZ_TABLE.exists()
            else {}
        )

        axis_rows.sort(key=lambda r: int(r["rank"]))

        three_axes_csv: list[dict] = []
        sub12_csv: list[dict] = []
        app_compounds: list[dict] = []
        app_sub12: list[dict] = []

        for ax in axis_rows:
            sub = ax["parent_chembl_id"]
            name = ax["pref_name"]
            rg = reg_by[name]
            ts = tissue_by[sub]
            st = site_by[sub]
            bz = boltz_by.get(sub, {})

            min_age = num(ax["min_age_years"])
            paed_n = int(ax["paediatric_studies"])
            is_sub12 = min_age is not None and min_age < age_cut
            prof = profiles.get(name)

            if is_sub12 and prof is None:
                fail(
                    f"{name} establishes paediatric use at {min_age} y (< {age_cut} y) "
                    "but has no clinical profile in config/report.yaml"
                )

            tier_id = prof["tier"] if prof else ""
            row_csv = {
                # Axis 1: Binding
                "rank": int(ax["rank"]),
                "parent_chembl_id": sub,
                "pref_name": name,
                "control_role": ax["control_role"],
                "cnn_score": ax["cnn_score"],
                "vina_kcal": st["valid_vina_kcal"],
                "best_entry": st["valid_entry"],
                "best_region": st["valid_region"],
                "site_verdict": ax["site_verdict"],
                "atoms_near_132": st["site_atomsNear132"],
                "axis_straddling": st["site_axisStraddling"],
                "boltz_rank": bz.get("boltz_rank", ""),
                "boltz_p_binder": bz.get("affinity_probability_binary", ""),
                "boltz_posebusters": bz.get("posebusters", ""),
                # Axis 2: Target tissue (SO2.4)
                "routes": ax["routes"],
                "oral": ts["oral"],
                "mw": ts["mw"],
                "clogp": ts["clogp"],
                "clogp_band": ts["clogp_band"],
                "tpsa": ts["tpsa"],
                "reference_charge_ph71": ts["reference_charge_ph71"],
                "docked_charge": ts["docked_charge"],
                "cartilage_charge_class": ts["cartilage_charge_class"],
                "anion_arg119_conflict": ts["anion_arg119_conflict"],
                "cys269_min_dist_A": ts["cys269_min_dist_A"],
                "near_cys269": ts["near_cys269"],
                # Axis 3: Paediatric safety (SO3.1-SO3.2) & chronic profile
                "withdrawn_flag": ax["withdrawn_flag"],
                "black_box_warning": ax["black_box_warning"],
                "regulatory_status": ax["regulatory_status"],
                "min_age_years": ax["min_age_years"],
                "age_text": rg["age_text"],
                "age_from_combination": rg["age_from_combination"],
                "exposure_tier": ax["exposure_tier"],
                "paediatric_studies": paed_n,
                "under18_ceiling": ax["under18_ceiling"],
                "under18_floor": ax["under18_floor"],
                "sex_reported_studies": ax["sex_reported_in_n_studies"],
                "sub12_approved": int(is_sub12),
                "sub12_with_studies": int(is_sub12 and paed_n > 0),
                "chronic_10yr_tier": tier_id,
            }
            three_axes_csv.append(row_csv)

            comp_obj = {
                "rank": int(ax["rank"]),
                "id": sub,
                "name": name,
                "control": ax["control_role"] or None,
                # Axis 1
                "cnnScore": num(ax["cnn_score"]),
                "vinaKcal": num(st["valid_vina_kcal"]),
                "entry": st["valid_entry"].upper(),
                "region": st["valid_region"],
                "site": ax["site_verdict"],
                "atomsNear132": num(st["site_atomsNear132"], int) or 0,
                "axisStraddling": st["site_axisStraddling"] == "True",
                "boltzRank": num(bz.get("boltz_rank"), int),
                "boltzPBinder": num(bz.get("affinity_probability_binary")),
                "boltzPb": bz.get("posebusters") or None,
                # Axis 2 (SO2.4)
                "routes": ax["routes"],
                "oral": ts["oral"] == "1",
                "mw": num(ts["mw"]),
                "clogp": num(ts["clogp"]),
                "clogpBand": ts["clogp_band"],
                "tpsa": num(ts["tpsa"]),
                "hbd": num(ts["hbd"], int),
                "hba": num(ts["hba"], int),
                "rotBonds": num(ts["rotatable_bonds"], int),
                "refCharge": num(ts["reference_charge_ph71"], int),
                "dockCharge": num(ts["docked_charge"], int),
                "chargeClass": ts["cartilage_charge_class"],
                "anionArg119Conflict": ts["anion_arg119_conflict"] == "1",
                "cys269Dist": num(ts["cys269_min_dist_A"]),
                "nearCys269": ts["near_cys269"] == "1",
                # Axis 3
                "withdrawn": ax["withdrawn_flag"] == "1",
                "blackBox": ax["black_box_warning"] == "1",
                "regulatory": ax["regulatory_status"],
                "minAge": min_age,
                "ageText": rg["age_text"],
                "ageFromCombo": rg["age_from_combination"] == "1",
                "exposure": ax["exposure_tier"],
                "paedStudies": paed_n,
                "under18Ceiling": num(ax["under18_ceiling"], int),
                "under18Floor": num(ax["under18_floor"], int),
                "sexStudies": int(ax["sex_reported_in_n_studies"]),
                "sub12": is_sub12,
                "sub12WithStudies": is_sub12 and paed_n > 0,
                "chronicTier": tier_id or None,
            }
            app_compounds.append(comp_obj)

            if is_sub12:
                fda_sec = extract_fda_sections(
                    name, fetch_by[name]["file"], prof.get("reference_label", "")
                )
                sub12_entry_csv = {
                    "rank": int(ax["rank"]),
                    "pref_name": name,
                    "parent_chembl_id": sub,
                    "has_paediatric_studies": int(paed_n > 0),
                    "chronic_10yr_tier": tier_id,
                    "therapeutic_class": prof["therapeutic_class"],
                    "min_age_years": ax["min_age_years"],
                    "age_text": rg["age_text"],
                    "age_from_combination": rg["age_from_combination"],
                    "regulatory_status": ax["regulatory_status"],
                    "exposure_tier": ax["exposure_tier"],
                    "paediatric_studies": paed_n,
                    "under18_ceiling": ax["under18_ceiling"],
                    "under18_floor": ax["under18_floor"],
                    "routes": ax["routes"],
                    "black_box_warning": ax["black_box_warning"],
                    "site_verdict": ax["site_verdict"],
                    "cnn_score": ax["cnn_score"],
                    "vina_kcal": st["valid_vina_kcal"],
                    "mw": ts["mw"],
                    "clogp": ts["clogp"],
                    "cartilage_charge_class": ts["cartilage_charge_class"],
                    "reference_charge_ph71": ts["reference_charge_ph71"],
                    "paediatric_indication": " ".join(prof["paediatric_indication"].split()),
                    "dosing_pattern": " ".join(prof["dosing_pattern"].split()),
                    "contraindications_summary": " ".join(prof["contraindications_summary"].split()),
                    "chronic_10yr_assessment": " ".join(prof["chronic_10yr_assessment"].split()),
                    "reference_label": prof["reference_label"],
                    "fda_application": fda_sec.get("applicationNumber", ""),
                    "fda_brand": fda_sec.get("brandName", ""),
                    "fda_effective": fda_sec.get("effectiveTime", ""),
                    "fda_indications_verbatim": fda_sec.get("indications", ""),
                    "fda_contraindications_verbatim": fda_sec.get("contraindications", ""),
                    "fda_boxed_warning_verbatim": fda_sec.get("boxedWarning", ""),
                }
                sub12_csv.append(sub12_entry_csv)

                app_sub12.append({
                    **comp_obj,
                    "therapeuticClass": prof["therapeutic_class"],
                    "paediatricIndication": " ".join(prof["paediatric_indication"].split()),
                    "dosingPattern": " ".join(prof["dosing_pattern"].split()),
                    "contraindicationsSummary": " ".join(prof["contraindications_summary"].split()),
                    "chronicAssessment": " ".join(prof["chronic_10yr_assessment"].split()),
                    "referenceLabel": prof["reference_label"],
                    "fda": fda_sec,
                })

        # Sort sub-12 clinical list by suitability tier, then binding rank
        app_sub12.sort(key=lambda x: (tier_order.index(x["chronicTier"]), x["rank"]))
        sub12_csv.sort(key=lambda x: (tier_order.index(x["chronic_10yr_tier"]), x["rank"]))

        paths.ensure(OUT_THREE_AXES.parent)
        with OUT_THREE_AXES.open("w", newline="", encoding="utf-8") as fh:
            w = csv.DictWriter(fh, fieldnames=list(three_axes_csv[0].keys()))
            w.writeheader()
            w.writerows(three_axes_csv)

        with OUT_SUB12.open("w", newline="", encoding="utf-8") as fh:
            w = csv.DictWriter(fh, fieldnames=list(sub12_csv[0].keys()))
            w.writeheader()
            w.writerows(sub12_csv)

        tier_counts = Counter(x["chronicTier"] for x in app_sub12)
        charge_counts = Counter(x["chargeClass"] for x in app_compounds)
        clogp_counts = Counter(x["clogpBand"] for x in app_compounds)

        summary = {
            "compounds": len(app_compounds),
            "ageCutoff": age_cut,
            "sub12Total": len(app_sub12),
            "sub12WithStudies": sum(1 for x in app_sub12 if x["paedStudies"] > 0),
            "sub12NoStudies": sum(1 for x in app_sub12 if x["paedStudies"] == 0),
            "chronicPlausible": tier_counts.get("chronic_plausible", 0),
            "chronicMajorCaveats": tier_counts.get("chronic_major_caveats", 0),
            "acuteOrProceduralOnly": tier_counts.get("acute_or_procedural_only", 0),
            "oralCount": sum(1 for x in app_compounds if x["oral"]),
            "chargeClasses": dict(charge_counts),
            "clogpBands": dict(clogp_counts),
            "anionArg119Conflict": sum(1 for x in app_compounds if x["anionArg119Conflict"]),
            "nearCys269": sum(1 for x in app_compounds if x["nearCys269"]),
            "tierCounts": dict(tier_counts),
        }

        payload = {
            "summary": summary,
            "tiers": [
                {"id": t["id"], "label": t["label"], "meaning": " ".join(t["meaning"].split())}
                for t in tiers
            ],
            "tissueRules": run.config["tissue_properties"],
            "sub12": app_sub12,
            "compounds": app_compounds,
        }

        paths.ensure(OUT_DIR)
        OUT_JSON.write_text(json.dumps(payload, indent=1) + "\n", encoding="utf-8")

        merge_facts("report", {
            "compounds": summary["compounds"],
            "sub12Total": summary["sub12Total"],
            "sub12WithStudies": summary["sub12WithStudies"],
            "chronicPlausible": summary["chronicPlausible"],
            "chronicMajorCaveats": summary["chronicMajorCaveats"],
            "acuteOrProceduralOnly": summary["acuteOrProceduralOnly"],
            "neutralCount": charge_counts.get("neutral", 0),
            "anionicCount": charge_counts.get("anionic", 0),
            "anionArg119Conflict": summary["anionArg119Conflict"],
            "nearCys269": summary["nearCys269"],
        })

        update_manifest({
            "slug": SLUG,
            "order": 7,
            "title": "Report",
            "subtitle": "The three axes, reported separately",
            "stage": STAGE,
            "ready": True,
        })

        run.say("\nSTAGE 06 / STEP 07 SUMMARY (THREE AXES, NO COMBINED SCORE)")
        run.say("-" * 72)
        run.count("shortlisted compounds on all three axes", summary["compounds"])
        run.count("FDA-established below age 12 (all)", summary["sub12Total"])
        run.count("FDA-established below age 12 AND >=1 paediatric study", summary["sub12WithStudies"])
        run.count("  Tier 1, longer-term oral use plausible", summary["chronicPlausible"])
        run.count("  chronic/repeated use with major caveats", summary["chronicMajorCaveats"])
        run.count("  acute, procedural, or short-term local only", summary["acuteOrProceduralOnly"])
        run.count("  below age 12 with 0 registry studies", summary["sub12NoStudies"])
        run.say("\nTier 1 candidates with evidence of repeated oral use in children or adults:")
        for x in app_sub12:
            if x["chronicTier"] == "chronic_plausible":
                run.say(
                    f"  #{x['rank']:>2} {x['name']:<18} age {x['minAge']:>4.2f} y  "
                    f"paed={x['paedStudies']:>2}  floor={str(x['under18Floor'] or 0):>3}  "
                    f"q={x['refCharge']:+d} ({x['chargeClass']})  cLogP={x['clogp']}  "
                    f"MW={x['mw']}"
                )
        run.say(f"\nwritten  {OUT_THREE_AXES.relative_to(paths.ROOT)}")
        run.say(f"written  {OUT_SUB12.relative_to(paths.ROOT)}")
        run.say(f"written  {OUT_JSON.relative_to(paths.ROOT)}")
        run.say(f"merged   {FACTS.relative_to(paths.ROOT)} key 'report'")
        run.say(f"updated  {MANIFEST.relative_to(paths.ROOT)} slug 'report'")


if __name__ == "__main__":
    main()
