"""Read-only checks on the final viewer snapshot. Run from 02 - Code with uv run."""
import csv
import json
from collections import Counter, defaultdict
from pathlib import Path
from statistics import median

ROOT = Path(__file__).resolve().parents[2]
DATA = ROOT / "app/public/data"
TABLES = ROOT / "results/tables"


def rows(name):
    with (TABLES / f"{name}.csv").open(encoding="utf-8", newline="") as stream:
        return list(csv.DictReader(stream))


def export(name):
    return json.loads((DATA / f"{name}.json").read_text())


def check(name, actual, expected):
    if actual != expected:
        raise ValueError(f"{name} mismatch. Refresh stage exports. "
                         f"Found {str(actual)[:100]}, expected {str(expected)[:100]}")


def by_id(records, key="parent_chembl_id"):
    mapping = {r[key]: r for r in records}
    check(f"unique {key}", len(mapping), len(records))
    return mapping


def main():
    facts = export("facts")
    receptors = export("receptors/receptors")
    boxes = rows("receptor_regions")
    check("receptor IDs", {e["id"].upper() for e in receptors["entries"]}, {r["entry"] for r in boxes})
    for entry in receptors["entries"]:
        key = entry["id"]
        structure = DATA / "receptors" / "structures" / f"{key}.pdb"
        check(f"{key} protein chains", {line[21] for line in structure.read_text().splitlines()
              if line.startswith("ATOM  ") and line[21] in "AB"}, {"A", "B"})
        check(f"{key} ligand markers", any(g["role"] == "drug"
              for g in receptors["markers"][key]["hetGroups"]), True)
    check("region sides", {(r["entry"].upper(), r["region"]): r["side"] for r in receptors["regions"]},
          {(r["entry"], r["region"]): float(r["side_A"]) for r in boxes})
    check("regions built", facts["regions"]["built"], len(boxes))
    check("structures", facts["regions"]["entries"], len({r["entry"] for r in boxes}))
    print("01 Receptors and regions", len(receptors["entries"]), len(boxes))

    library = export("library/index")
    forms = rows("library_geometry")
    summary = export("library/summary")
    check("attrition", [r["remaining"] for r in summary["attrition"][:-1]],
          [int(r["remaining"]) for r in rows("library_attrition")])
    check("embedded IDs", {r["id"] for r in library if r["has3d"]}, {r["library_id"] for r in forms})
    parents = {r["parent_chembl_id"] for r in forms}
    check("parent coverage", summary["substances"] - len(summary["excludedSubstances"]), len(parents))
    for k, v in dict(with3d=len(forms), records=len(library), substances=len({r["parent"] for r in library})).items():
        check(k, facts["library"][k], v)
        check(k, summary[k], v)
    print("02 Parents, with coordinates, 3D forms", summary["substances"], len(parents), len(forms))

    plan = rows("screen_plan")
    check("runs", facts["placement"]["runs"], sum(int(r["runs"]) for r in plan))
    check("boxes screened", sorted(facts["regions"]["list"]),
          sorted(r["region"].upper().replace("_", " ") for r in plan))
    comp = rows("validation_region_comparison")
    check("paired comparison", {r["id"]: r["same"] for r in export("validation/regions")["comparison"]},
          {r["library_id"]: r["same_pose"] == "True" for r in comp})
    check("agreements", facts["merged"]["agreed"], sum(r["same_pose"] == "True" for r in comp))
    print("03 Merged box agreement", facts["merged"]["agreed"], "/", len(comp))

    val = export("validation/validation")
    for key, table, ident, metric in [
        ("results", "validation_redock", "copy", "topPoseRmsd"),
        ("crossDocking", "validation_crossdock", "pair", "topRmsdGlobal"),
    ]:
        check(table, {(r.get("entry"), r[ident]): r[metric] for r in val[key]},
              {(r.get("entry"), r[ident]): float(r["top_pose_rmsd_A"]) for r in rows(table)})
    audit = export("validation/phase1")
    check("enrichment", audit["enrichment"]["metrics"], rows("validation_enrichment_metrics"))
    e = audit["enrichment"]
    check("benchmark composition", Counter(r["role"] for r in rows("validation_enrichment_scores")),
          Counter(active_r132c=e["activesR132C"], decoy_library=e["matchedLibraryDecoys"],
                  inactive_measured=e["measuredInactives"]))
    check("median seed scatter", audit["seedVariance"]["summary"]["medianCnnSd"],
          round(median(float(r["cnn_sd"]) for r in rows("validation_seed_variance")), 5))
    print("04 Benchmark rows", len(e["metrics"]))

    ranking = export("screen/ranking")["rows"]
    check("consensus order", [(r["id"], r["rank"], r["scores"]["consensus_cs_cv"]) for r in ranking],
          [(r["parent_chembl_id"], int(r["rank"]), float(r["best_consensus_cs_cv"])) for r in rows("screen_ranking")])
    check("screened parents", facts["screen"]["substances"], len(ranking))
    sites = export("screen/sites")
    site_rows = rows("screen_site_rule")
    pool = {r["parent_chembl_id"]: int(r["site_rank"]) for r in site_rows if r["site_rank"]}
    check("site pool", sites["pool"], len(pool))
    check("geometry survivors", export("screen/shortlist")["survivors"], len(site_rows))
    check("site verdicts", sites["counts"], Counter(r["site_verdict"] for r in site_rows))
    wt = export("screen/phase1")["wtCounterdock"]
    check("WT counter-docking", wt["rows"], rows("screen_wt_counterdock"))
    check("WT clashes", wt["positiveClashes"], sum(float(r["wt_vina_kcal"]) > 0 for r in wt["rows"]))
    shortlist = {r["parent_chembl_id"]: int(r["site_rank"]) for r in wt["rows"]}
    check("filtered ranks", shortlist, {k: v for k, v in pool.items() if v <= len(shortlist)})
    check("shortlist", {r["id"]: r["rank"] for r in sites["rows"]}, shortlist)
    check("flags", facts["screen"]["flaggedInTop"], sum(r["site"] == "flagged" for r in sites["rows"]))
    print("05 Docked, shortlisted, WT clashes", len(ranking), len(shortlist), wt["positiveClashes"])

    safety = export("safety/axis")["compounds"]
    check("safety membership", {r["chembl"]: r["rank"] for r in safety}, shortlist)
    check("safety tiers", {r["chembl"]: (r["regulatory"], r["exposure"], r["paedStudies"]) for r in safety},
          {r["parent_chembl_id"]: (r["regulatory_status"], r["exposure_tier"], int(r["paediatric_studies"])) for r in rows("safety_axis")})
    for path, table, col, field in [("studies", "trial_studies", "nct", "nct_id"),
                                    ("ladder", "label_statements", "evidence", "evidence")]:
        check(table, Counter((drug, r[col]) for drug, group in export("safety/"+path)["compounds"].items() for r in group),
              Counter((r["pref_name"], r[field]) for r in rows("safety_"+table)))
    print("06 FDA sections and paediatric studies", len(rows("safety_label_statements")), len(rows("safety_trial_studies")))

    md = export("screen/phase2_md")
    boltz = export("screen/phase2_boltz")
    check("Boltz-2", boltz["rows"], rows("boltz_steered_ablation"))
    submitted = by_id(rows("boltz_inputs"))
    scored = by_id(rows("boltz_results"))
    check("unsteered inputs", boltz["unsteered"]["submitted"], list(submitted))
    check("unsteered outputs", boltz["unsteered"]["scored"], list(scored))
    check("unsteered output IDs", set(scored) - set(submitted), set())
    for key, row in by_id(boltz["rows"]).items():
        for field, column in [("p_binder", "affinity_probability_binary"), ("posebusters", "posebusters"),
                              ("site_verdict", "boltz_verdict")]:
            check(key + " " + field, row["unsteered_" + field], scored.get(key, {}).get(column, ""))
    print("07 Earlier unsteered run, final shortlist submitted and scored",
          len(shortlist.keys() & submitted.keys()), len(shortlist.keys() & scored.keys()))
    compounds = by_id(md["compounds"])
    check("cohort", {k: r["cohort"] for k, r in compounds.items()},
          {r["parent_chembl_id"]: r["cohort"] for r in rows("phase2_cohort")})
    check("steered MD cohort", {r["parent_chembl_id"] for r in boltz["rows"]
                                if r["cohort"] != "weak_control_idh2"}, set(compounds))
    series = defaultdict(list)
    for r in rows("phase2_md_timeseries"):
        series[r["parent_chembl_id"]].append(dict(t=float(r["time_ns"]), lig_rmsd=float(r["lig_rmsd_A"]),
                                                  ca_rmsd=float(r["prot_ca_rmsd_A"]), hbonds=int(r["n_hbonds"])))
    summaries = by_id(rows("phase2_md_summary"))
    check("MD membership", set(compounds), set(summaries))
    rules = md["protocol"]["stability"]
    for key, c in compounds.items():
        avg = c["lig_rmsd_10_25ns_mean"]
        peak = c["lig_rmsd_10_25ns_max"]
        stable = avg <= rules["stable_mean"] and peak <= rules["stable_max"]
        tier = "stable" if stable else ("moderate_drift" if avg <= rules["drift_mean"] else "unstable")
        check(key + " MD tier", c["stability_tier"], tier)
        check(key + " MD rank", c["consensus_site_rank"], shortlist[key])
        check(key + " trajectory", c["timeseries"], series[key])
        for column, value in summaries[key].items():
            check(key + " " + column, c[column], type(c[column])(value))
    tiers = Counter(c["stability_tier"] for c in compounds.values())
    check("MD tiers", md["counts"], dict(tiers, total=len(compounds)))
    print("07 MD", dict(tiers), "frames", sum(map(len, series.values())))

    report = export("report/report")
    check("report membership", {r["id"]: r["rank"] for r in report["compounds"]}, shortlist)
    report_csv = by_id(rows("report_three_axes"))
    for d in report["compounds"]:
        r = report_csv[d["id"]]
        check(d["name"], (d["chronicTier"] or "", d["refCharge"], d["clogp"], d["minAge"], d["paedStudies"]),
              (r["chronic_10yr_tier"], int(r["reference_charge_ph71"]), float(r["clogp"]),
               float(r["min_age_years"]) if r["min_age_years"] else None, int(r["paediatric_studies"])))
    check("dossiers", {r["id"]: (r["chronicTier"], r["dosingPattern"]) for r in report["sub12"]},
          {r["parent_chembl_id"]: (r["chronic_10yr_tier"], r["dosing_pattern"]) for r in rows("report_paediatric_sub12_clinical")})
    check("Tier 1 cohort", {r["id"] for r in report["sub12"] if r["chronicTier"] == "chronic_plausible"},
          {k for k, r in compounds.items() if r["cohort"] == "secondary_paediatric_sub12"})
    notes = export("report/limitations")
    check("Candidate annotations", notes,
          {r["parent_chembl_id"]: r["limitation"] for r in rows("report_table43_limitations")})
    context = export("report/candidate_context")
    check("Candidate explanations", context, {
        r["parent_chembl_id"]: {"caution": r["plain_language"], "childUse": r["child_use"]}
        for r in rows("report_table43_limitations")
    })
    check("Plain-language caveats", {k for k, v in context.items() if v["caution"]}, set(notes))
    check("Child-use context", {k for k, v in context.items() if v["childUse"]}, {
        k for k, c in compounds.items()
        if c["stability_tier"] == "stable" and c["cohort"] == "secondary_paediatric_sub12"
    })
    check("Candidate limitation coverage", set(notes), {k for k, c in compounds.items()
          if c["stability_tier"] == "stable" and c["cohort"] != "approved_control"})
    print("08 Stable by cohort", dict(Counter(c["cohort"] for c in compounds.values() if c["stability_tier"] == "stable")))


if __name__ == "__main__":
    main()
