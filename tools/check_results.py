"""Read-only consistency checks for the thesis snapshot using only tracked CSVs."""
from collections import Counter
import csv
from pathlib import Path
import sys

TABLES = Path(__file__).resolve().parents[1] / "results" / "tables"
ID = "parent_chembl_id"


def rows(table):
    with (TABLES / f"{table}.csv").open(newline="", encoding="utf-8") as stream:
        return list(csv.DictReader(stream))


def require(condition, message):
    if not condition:
        raise ValueError(message)


def keyed(table):
    records = rows(table)
    index = {r[ID]: r for r in records}
    require(all(index) and len(index) == len(records), f"{table}: missing or duplicate parent ID")
    return index


def main():
    boxes = rows("receptor_regions")
    plan = rows("screen_plan")
    regions = {r["entry"].lower() + "_" + r["region"] for r in boxes}
    selected = {r["region"] for r in plan}
    require(len(regions) == 12 and len(selected) == 3 and selected <= regions, "Search regions disagree")
    forms = rows("library_geometry")
    parents = set(keyed("library_reference_charge"))
    built = {r[ID] for r in forms}
    require(built <= parents and len(forms) == len({r["library_id"] for r in forms}), "Library IDs disagree")
    require(all(int(r["runs"]) + int(r["records_too_large"]) == len(forms) for r in plan),
            "Regional fit counts differ from the 3D library")
    runs = sum(int(r["runs"]) for r in plan)
    require(runs == sum(int(r["done"]) for r in rows("screen_progress")), "Docking runs incomplete")
    print(f"{len(parents):,} parents, {len(forms):,} 3D forms, {runs:,} docking runs")

    roles = Counter(r["role"] for r in rows("validation_enrichment_scores"))
    negatives = {
        "vs_library_decoys": roles["decoy_library"],
        "vs_measured_inactives": roles["inactive_measured"],
        "vs_all_negatives": roles["decoy_library"] + roles["inactive_measured"],
    }
    metrics = rows("validation_enrichment_metrics")
    require(len(metrics) == 18 and {m["benchmark"] for m in metrics} == negatives.keys(),
            "Missing benchmarks")
    for m in metrics:
        require(int(m["n_negatives"]) == negatives[m["benchmark"]] and
                int(m["n_actives"]) == roles["active_r132c"], "Benchmark counts disagree")
    ranked = keyed("screen_ranking")
    sites = keyed("screen_site_rule")
    require(sites.keys() <= ranked.keys() <= built, "Screen contains unknown parents")
    require(sites.keys() == keyed("screen_shortlist").keys(), "Geometry and site pools differ")
    pool = {k: int(r["site_rank"]) for k, r in sites.items() if r["site_rank"]}
    require(sorted(pool.values()) == list(range(1, len(pool) + 1)), "Invalid site ranks")
    top = {k: v for k, v in pool.items() if v <= 100}
    report = keyed("report_three_axes")
    for table, field in [("screen_wt_counterdock", "site_rank"), ("safety_axis", "rank"),
                         ("report_tissue_properties", "rank"), ("report_three_axes", "rank")]:
        require({k: int(r[field]) for k, r in keyed(table).items()} == top, f"{table}: shortlist mismatch")
    flagged = sum(sites[k]["site_verdict"] == "flagged" for k in top)
    print(f"{len(ranked):,} docked parents, {len(pool)} site ranks, {len(top)} shortlisted, {flagged} flagged")

    under12 = keyed("report_paediatric_sub12_clinical")
    require(under12.keys() == {k for k, r in report.items() if r["sub12_approved"] == "1"},
            "Under-12 review membership differs")
    cohort = keyed("phase2_cohort")
    md = keyed("phase2_md_summary")
    steered = keyed("boltz_steered_ablation")
    require(md.keys() == cohort.keys() == {k for k, r in steered.items() if r["cohort"] != "weak_control_idh2"},
            "MD and steered cohorts differ")
    require(all(r["cohort"] == cohort[k]["cohort"] and int(r["consensus_site_rank"]) == top[k]
                for k, r in md.items()), "MD cohort or rank mismatch")
    require({k for k, r in under12.items() if r["chronic_10yr_tier"] == "chronic_plausible"} ==
            {k for k, r in md.items() if r["cohort"] == "secondary_paediatric_sub12"}, "Tier 1 mismatch")
    stable = {k for k, r in md.items() if r["stability_tier"] == "stable"}
    tracks = {label: sorted((k for k in stable if md[k]["cohort"] == group), key=top.get)
              for label, group in [("A", "secondary_paediatric_sub12"), ("B", "primary_blind_go2")]}
    require(keyed("report_table43_limitations").keys() == set(tracks["A"] + tracks["B"]),
            "Table 4.3 annotations differ from stable candidates")
    print(f"{len(under12)} under-12 reviews, {len(md)} MD trajectories, {len(stable)} stable including controls")
    for label, keys in tracks.items():
        print(f"Track {label} ({len(keys)})  " + ", ".join(report[k]["pref_name"].title() for k in keys))
    snapshot = (len(parents), len(forms), runs, len(ranked), len(pool), len(top), flagged,
                len(under12), len(md), len(stable), len(tracks["A"]), len(tracks["B"]))
    require(snapshot == (2114, 5381, 15190, 2066, 369, 100, 13, 20, 22, 15, 2, 11),
            f"Counts differ from the thesis snapshot: {snapshot}")


if __name__ == "__main__":
    try:
        main()
    except (OSError, KeyError, ValueError, csv.Error) as error:
        sys.exit(f"Result check failed: {error}")
