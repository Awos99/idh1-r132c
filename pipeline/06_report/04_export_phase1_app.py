"""Stage 06, step 4: export Phase 1 SOTA upgrade tables to JSON for the viewer app.

Writes:
  - ``app/public/data/validation/phase1.json`` (ChEMBL enrichment + G12 seed variance)
  - ``app/public/data/screen/phase1.json``     (consensus re-ranking + PLIF/shape/PAINS + WT counter-docking)
  - ``app/public/data/safety/phase1.json``     (G13 EMA reconciliation + G14 age audit)

Usage::

    uv run python pipeline/06_report/04_export_phase1_app.py
"""

from __future__ import annotations

import csv
import json
import statistics
import sys
from collections import Counter
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "src"))

from scipy.stats import kendalltau, spearmanr  # noqa: E402

from tfm import paths  # noqa: E402
from tfm.run import Run, load_config  # noqa: E402

STAGE = "06_report"
T = paths.TABLES
APP = paths.APP_DATA


def read_csv(path: Path) -> list[dict]:
    with path.open(encoding="utf-8") as fh:
        return list(csv.DictReader(fh))


def write_json(path: Path, obj: dict) -> None:
    paths.ensure(path.parent)
    path.write_text(json.dumps(obj, indent=2) + "\n", encoding="utf-8")


def main() -> None:
    with Run(STAGE, "04_export_phase1_app") as run:
        # 1. Validation: enrichment + G12 seed variance
        enr_metrics = read_csv(T / "validation_enrichment_metrics.csv")
        negatives = {r["benchmark"]: int(r["n_negatives"]) for r in enr_metrics}
        sv_rows = read_csv(T / "validation_seed_variance.csv")
        s0 = [float(r["cnn_s0"]) for r in sv_rows]
        s1 = [float(r["cnn_s1"]) for r in sv_rows]
        s2 = [float(r["cnn_s2"]) for r in sv_rows]
        sv_summary = {
            "nCompounds": len(sv_rows),
            "nRuns": len(sv_rows) * 9,
            "medianCnnSd": round(statistics.median(float(r["cnn_sd"]) for r in sv_rows), 5),
            "maxCnnSd": round(max(float(r["cnn_sd"]) for r in sv_rows), 5),
            "medianVinaSd": round(statistics.median(float(r["vina_sd"]) for r in sv_rows), 4),
            "spearman01": round(float(spearmanr(s0, s1).statistic), 3),
            "spearman02": round(float(spearmanr(s0, s2).statistic), 3),
            "kendall01": round(float(kendalltau(s0, s1).statistic), 3),
            "adjacentGapRef": 0.0005,
        }
        sv_top_scatter = sorted(sv_rows, key=lambda r: -float(r["cnn_sd"]))[:12]
        write_json(APP / "validation" / "phase1.json", {
            "enrichment": {
                "activesR132C": int(enr_metrics[0]["n_actives"]),
                "measuredInactives": negatives["vs_measured_inactives"],
                "matchedLibraryDecoys": negatives["vs_library_decoys"],
                "metrics": enr_metrics,
            },
            "seedVariance": {
                "summary": sv_summary,
                "topScatter": sv_top_scatter,
            },
        })
        run.say("wrote app/public/data/validation/phase1.json")

        # 2. Screening: consensus re-ranking + orthogonal PLIF/shape/PAINS + WT counter-docking
        cons_rows = read_csv(T / "screen_consensus_ranking.csv")
        ortho_rows = read_csv(T / "screen_orthogonal_signals.csv")
        wt_rows = read_csv(T / "screen_wt_counterdock.csv")

        old_top100 = {r["parent_chembl_id"] for r in cons_rows if int(r["old_cnn_rank"]) <= 100}
        new_top100 = {r["parent_chembl_id"] for r in cons_rows[:100]}
        tier_counts = dict(Counter(r["deliverability_tier"] for r in ortho_rows))

        write_json(APP / "screen" / "phase1.json", {
            "consensus": {
                "nTotal": len(cons_rows),
                "top100Overlap": len(old_top100 & new_top100),
                "top100Swapped": 100 - len(old_top100 & new_top100),
                "top25": cons_rows[:25],
            },
            "orthogonal": {
                "deliverability": tier_counts,
                "painsCount": sum(1 for r in ortho_rows if int(r["pains_count"]) > 0),
                "brenkCount": sum(1 for r in ortho_rows if int(r["brenk_count"]) > 0),
                "mdEligible": sum(1 for r in ortho_rows if int(r["md_eligible"]) == 1),
                "topSystemic": [r for r in ortho_rows if int(r["md_eligible"]) == 1 and not r["control_role"]][:15],
            },
            "wtCounterdock": {
                "nAssessed": len(wt_rows),
                "positiveClashes": sum(float(r["wt_vina_kcal"]) > 0 for r in wt_rows),
                "rows": wt_rows,
                "medianDeltaCnn": round(statistics.median(float(r["delta_cnn_mut_minus_wt"]) for r in wt_rows), 4),
                "medianDeltaVina": round(statistics.median(float(r["delta_vina_wt_minus_mut"]) for r in wt_rows), 2),
                "controls": [r for r in wt_rows if r["control_role"] == "positive"],
            },
        })
        run.say("wrote app/public/data/screen/phase1.json")

        # 3. Safety: G13 EMA + G14 continuous-age / custom-band audit
        ema_rows = read_csv(T / "safety_ema_status.csv")
        g14_rows = read_csv(T / "safety_g14_age_audit.csv")
        write_json(APP / "safety" / "phase1.json", {
            "ema": {
                "totalMatched": sum(1 for r in ema_rows if int(r["ema_epar_matches"]) > 0),
                "paediatricTextHits": sum(1 for r in ema_rows if int(r["ema_paediatric_text_hits"]) > 0),
                "noFdaRescued": [
                    r for r in ema_rows
                    if int(r["ema_epar_matches"]) > 0 and r["fda_regulatory_status"] == "no_label"
                ],
            },
            "g14": {
                "nCompounds": len(g14_rows),
                "rescuedByCustomBand": sum(1 for r in g14_rows if int(r["custom_under18_count_upper"]) > 0),
                "rescuedByContinuousAge": sum(1 for r in g14_rows if r["min_continuous_age_years"] != ""),
                "rows": [
                    r for r in g14_rows
                    if int(r["custom_under18_count_upper"]) > 0 or r["min_continuous_age_years"] != ""
                ],
            },
        })
        # 4. Phase 2.1: Steered Boltz-2 ablation (if present)
        boltz_steered_csv = T / "boltz_steered_ablation.csv"
        if boltz_steered_csv.exists():
            bs_rows = read_csv(boltz_steered_csv)
            write_json(APP / "screen" / "phase2_boltz.json", {
                "n": len(bs_rows),
                "unsteered": {
                    "submitted": [r["parent_chembl_id"] for r in read_csv(T / "boltz_inputs.csv")],
                    "scored": [r["parent_chembl_id"] for r in read_csv(T / "boltz_results.csv")],
                },
                "template": "matched sub-pocket",
                "pocketContacts": ["6io0_A: A119/A124/A267/B277/B280", "8t7o_X: A124/A267/B124/B267"],
                "maxDistanceA": 6.0,
                "diffusionSamples": 5,
                "peakVramMib": 37102,
                "costUsd": 1.51,
                "allostericCount": sum(1 for r in bs_rows if r["steered_site_verdict"] == "allosteric"),
                "posebustersPass": sum(1 for r in bs_rows if r["steered_posebusters_raw"] == "pass"),
                "posebustersRelaxedPass": sum(1 for r in bs_rows if r.get("steered_posebusters_relaxed") == "pass"),
                "rows": bs_rows,
            })
            run.say("wrote app/public/data/screen/phase2_boltz.json")

        # Manually reviewed limitations for each candidate.
        limitations = read_csv(T / "report_table43_limitations.csv")
        write_json(APP / "report" / "limitations.json",
                   {r["parent_chembl_id"]: r["limitation"] for r in limitations})
        write_json(APP / "report" / "candidate_context.json", {
            r["parent_chembl_id"]: {"caution": r["plain_language"], "childUse": r["child_use"]}
            for r in limitations
        })
        run.say(f"wrote {len(limitations)} candidate limitations and explanations")

        # Refresh the protocol on existing MD exports without rerunning simulations.
        md_path = APP / "screen" / "phase2_md.json"
        if md_path.exists():
            md = json.loads(md_path.read_text(encoding="utf-8"))
            md["protocol"]["stability"] = load_config("md")["stability"]
            # Snapshot counts are reported per compound in phase2_md_summary.csv.
            md["protocol"]["mmgbsa_model"] = "GBn2 (0.15 M salt)"
            write_json(md_path, md)
            run.say("refreshed phase2_md.json protocol metadata")

        run.say("wrote app/public/data/safety/phase1.json")


if __name__ == "__main__":
    main()
