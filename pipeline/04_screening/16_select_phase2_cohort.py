"""Stage 04, step 16: lock the committee-proof 22-compound Phase 2 cohort.

Enforces strict independence between GO2 (binding physics and repurposing
deliverability) and GO3 (paediatric safety evidence):

  1. ``approved_control`` (n = 3):
     Olutasidenib (#1), Ivosidenib (#3), Vorasidenib (#31) as positive controls.
  2. ``primary_blind_go2`` (n = 15):
     Top 15 non-control compounds from the enrichment-validated consensus_cs_cv
     shortlist satisfying four pre-stated GO2 deliverability/interaction rules
     (completely blind to GO3 paediatric safety):
       - Currently approved (withdrawn_flag == 0)
       - Oral route (oral == 1) and not an intramuscular fatty-acid depot ester
       - Zero RDKit PAINS alerts (pains_count == 0)
       - At least one directional H-bond in the docked pose (n_hbonds >= 1)
  3. ``secondary_paediatric_sub12`` (n = 4):
     The four ``chronic_plausible`` sub-12 FDA-authorised drugs without a
     black-box warning (from ``report_three_axes.csv``) not already in the
     primary cohort, kept clearly separated so GO2 selection stays unconfounded.

Writes ``results/tables/phase2_cohort.csv``.

Usage::

    uv run python pipeline/04_screening/16_select_phase2_cohort.py
"""

from __future__ import annotations

import csv
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "src"))

from tfm import paths  # noqa: E402
from tfm.run import Run, fail  # noqa: E402

STAGE = "04_screening"
THREE_AXES = paths.TABLES / "report_three_axes.csv"
ORTHO_CSV = paths.TABLES / "screen_orthogonal_signals.csv"
SITE_RULE = paths.TABLES / "screen_site_rule.csv"
REF_CHARGE = paths.TABLES / "library_reference_charge.csv"
OUT_CSV = paths.TABLES / "phase2_cohort.csv"

DEPOT_SUFFIXES = ("DECANOATE", "PALMITATE", "ENANTHATE", "UNDECANOATE", "CYPIONATE", "PROPIONATE")


def main() -> None:
    with Run(STAGE, "16_select_phase2_cohort") as run:
        for p in (THREE_AXES, ORTHO_CSV, SITE_RULE, REF_CHARGE):
            if not p.exists():
                fail(f"missing {p}")

        three = {r["parent_chembl_id"]: r for r in csv.DictReader(THREE_AXES.open(encoding="utf-8"))}
        ortho = {r["parent_chembl_id"]: r for r in csv.DictReader(ORTHO_CSV.open(encoding="utf-8"))}
        site = {}
        for r in csv.DictReader(SITE_RULE.open(encoding="utf-8")):
            if r.get("site_rank") and r["site_rank"].isdigit() and int(r["site_rank"]) <= 100:
                site[r["parent_chembl_id"]] = r
        smiles_map = {
            r["parent_chembl_id"]: r["reference_smiles"]
            for r in csv.DictReader(REF_CHARGE.open(encoding="utf-8"))
        }

        ordered = sorted(three.values(), key=lambda r: int(r["rank"]))
        controls = []
        primary = []
        secondary = []
        skipped_log = []

        for r in ordered:
            cid = r["parent_chembl_id"]
            name = r["pref_name"].strip()
            o = ortho[cid]
            s = site[cid]
            is_ctrl = (r.get("control_role") or "").strip() == "positive"

            row = {
                "cohort": "",
                "consensus_site_rank": int(r["rank"]),
                "parent_chembl_id": cid,
                "pref_name": name,
                "valid_library_id": s["valid_library_id"],
                "best_region": o["best_region"],
                "valid_pose_rank": int(s["valid_pose_rank"]),
                "site_verdict": r["site_verdict"],
                "cnn_score": r["cnn_score"],
                "vina_kcal": r["vina_kcal"],
                "n_hbonds": int(o["n_hbonds"]),
                "n_pi_stack": int(o["n_pi_stack"]),
                "plif_tanimoto_max": o["plif_tanimoto_max"],
                "shape_tanimoto_max": o["shape_tanimoto_max"],
                "routes": r["routes"],
                "withdrawn_flag": r["withdrawn_flag"],
                "pains_count": int(o["pains_count"]),
                "regulatory_status": r["regulatory_status"],
                "min_age_years": r["min_age_years"],
                "chronic_10yr_tier": r["chronic_10yr_tier"],
                "reference_smiles": smiles_map.get(cid, ""),
            }

            if is_ctrl:
                row["cohort"] = "approved_control"
                controls.append(row)
                continue

            if len(primary) < 15:
                reasons = []
                if str(r.get("withdrawn_flag", "0")).strip() == "1":
                    reasons.append("withdrawn")
                if str(r.get("oral", "0")).strip() != "1":
                    reasons.append(f"non-oral({r.get('routes') or 'unrecorded'})")
                if any(name.upper().endswith(suf) for suf in DEPOT_SUFFIXES):
                    reasons.append("depot_ester_prodrug")
                if int(o["pains_count"]) > 0:
                    reasons.append("PAINS")
                if int(o["n_hbonds"]) < 1:
                    reasons.append("zero_hbonds")
                if reasons:
                    skipped_log.append((int(r["rank"]), name, ", ".join(reasons)))
                else:
                    row["cohort"] = "primary_blind_go2"
                    primary.append(row)
                    continue

            if r.get("chronic_10yr_tier") == "chronic_plausible":
                row["cohort"] = "secondary_paediatric_sub12"
                secondary.append(row)

        cohort = controls + primary + secondary
        paths.ensure(OUT_CSV.parent)
        with OUT_CSV.open("w", newline="", encoding="utf-8") as fh:
            w = csv.DictWriter(fh, fieldnames=list(cohort[0].keys()))
            w.writeheader()
            w.writerows(cohort)

        run.say(f"wrote {OUT_CSV} ({len(cohort)} compounds: {len(controls)} controls + {len(primary)} primary blind GO2 + {len(secondary)} secondary paediatric sub-12)")
        run.say("\nexcluded above primary cut (with explicit GO2 reasons):")
        for rk, nm, why in skipped_log:
            run.say(f"  #{rk:2d} {nm:24s} -> {why}")
        run.say("\nLOCKED PHASE 2 COHORT:")
        for x in cohort:
            run.say(
                f"  [{x['cohort']:26s}] #{x['consensus_site_rank']:2d} {x['pref_name']:18s} "
                f"{x['best_region']} Vina={float(x['vina_kcal']):6.2f} "
                f"HB={x['n_hbonds']} PI={x['n_pi_stack']} PLIF={x['plif_tanimoto_max']} "
                f"({x['site_verdict']})"
            )


if __name__ == "__main__":
    main()
