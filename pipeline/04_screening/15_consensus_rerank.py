"""Stage 04, step 15: apply the ChEMBL-enrichment-winning consensus score across the full screen.

Step 18 (``validation_enrichment_metrics.csv``) demonstrated on 50 independent
R132C actives against 75 measured inactives and 496 property-matched library
decoys that a 50/50 percentile-rank consensus of ``CNNscore`` and ``CNN_VS``
outperforms every single score on early enrichment (BEDROC20 = 0.520 vs. 0.481
for CNNscore; EF5% = 6.07x vs. 4.85x; EF1% = 12.42x combined; AUC = 0.773 vs.
0.726).

This script applies that exact ``consensus_cs_cv`` formula across all screened
approved drugs in ``data/interim/docking/screen/best_per_run.csv``, compares
the consensus top 100 against the original ``CNNscore``-only top 100, and
writes ``results/tables/screen_consensus_ranking.csv``.

Usage::

    uv run python pipeline/04_screening/15_consensus_rerank.py
"""

from __future__ import annotations

import csv
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "src"))

import numpy as np  # noqa: E402

from tfm import paths  # noqa: E402
from tfm.run import Run, fail  # noqa: E402

STAGE = "04_screening"
BEST_RUN = paths.INTERIM / "docking" / "screen" / "best_per_run.csv"
SITE_RULE = paths.TABLES / "screen_site_rule.csv"
ORTHO_CSV = paths.TABLES / "screen_orthogonal_signals.csv"
WT_CSV = paths.TABLES / "screen_wt_counterdock.csv"
OUT_CSV = paths.TABLES / "screen_consensus_ranking.csv"

CONTROLS = {
    "CHEMBL4297610": "positive",
    "CHEMBL3989958": "positive",
    "CHEMBL4279047": "positive",
    "CHEMBL3989949": "weak_idh2",
}


def pct_rank(vals: list[float]) -> np.ndarray:
    arr = np.array(vals, dtype=float)
    order = np.argsort(-arr)
    ranks = np.empty_like(order, dtype=float)
    ranks[order] = np.linspace(1.0, 0.0, len(arr))
    return ranks


def main() -> None:
    with Run(STAGE, "15_consensus_rerank") as run:
        if not BEST_RUN.exists():
            fail(f"missing {BEST_RUN}")

        # Aggregate best CNNscore, CNN_VS, CNNaffinity, Vina per parent_chembl_id
        by_parent: dict[str, dict] = {}
        with BEST_RUN.open(encoding="utf-8") as fh:
            for r in csv.DictReader(fh):
                pid = r["parent_chembl_id"]
                cs = float(r["best_cnn_score"])
                cv = float(r["best_cnn_vs"])
                ca = float(r["best_cnn_affinity"])
                vn = float(r["best_vina_kcal"])
                tag = f"{r['entry'].lower()}_{r['region']}"
                cur = by_parent.get(pid)
                if cur is None:
                    by_parent[pid] = {
                        "parent_chembl_id": pid,
                        "pref_name": r["pref_name"],
                        "n_heavy_atoms": float(r["n_heavy_atoms"]),
                        "mw": float(r["molecular_weight"]),
                        "cnn_score": cs,
                        "cnn_vs": cv,
                        "cnn_affinity": ca,
                        "vina_kcal": vn,
                        "best_cs_region": tag,
                        "best_cv_region": tag,
                    }
                else:
                    if cs > cur["cnn_score"]:
                        cur["cnn_score"] = cs
                        cur["best_cs_region"] = tag
                    if cv > cur["cnn_vs"]:
                        cur["cnn_vs"] = cv
                        cur["best_cv_region"] = tag
                    cur["cnn_affinity"] = max(cur["cnn_affinity"], ca)
                    cur["vina_kcal"] = min(cur["vina_kcal"], vn)

        items = list(by_parent.values())
        r_cs = pct_rank([x["cnn_score"] for x in items])
        r_cv = pct_rank([x["cnn_vs"] for x in items])

        # Original CNNscore rank across all substances
        cs_order = sorted(range(len(items)), key=lambda i: -items[i]["cnn_score"])
        old_rank_map = {items[idx]["parent_chembl_id"]: rk + 1 for rk, idx in enumerate(cs_order)}

        # Load existing site_rank, orthogonal signals, and WT selectivity where available
        site_rank_map: dict[str, str] = {}
        if SITE_RULE.exists():
            with SITE_RULE.open(encoding="utf-8") as fh:
                for r in csv.DictReader(fh):
                    if r.get("site_rank"):
                        site_rank_map[r["parent_chembl_id"]] = r["site_rank"]

        ortho_map: dict[str, dict] = {}
        if ORTHO_CSV.exists():
            with ORTHO_CSV.open(encoding="utf-8") as fh:
                for r in csv.DictReader(fh):
                    ortho_map[r["parent_chembl_id"]] = r

        wt_map: dict[str, dict] = {}
        if WT_CSV.exists():
            with WT_CSV.open(encoding="utf-8") as fh:
                for r in csv.DictReader(fh):
                    wt_map[r["parent_chembl_id"]] = r

        for i, x in enumerate(items):
            x["consensus_score"] = round(float(0.5 * (r_cs[i] + r_cv[i])), 6)
            x["old_cnn_rank"] = old_rank_map[x["parent_chembl_id"]]
            x["old_site_rank"] = site_rank_map.get(x["parent_chembl_id"], "")
            x["control_role"] = CONTROLS.get(x["parent_chembl_id"], "")
            o = ortho_map.get(x["parent_chembl_id"], {})
            w = wt_map.get(x["parent_chembl_id"], {})
            x["deliverability_tier"] = o.get("deliverability_tier", "")
            x["plif_tanimoto_max"] = o.get("plif_tanimoto_max", "")
            x["shape_tanimoto_max"] = o.get("shape_tanimoto_max", "")
            x["delta_cnn_wt"] = w.get("delta_cnn_mut_minus_wt", "")

        items.sort(key=lambda x: (-x["consensus_score"], -x["cnn_score"]))
        for rk, x in enumerate(items, 1):
            x["consensus_rank"] = rk
            x["rank_shift"] = x["old_cnn_rank"] - rk  # positive = moved UP under consensus

        fieldnames = [
            "consensus_rank", "old_cnn_rank", "rank_shift", "old_site_rank",
            "parent_chembl_id", "pref_name", "control_role", "consensus_score",
            "cnn_score", "cnn_vs", "cnn_affinity", "vina_kcal",
            "n_heavy_atoms", "mw", "best_cs_region", "best_cv_region",
            "deliverability_tier", "plif_tanimoto_max", "shape_tanimoto_max", "delta_cnn_wt",
        ]
        paths.ensure(OUT_CSV.parent)
        with OUT_CSV.open("w", newline="", encoding="utf-8") as fh:
            w = csv.DictWriter(fh, fieldnames=fieldnames)
            w.writeheader()
            for x in items:
                w.writerow({k: x[k] for k in fieldnames})

        old_top100 = {x["parent_chembl_id"] for x in items if x["old_cnn_rank"] <= 100}
        new_top100 = {x["parent_chembl_id"] for x in items[:100]}
        overlap = len(old_top100 & new_top100)
        run.say(f"wrote {OUT_CSV} ({len(items)} substances)")
        run.say(f"top-100 overlap between old CNNscore and consensus_cs_cv: {overlap}/100 ({100 - overlap} swapped)")
        run.say("controls under consensus_cs_cv:")
        for x in items:
            if x["control_role"]:
                run.say(
                    f"  {x['pref_name']:14s} ({x['control_role']:9s}): "
                    f"old_rank={x['old_cnn_rank']:4d} -> consensus_rank={x['consensus_rank']:4d} "
                    f"(CNN={x['cnn_score']:.4f}, CNN_VS={x['cnn_vs']:.3f})"
                )
        run.say("top 20 under consensus_cs_cv:")
        for x in items[:20]:
            run.say(
                f"  #{x['consensus_rank']:2d} (was #{x['old_cnn_rank']:3d}) "
                f"{x['pref_name']:22s} cons={x['consensus_score']:.4f} "
                f"CNN={x['cnn_score']:.4f} VS={x['cnn_vs']:.2f} Vina={x['vina_kcal']:6.2f} "
                f"{x['deliverability_tier']}"
            )


if __name__ == "__main__":
    main()
