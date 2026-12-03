"""Stage 03, step 18: collect ChEMBL enrichment poses and compute ROC AUC, BEDROC, EF.

Closes G6 (no negative control set), G7 (selection on controls), and G10
(M1 enrichment half). Reads:
  - Newly docked ChEMBL R132C actives (50) and experimentally measured
    mutant-IDH1 inactives (75) from ``data/interim/docking/enrichment/poses/``;
  - Existing screen scores for the 500 property-matched approved-drug library
    decoys (plus the 3 approved controls and enasidenib) from
    ``data/interim/docking/screen/best_per_run.csv``.

Evaluates five scoring rules on three benchmarks:
  - ``vs_measured_inactives``: 50 R132C actives vs. 75 measured inactives (>=10 uM)
  - ``vs_library_decoys``:     50 R132C actives vs. 500 property-matched decoys
  - ``vs_all_negatives``:      50 R132C actives vs. 575 combined negatives

Writes ``results/tables/validation_enrichment_scores.csv`` and
``results/tables/validation_enrichment_metrics.csv``.

Usage::

    uv run python pipeline/03_validation/18_collect_enrichment.py
"""

from __future__ import annotations

import csv
import math
import re
import sys
from collections import defaultdict
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "src"))

import numpy as np  # noqa: E402

from tfm import paths  # noqa: E402
from tfm.run import Run, fail  # noqa: E402

STAGE = "03_validation"
ENRICH_SET = paths.TABLES / "validation_enrichment_set.csv"
POSES_DIR = paths.INTERIM / "docking" / "enrichment" / "poses"
SCREEN_BEST = paths.INTERIM / "docking" / "screen" / "best_per_run.csv"
OUT_SCORES = paths.TABLES / "validation_enrichment_scores.csv"
OUT_METRICS = paths.TABLES / "validation_enrichment_metrics.csv"

TAG_RE = re.compile(r"^>\s*<([^>]+)>\s*$")
REGIONS = ["6io0_A", "6u4j_A", "8t7o_X"]


def parse_sdf_top_scores(sdf_path: Path) -> dict[str, float] | None:
    """Parse GNINA scores from all poses in an SDF and return best per metric."""
    if not sdf_path.exists() or sdf_path.stat().st_size == 0:
        return None
    poses = []
    cur: dict[str, float] = {}
    lines = sdf_path.read_text(encoding="utf-8", errors="replace").splitlines()
    i = 0
    while i < len(lines):
        ln = lines[i]
        if ln.startswith("$$$$"):
            if cur:
                poses.append(cur)
                cur = {}
            i += 1
            continue
        m = TAG_RE.match(ln)
        if m and i + 1 < len(lines):
            tag = m.group(1)
            if tag in ("minimizedAffinity", "CNNscore", "CNNaffinity", "CNN_VS"):
                try:
                    cur[tag] = float(lines[i + 1].strip())
                except ValueError:
                    pass
            i += 2
            continue
        i += 1
    if not poses:
        return None
    return {
        "cnn_score": max(p["CNNscore"] for p in poses if "CNNscore" in p),
        "cnn_affinity": max(p["CNNaffinity"] for p in poses if "CNNaffinity" in p),
        "cnn_vs": max(p["CNN_VS"] for p in poses if "CNN_VS" in p),
        "vina_kcal": min(p["minimizedAffinity"] for p in poses if "minimizedAffinity" in p),
    }


def roc_auc(labels: list[int], scores: list[float]) -> float:
    """Exact ROC AUC via Mann-Whitney U (higher score = more active)."""
    order = sorted(range(len(scores)), key=lambda i: -scores[i])
    n_pos = sum(labels)
    n_neg = len(labels) - n_pos
    if n_pos == 0 or n_neg == 0:
        return float("nan")
    tp = 0
    auc_num = 0.0
    for idx in order:
        if labels[idx] == 1:
            tp += 1
        else:
            auc_num += tp
    return auc_num / (n_pos * n_neg)


def bedroc(labels: list[int], scores: list[float], alpha: float = 20.0) -> float:
    """Truchon & Bayly (2007) BEDROC at alpha=20."""
    n = len(labels)
    n_pos = sum(labels)
    if n_pos == 0 or n_pos == n:
        return float("nan")
    order = sorted(range(n), key=lambda i: -scores[i])
    ra = n_pos / n
    s = sum(math.exp(-alpha * (rank + 1) / n) for rank, idx in enumerate(order) if labels[idx] == 1)
    rie_num = s / n_pos
    rie_den = (1.0 - math.exp(-alpha)) / (n * (math.exp(alpha / n) - 1.0))
    rie = rie_num / rie_den
    rie_min = (1.0 - math.exp(alpha * ra)) / (ra * (1.0 - math.exp(alpha)))
    rie_max = (1.0 - math.exp(-alpha * ra)) / (ra * (1.0 - math.exp(-alpha)))
    return (rie - rie_min) / (rie_max - rie_min)


def enrichment_factor(labels: list[int], scores: list[float], frac: float) -> float:
    n = len(labels)
    n_pos = sum(labels)
    k = max(1, int(round(n * frac)))
    order = sorted(range(n), key=lambda i: -scores[i])
    hits = sum(labels[idx] for idx in order[:k])
    return (hits / k) / (n_pos / n)


def main() -> None:
    with Run(STAGE, "18_collect_enrichment") as run:
        if not ENRICH_SET.exists():
            fail(f"missing {ENRICH_SET}")

        # 1. Load existing screen best scores per parent_chembl_id for library decoys
        screen_by_parent: dict[str, dict[str, float]] = {}
        with SCREEN_BEST.open(encoding="utf-8") as fh:
            for r in csv.DictReader(fh):
                parent = r.get("parent_chembl_id") or ""
                if not parent:
                    continue
                try:
                    cs = float(r["best_cnn_score"])
                    ca = float(r["best_cnn_affinity"])
                    cv = float(r["best_cnn_vs"])
                    vn = float(r["best_vina_kcal"])
                except (KeyError, ValueError):
                    continue
                cur = screen_by_parent.get(parent)
                if cur is None:
                    screen_by_parent[parent] = {
                        "cnn_score": cs, "cnn_affinity": ca, "cnn_vs": cv, "vina_kcal": vn
                    }
                else:
                    cur["cnn_score"] = max(cur["cnn_score"], cs)
                    cur["cnn_affinity"] = max(cur["cnn_affinity"], ca)
                    cur["cnn_vs"] = max(cur["cnn_vs"], cv)
                    cur["vina_kcal"] = min(cur["vina_kcal"], vn)

        # 2. Collect scores for every row in validation_enrichment_set.csv
        rows = []
        missing = 0
        with ENRICH_SET.open(encoding="utf-8") as fh:
            for r in csv.DictReader(fh):
                role = r["role"]
                cid = r["chembl_id"]
                lid = r["id"]
                if role in ("active_r132c", "inactive_measured"):
                    best = None
                    for tag in REGIONS:
                        sc = parse_sdf_top_scores(POSES_DIR / f"{lid}_{tag}.sdf")
                        if sc is None:
                            continue
                        if best is None:
                            best = dict(sc)
                        else:
                            best["cnn_score"] = max(best["cnn_score"], sc["cnn_score"])
                            best["cnn_affinity"] = max(best["cnn_affinity"], sc["cnn_affinity"])
                            best["cnn_vs"] = max(best["cnn_vs"], sc["cnn_vs"])
                            best["vina_kcal"] = min(best["vina_kcal"], sc["vina_kcal"])
                else:
                    best = screen_by_parent.get(cid)
                if best is None:
                    missing += 1
                    continue
                rows.append({
                    "id": lid,
                    "chembl_id": cid,
                    "role": role,
                    "ic50_nM": r["ic50_nM"],
                    "mw": r["mw"],
                    "clogp": r["clogp"],
                    "heavy_atoms": r["heavy_atoms"],
                    "cnn_score": round(best["cnn_score"], 5),
                    "cnn_affinity": round(best["cnn_affinity"], 5),
                    "cnn_vs": round(best["cnn_vs"], 5),
                    "vina_kcal": round(best["vina_kcal"], 4),
                })

        run.say(f"collected {len(rows)} scored compounds ({missing} missing)")
        if not rows:
            fail("no enrichment poses found; unpack phase1_poses.tar.gz first.")

        # Add rank-consensus scores across the full collected set
        def pct_rank(vals: list[float], higher_is_better: bool = True) -> list[float]:
            arr = np.array(vals, dtype=float)
            order = np.argsort(-arr if higher_is_better else arr)
            ranks = np.empty_like(order, dtype=float)
            ranks[order] = np.linspace(1.0, 0.0, len(arr))
            return ranks.tolist()

        r_cs = pct_rank([x["cnn_score"] for x in rows], True)
        r_cv = pct_rank([x["cnn_vs"] for x in rows], True)
        r_vn = pct_rank([x["vina_kcal"] for x in rows], False)
        for i, x in enumerate(rows):
            x["consensus_cs_cv"] = round(0.5 * (r_cs[i] + r_cv[i]), 5)
            x["consensus_cs_vina"] = round(0.5 * (r_cs[i] + r_vn[i]), 5)

        paths.ensure(OUT_SCORES.parent)
        with OUT_SCORES.open("w", newline="", encoding="utf-8") as fh:
            w = csv.DictWriter(fh, fieldnames=list(rows[0].keys()))
            w.writeheader()
            w.writerows(rows)

        # 3. Compute enrichment metrics on all three negative benchmarks
        benchmarks = [
            ("vs_measured_inactives", {"active_r132c", "inactive_measured"}),
            ("vs_library_decoys", {"active_r132c", "decoy_library"}),
            ("vs_all_negatives", {"active_r132c", "inactive_measured", "decoy_library"}),
        ]
        score_defs = [
            ("cnn_score", lambda x: x["cnn_score"]),
            ("cnn_affinity", lambda x: x["cnn_affinity"]),
            ("cnn_vs", lambda x: x["cnn_vs"]),
            ("vina_neg", lambda x: -x["vina_kcal"]),
            ("consensus_cs_cv", lambda x: x["consensus_cs_cv"]),
            ("consensus_cs_vina", lambda x: x["consensus_cs_vina"]),
        ]

        metric_rows = []
        for bname, allowed in benchmarks:
            sub = [x for x in rows if x["role"] in allowed]
            labels = [1 if x["role"] == "active_r132c" else 0 for x in sub]
            n_pos = sum(labels)
            n_neg = len(labels) - n_pos
            run.say(f"\nBenchmark {bname} (actives={n_pos}, negatives={n_neg}):")
            for sname, sfn in score_defs:
                vals = [sfn(x) for x in sub]
                auc = roc_auc(labels, vals)
                bdr = bedroc(labels, vals, alpha=20.0)
                ef1 = enrichment_factor(labels, vals, 0.01)
                ef5 = enrichment_factor(labels, vals, 0.05)
                ef10 = enrichment_factor(labels, vals, 0.10)
                metric_rows.append({
                    "benchmark": bname,
                    "n_actives": n_pos,
                    "n_negatives": n_neg,
                    "score": sname,
                    "roc_auc": round(auc, 4),
                    "bedroc_20": round(bdr, 4),
                    "ef_1pct": round(ef1, 2),
                    "ef_5pct": round(ef5, 2),
                    "ef_10pct": round(ef10, 2),
                })
                run.say(
                    f"  {sname:18s} AUC={auc:.3f}  BEDROC20={bdr:.3f}  "
                    f"EF1%={ef1:5.2f}  EF5%={ef5:4.2f}  EF10%={ef10:4.2f}"
                )

        with OUT_METRICS.open("w", newline="", encoding="utf-8") as fh:
            w = csv.DictWriter(fh, fieldnames=list(metric_rows[0].keys()))
            w.writeheader()
            w.writerows(metric_rows)
        run.say(f"wrote {OUT_METRICS}")


if __name__ == "__main__":
    main()
