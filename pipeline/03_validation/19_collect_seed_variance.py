"""Stage 03, step 19: collect 50-compound x 3-region x 3-seed variance runs (closes G12).

Quantifies stochastic Monte Carlo scatter across three independent seeds and
compares median per-compound standard deviation against the median adjacent-rank
score gap inside the top-100 shortlist (~0.0005 CNNscore).

Usage::

    uv run python pipeline/03_validation/19_collect_seed_variance.py
"""

from __future__ import annotations

import csv
import re
import statistics
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "src"))

from scipy.stats import kendalltau, spearmanr  # noqa: E402

from tfm import paths  # noqa: E402
from tfm.run import Run, fail  # noqa: E402

STAGE = "03_validation"
WORK = paths.INTERIM / "docking" / "seed_variance"
MANIFEST = WORK / "seed_variance_sample.csv"
POSES_DIR = WORK / "poses"
OUT_CSV = paths.TABLES / "validation_seed_variance.csv"

TAG_RE = re.compile(r"^>\s*<([^>]+)>\s*$")
REGIONS = ["6io0_A", "6u4j_A", "8t7o_X"]


def top_scores(sdf_path: Path) -> dict[str, float] | None:
    if not sdf_path.exists() or sdf_path.stat().st_size == 0:
        return None
    poses, cur = [], {}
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
            if tag in ("minimizedAffinity", "CNNscore", "CNN_VS"):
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
        "cnn_vs": max(p["CNN_VS"] for p in poses if "CNN_VS" in p),
        "vina_kcal": min(p["minimizedAffinity"] for p in poses if "minimizedAffinity" in p),
    }


def main() -> None:
    with Run(STAGE, "19_collect_seed_variance") as run:
        if not MANIFEST.exists():
            fail(f"missing {MANIFEST}")
        rows = []
        s0_cs, s1_cs, s2_cs = [], [], []
        with MANIFEST.open(encoding="utf-8") as fh:
            for r in csv.DictReader(fh):
                lid = r["library_id"]
                seed_cs, seed_cv, seed_vn = [], [], []
                for s_idx in (0, 1, 2):
                    best_cs, best_cv, best_vn = None, None, None
                    for tag in REGIONS:
                        sc = top_scores(POSES_DIR / f"{lid}_{tag}_s{s_idx}.sdf")
                        if sc is None:
                            continue
                        best_cs = sc["cnn_score"] if best_cs is None else max(best_cs, sc["cnn_score"])
                        best_cv = sc["cnn_vs"] if best_cv is None else max(best_cv, sc["cnn_vs"])
                        best_vn = sc["vina_kcal"] if best_vn is None else min(best_vn, sc["vina_kcal"])
                    if best_cs is not None:
                        seed_cs.append(best_cs)
                        seed_cv.append(best_cv)
                        seed_vn.append(best_vn)
                if len(seed_cs) < 3:
                    continue
                s0_cs.append(seed_cs[0])
                s1_cs.append(seed_cs[1])
                s2_cs.append(seed_cs[2])
                rows.append({
                    "site_rank": int(r["site_rank"]),
                    "parent_chembl_id": r["parent_chembl_id"],
                    "pref_name": r["pref_name"],
                    "library_id": lid,
                    "cnn_s0": round(seed_cs[0], 5),
                    "cnn_s1": round(seed_cs[1], 5),
                    "cnn_s2": round(seed_cs[2], 5),
                    "cnn_mean": round(statistics.mean(seed_cs), 5),
                    "cnn_sd": round(statistics.stdev(seed_cs), 5),
                    "cnn_range": round(max(seed_cs) - min(seed_cs), 5),
                    "cnn_vs_sd": round(statistics.stdev(seed_cv), 5),
                    "vina_sd": round(statistics.stdev(seed_vn), 4),
                })

        if not rows:
            fail("no completed seed-variance poses found; unpack phase1_poses.tar.gz first.")

        paths.ensure(OUT_CSV.parent)
        with OUT_CSV.open("w", newline="", encoding="utf-8") as fh:
            w = csv.DictWriter(fh, fieldnames=list(rows[0].keys()))
            w.writeheader()
            w.writerows(rows)

        med_sd = statistics.median(x["cnn_sd"] for x in rows)
        max_sd = max(x["cnn_sd"] for x in rows)
        med_vn_sd = statistics.median(x["vina_sd"] for x in rows)
        rho01 = spearmanr(s0_cs, s1_cs).statistic
        rho02 = spearmanr(s0_cs, s2_cs).statistic
        tau01 = kendalltau(s0_cs, s1_cs).statistic
        run.say(f"wrote {OUT_CSV} ({len(rows)} compounds x 3 seeds)")
        run.say(f"CNNscore per-compound SD: median={med_sd:.5f}, max={max_sd:.5f} (vs. ~0.0005 adjacent top-100 gap)")
        run.say(f"Vina per-compound SD:     median={med_vn_sd:.4f} kcal/mol")
        run.say(f"Seed-to-seed rank correlation: Spearman rho={rho01:.3f}/{rho02:.3f}, Kendall tau={tau01:.3f}")


if __name__ == "__main__":
    main()
