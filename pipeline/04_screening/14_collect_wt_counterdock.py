"""Stage 04, step 14: collect WT IDH1 (1T0L) counter-docking selectivity results.

Compares each top-100 candidate's mutant-IDH1 best docking score against its
score in the holo wild-type IDH1 structure (PDB 1T0L, NADP + isocitrate + Ca2+,
ordered alpha10 helix).

Usage::

    uv run python pipeline/04_screening/14_collect_wt_counterdock.py
"""

from __future__ import annotations

import csv
import re
import statistics
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "src"))

from tfm import paths  # noqa: E402
from tfm.run import Run, fail  # noqa: E402

STAGE = "04_screening"
SAFETY_AXIS = paths.TABLES / "safety_axis.csv"
SHORTLIST = paths.TABLES / "screen_shortlist.csv"
POSES_DIR = paths.INTERIM / "docking" / "wt_counterdock" / "poses"
OUT_CSV = paths.TABLES / "screen_wt_counterdock.csv"

TAG_RE = re.compile(r"^>\s*<([^>]+)>\s*$")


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
        "wt_cnn_score": max(p["CNNscore"] for p in poses if "CNNscore" in p),
        "wt_cnn_vs": max(p["CNN_VS"] for p in poses if "CNN_VS" in p),
        "wt_vina_kcal": min(p["minimizedAffinity"] for p in poses if "minimizedAffinity" in p),
    }


def main() -> None:
    with Run(STAGE, "14_collect_wt_counterdock") as run:
        top100 = {
            r["parent_chembl_id"]: int(r["rank"])
            for r in csv.DictReader(SAFETY_AXIS.open(encoding="utf-8"))
        }
        sl = {}
        for r in csv.DictReader(SHORTLIST.open(encoding="utf-8")):
            cid = r["parent_chembl_id"]
            if cid in top100 and cid not in sl:
                sl[cid] = r

        rows = []
        for cid, rk in sorted(top100.items(), key=lambda x: x[1]):
            r = sl[cid]
            lid = r["valid_library_id"]
            sc = top_scores(POSES_DIR / f"{lid}_1t0l_WT.sdf")
            if sc is None:
                continue
            mut_cs = float(r["valid_cnn_score"])
            mut_vn = float(r["valid_vina_kcal"])
            rows.append({
                "site_rank": rk,
                "parent_chembl_id": cid,
                "pref_name": r["pref_name"],
                "control_role": r["control_role"],
                "mut_cnn_score": round(mut_cs, 5),
                "wt_cnn_score": round(sc["wt_cnn_score"], 5),
                "delta_cnn_mut_minus_wt": round(mut_cs - sc["wt_cnn_score"], 5),
                "mut_vina_kcal": round(mut_vn, 4),
                "wt_vina_kcal": round(sc["wt_vina_kcal"], 4),
                "delta_vina_wt_minus_mut": round(sc["wt_vina_kcal"] - mut_vn, 4),
            })

        if not rows:
            fail("no WT counter-docking poses found; unpack phase1_poses.tar.gz first.")
        rows.sort(key=lambda x: x["site_rank"])

        paths.ensure(OUT_CSV.parent)
        with OUT_CSV.open("w", newline="", encoding="utf-8") as fh:
            w = csv.DictWriter(fh, fieldnames=list(rows[0].keys()))
            w.writeheader()
            w.writerows(rows)

        med_dcs = statistics.median(x["delta_cnn_mut_minus_wt"] for x in rows)
        med_dvn = statistics.median(x["delta_vina_wt_minus_mut"] for x in rows)
        run.say(f"wrote {OUT_CSV} ({len(rows)} compounds)")
        run.say(f"median selectivity (mutant better > 0): delta_CNN={med_dcs:+.4f}, delta_Vina={med_dvn:+.2f} kcal/mol")
        for x in rows:
            if x["control_role"] == "positive":
                run.say(
                    f"  CONTROL #{x['site_rank']:2d} {x['pref_name']:14s} "
                    f"mut_CNN={x['mut_cnn_score']:.4f} wt_CNN={x['wt_cnn_score']:.4f} (d={x['delta_cnn_mut_minus_wt']:+.4f}) "
                    f"mut_Vina={x['mut_vina_kcal']:.2f} wt_Vina={x['wt_vina_kcal']:.2f}"
                )


if __name__ == "__main__":
    main()
