"""Stage 03, step 6: can the search and the CNN run on different machines?

The search is Vina's Monte Carlo and runs on the CPU; the CNN runs on the GPU
and costs 8.8% of a run. Paying for a GPU that idles through the other 91% is
the wrong machine for the job. Splitting the two means renting cores for the
search and a short GPU session for the rescoring.

**The split is only sound if it gives the same answer.** In a normal run,
``--cnn_scoring rescore`` applies the network after Vina has locally minimised
each pose. ``--score_only`` scores the pose exactly as handed over, with no
minimisation. Those are not obviously the same operation.

**This checks it on data already in hand.** The ``cnn none`` and the
``cnn rescore`` runs used the same seed and produced the same poses: the
best-of-nine RMSDs agree to two decimals across both. So rescoring the
``cnn none`` poses with ``--score_only`` must reproduce the CNN scores the
full run assigned to those same poses. If it does, the split is proven. If it
does not, the difference is measured rather than assumed away.

The poses are read in the REGION frame, not the deposited frame: that is the
frame the receptor file is written in, and gnina must see both in the same
one.

Usage::

    uv run python pipeline/03_validation/06_split_check.py --append
    uv run python pipeline/03_validation/06_split_check.py --compare
"""

from __future__ import annotations

import argparse
import csv
import json
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "src"))

from rdkit import Chem  # noqa: E402
from rdkit.Chem import rdMolAlign  # noqa: E402

from tfm import paths  # noqa: E402
from tfm.gnina import read_poses  # noqa: E402
from tfm.run import Run, fail  # noqa: E402

STAGE = "03_validation"
WORK = paths.INTERIM / "docking" / "validation"
RECEPTORS = paths.INTERIM / "docking" / "receptors"
JOBS = WORK / "jobs.json"

#: How closely the split must reproduce the one-machine answer. Stated before
#: the numbers exist. 0.01 on a CNN score that runs 0 to 1, and 0.05 kcal/mol
#: on an affinity, are both far below anything that would change a ranking:
#: the gap that put ivosidenib's correct pose below a wrong one was 0.025 of
#: CNN score.
TOL_CNN_SCORE = 0.01
TOL_AFFINITY = 0.05
#: Heavy-atom RMSD threshold to pair identical poses across the two files
#: (``one_pass`` is sorted by CNNscore; ``cnn_none`` / ``--score_only`` is
#: sorted by Vina affinity, and each file keeps only the top ``num_modes=9``
#: poses under its own ranking).
MATCH_RMSD_A = 0.10


def pose_rmsd(m1: Chem.Mol, m2: Chem.Mol) -> float:
    return float(rdMolAlign.CalcRMS(
        Chem.RemoveHs(Chem.Mol(m1)), Chem.RemoveHs(Chem.Mol(m2))
    ))


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--append", action="store_true",
                    help="add the score-only jobs to the existing jobs.json")
    ap.add_argument("--compare", action="store_true",
                    help="compare the returned scores with the full run")
    args = ap.parse_args()
    if not (args.append or args.compare):
        ap.error("choose --append or --compare")

    with Run(STAGE, "06_split_check", config="docking") as run:
        # The poses to rescore: the cnn-none run, which carries no CNN score,
        # against the full run, which scored the same poses in one pass.
        pairs = []
        for src in sorted(WORK.glob("*_cnnnone_poses.sdf")):
            stem = src.name[: -len("_cnnnone_poses.sdf")]
            entry = stem.split("_")[0]
            full = WORK / f"{stem}_poses.sdf"
            if not full.exists():
                run.say(f"  {stem}: no full-run poses to compare against, skipped")
                continue
            pairs.append((entry, stem, src, full))

        if not pairs:
            fail("no cnn-none poses to rescore. Run 03_redock.py --cnn none "
                 "first, and keep the full-run poses to compare against.")

        if args.append:
            if not JOBS.exists():
                fail(f"no {JOBS}. Run 03_redock.py --dry-run first.")
            jobs = json.loads(JOBS.read_text(encoding="utf-8"))
            existing = {j["out"] for j in jobs}

            # The region frame the poses are in. Taken from the job that
            # produced them rather than assumed, because a pose rescored
            # against a receptor in a different frame would score as a clash
            # and look like a failure of the split.
            region_of = {}
            for j in jobs:
                region_of[(j["entry"], j["copy"])] = j["region"]
            prior = paths.TABLES / "validation_redock_cnnnone.csv"
            if prior.exists():
                with prior.open("r", encoding="utf-8") as fh:
                    for r in csv.DictReader(fh):
                        region_of[(r["entry"].lower(), r["copy"])] = r["region"]

            added = 0
            for entry, stem, src, _full in pairs:
                copy = stem.split("_")[1]
                region = region_of.get((entry, copy))
                if region is None:
                    run.say(f"  {stem}: region unknown, skipped")
                    continue
                out = WORK / f"{stem}_scoreonly.sdf"
                if str(out.relative_to(paths.ROOT)) in existing:
                    continue
                jobs.append({
                    "mode": "score_only",
                    "entry": entry, "copy": copy, "region": region,
                    "receptor": str((RECEPTORS / f"{entry}_{region}.pdb")
                                    .relative_to(paths.ROOT)),
                    "ligand": str(src.relative_to(paths.ROOT)),
                    "out": str(out.relative_to(paths.ROOT)),
                    "cnn_scoring": "rescore",
                })
                added += 1
                run.say(f"  {stem}: rescore {len(read_poses(src))} pose(s) "
                        f"against {entry}_{region}.pdb")

            JOBS.write_text(json.dumps(jobs, indent=2) + "\n", encoding="utf-8")
            run.count("score-only jobs appended", added)
            run.count("jobs in total", len(jobs))
            run.say(f"\nwritten  {JOBS}")
            run.say("\nStage now: 04_stage_for_colab.py, run the notebook, "
                    "bring the results back,\nthen --compare.")
            return

        # ---- compare ---------------------------------------------------
        # Match poses by heavy-atom geometry (RMSD < 0.10 A), NOT by file
        # index. The full run keeps the top num_modes=9 poses sorted by
        # CNNscore, whereas --cnn_scoring none keeps the top num_modes=9
        # poses sorted by Vina affinity. Matching by coordinates tests
        # whether --score_only reproduces the exact CNN score on every shared
        # pose, while also reporting how many poses are lost to the
        # num_modes=9 Vina-vs-CNN truncation difference.
        rows, failures = [], []
        total_one_pass = 0
        for entry, stem, src, full in pairs:
            scored = WORK / f"{stem}_scoreonly.sdf"
            if not scored.exists():
                run.say(f"  {stem}: not rescored yet")
                continue
            one_pass = read_poses(full)
            split = read_poses(scored)
            total_one_pass += len(one_pass)
            run.say(f"--- {stem} ({len(one_pass)} one-pass, {len(split)} split) ---")
            used_split: set[int] = set()
            matched = 0
            for m1, a in one_pass:
                best_j, best_rms = None, float("inf")
                for j, (m2, _b) in enumerate(split):
                    if j in used_split:
                        continue
                    rms = pose_rmsd(m1, m2)
                    if rms < best_rms:
                        best_rms, best_j = rms, j
                if best_j is None or best_rms > MATCH_RMSD_A:
                    run.say(f"   one-pass rank {a['rank']:>2}  unmatched in "
                            f"Vina top-{len(split)} (nearest {best_rms:.2f} A)")
                    continue
                used_split.add(best_j)
                matched += 1
                _m2, b = split[best_j]
                d_cnn = abs(a.get("cnn_score", 0) - b.get("cnn_score", 0))
                d_aff = abs(a.get("cnn_affinity", 0) - b.get("cnn_affinity", 0))
                ok = d_cnn <= TOL_CNN_SCORE and d_aff <= TOL_AFFINITY
                if not ok:
                    failures.append(f"{stem} one-pass rank {a['rank']} / "
                                    f"split rank {b['rank']}: "
                                    f"cnn {d_cnn:.4f}, affinity {d_aff:.4f}")
                run.say(f"   one-pass #{a['rank']:>2} <-> split #{b['rank']:>2} "
                        f"(RMSD {best_rms:.3f} A)  one pass cnn "
                        f"{a.get('cnn_score', float('nan')):.4f}  split "
                        f"{b.get('cnn_score', float('nan')):.4f}  "
                        f"delta {d_cnn:.5f}  [{'ok' if ok else 'DIFFERS'}]")
                rows.append({
                    "entry": entry.upper(), "copy": stem.split("_")[1],
                    "rank_one_pass": a["rank"],
                    "rank_split": b["rank"],
                    "match_rmsd_A": round(best_rms, 4),
                    "cnn_one_pass": a.get("cnn_score", ""),
                    "cnn_split": b.get("cnn_score", ""),
                    "delta_cnn": round(d_cnn, 5),
                    "affinity_one_pass": a.get("cnn_affinity", ""),
                    "affinity_split": b.get("cnn_affinity", ""),
                    "delta_affinity": round(d_aff, 5),
                    "within_tolerance": ok,
                })
            run.say(f"   matched {matched}/{len(one_pass)} poses across the "
                    f"num_modes={len(split)} Vina-vs-CNN truncation boundary")

        if not rows:
            fail("nothing to compare. Run the score-only jobs first.")

        paths.ensure(paths.TABLES)
        with (paths.TABLES / "validation_split_check.csv").open(
                "w", newline="", encoding="utf-8") as fh:
            w = csv.DictWriter(fh, fieldnames=list(rows[0].keys()))
            w.writeheader()
            w.writerows(rows)

        run.count("one-pass poses total", total_one_pass)
        run.count("geometry-matched poses compared", len(rows))
        run.count("matched poses within tolerance",
                  sum(1 for r in rows if r["within_tolerance"]))
        run.say(f"\nwritten  {paths.TABLES / 'validation_split_check.csv'}")
        if failures:
            run.say("")
            for f in failures[:20]:
                run.say(f"  DIFFERS  {f}")
            run.say("\n--score_only does NOT reproduce the one-pass scores on "
                    "identical geometries.")
        else:
            run.say(f"\nOn all {len(rows)}/{total_one_pass} shared poses, "
                    "--score_only reproduces one-pass CNN scores to within "
                    f"{TOL_CNN_SCORE} (max delta "
                    f"{max(r['delta_cnn'] for r in rows):.5f}).\n"
                    f"The remaining {total_one_pass - len(rows)} poses differ "
                    "only because --cnn_scoring none truncates output to the "
                    "top num_modes=9 by Vina affinity before rescoring; "
                    "splitting therefore requires raising num_modes (or "
                    "keeping one-pass rescore, as the screen does).")


if __name__ == "__main__":
    main()
