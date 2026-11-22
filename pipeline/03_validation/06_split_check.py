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
        rows, failures = [], []
        for entry, stem, src, full in pairs:
            scored = WORK / f"{stem}_scoreonly.sdf"
            if not scored.exists():
                run.say(f"  {stem}: not rescored yet")
                continue
            one_pass = read_poses(full)
            split = read_poses(scored)
            if len(one_pass) != len(split):
                failures.append(f"{stem}: {len(one_pass)} poses in the full "
                                f"run, {len(split)} back from --score_only")
                continue
            run.say(f"--- {stem} ---")
            for (_m1, a), (_m2, b) in zip(one_pass, split):
                d_cnn = abs(a.get("cnn_score", 0) - b.get("cnn_score", 0))
                d_aff = abs(a.get("cnn_affinity", 0) - b.get("cnn_affinity", 0))
                ok = d_cnn <= TOL_CNN_SCORE and d_aff <= TOL_AFFINITY
                if not ok:
                    failures.append(f"{stem} rank {a['rank']}: "
                                    f"cnn {d_cnn:.4f}, affinity {d_aff:.4f}")
                run.say(f"   rank {a['rank']:>2}  one pass cnn "
                        f"{a.get('cnn_score', float('nan')):.4f}  split "
                        f"{b.get('cnn_score', float('nan')):.4f}  "
                        f"delta {d_cnn:.4f}  [{'ok' if ok else 'DIFFERS'}]")
                rows.append({
                    "entry": entry.upper(), "copy": stem.split("_")[1],
                    "rank": a["rank"],
                    "cnn_one_pass": a.get("cnn_score", ""),
                    "cnn_split": b.get("cnn_score", ""),
                    "delta_cnn": round(d_cnn, 5),
                    "affinity_one_pass": a.get("cnn_affinity", ""),
                    "affinity_split": b.get("cnn_affinity", ""),
                    "delta_affinity": round(d_aff, 5),
                    "within_tolerance": ok,
                })

        if not rows:
            fail("nothing to compare. Run the score-only jobs first.")

        paths.ensure(paths.TABLES)
        with (paths.TABLES / "validation_split_check.csv").open(
                "w", newline="", encoding="utf-8") as fh:
            w = csv.DictWriter(fh, fieldnames=list(rows[0].keys()))
            w.writeheader()
            w.writerows(rows)

        run.count("poses compared", len(rows))
        run.count("within tolerance",
                  sum(1 for r in rows if r["within_tolerance"]))
        run.say(f"\nwritten  {paths.TABLES / 'validation_split_check.csv'}")
        if failures:
            run.say("")
            for f in failures[:20]:
                run.say(f"  DIFFERS  {f}")
            run.say("\n--score_only does NOT reproduce the one-pass scores. "
                    "The search and the CNN\ncannot be run on separate "
                    "machines without changing the answer. The size of the\n"
                    "difference is in the table; whether it would change a "
                    "ranking is the next question.")
        else:
            run.say("\n--score_only reproduces the one-pass scores to within "
                    f"{TOL_CNN_SCORE} of CNN score.\nThe search and the CNN "
                    "can run on different machines: cores for the search, a\n"
                    "short GPU session for the rescoring.")


if __name__ == "__main__":
    main()
