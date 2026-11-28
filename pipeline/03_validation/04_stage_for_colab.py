"""Stage 03, step 4: collect exactly what Colab needs, and say where to put it.

The docking runs on Colab because this machine has no GPU. That hand-off is
the step most likely to go wrong quietly: a receptor file missed, a stale pose
file left in place from an earlier run, an input copied to the wrong folder.

So the hand-off is a script rather than instructions. It gathers the inputs
into one folder with the layout the notebook expects, refuses to include
anything stale, writes a checksum for every file, and prints what to do.

The checksums matter. A file that fails to copy, or copies half, produces
docking results that look fine, and nothing downstream would catch it. The
notebook verifies them before it runs anything.

Usage::

    uv run python pipeline/03_validation/04_stage_for_colab.py
    uv run python pipeline/03_validation/04_stage_for_colab.py --collect
"""

from __future__ import annotations

import argparse
import json
import shutil
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "src"))

from tfm import paths  # noqa: E402
from tfm.run import Run, fail  # noqa: E402

STAGE = "03_validation"
DOCKING = paths.INTERIM / "docking"
STAGED = paths.INTERIM / "colab_upload"
RESULTS_BACK = DOCKING / "validation"


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--collect", action="store_true",
                    help="the other direction: check what came back from Colab")
    args = ap.parse_args()

    with Run(STAGE, "04_stage_for_colab", config="docking") as run:
        jobs_path = DOCKING / "validation" / "jobs.json"
        if not jobs_path.exists():
            fail("no jobs. Run 03_redock.py --dry-run first.")
        jobs = json.loads(jobs_path.read_text(encoding="utf-8"))

        if args.collect:
            run.say("Checking what came back from Colab.\n")
            missing, got = [], []
            for j in jobs:
                out = paths.ROOT / j["out"]
                if out.exists() and out.stat().st_size > 0:
                    got.append(out.name)
                    run.say(f"  {out.name:<34s} {out.stat().st_size:>8,} bytes")
                else:
                    missing.append(j["out"])
                    run.say(f"  {Path(j['out']).name:<34s} MISSING")
            timings = RESULTS_BACK / "timings.json"
            if timings.exists():
                t = json.loads(timings.read_text(encoding="utf-8"))
                if t:
                    mean = sum(x["seconds"] for x in t) / len(t)
                    facts_p = paths.APP_DATA / "facts.json"
                    n_screen_runs = None
                    if facts_p.exists():
                        n_screen_runs = (json.loads(facts_p.read_text(encoding="utf-8"))
                                         .get("placement") or {}).get("runs")
                    run.say(f"\n  mean {mean:.1f}s per run on the Colab GPU")
                    if n_screen_runs:
                        run.say(f"  the full screen is {n_screen_runs:,} site-region runs: "
                                f"about {n_screen_runs * mean / 3600:,.0f} GPU-hours at "
                                "this rate,")
                    run.say("  though these five are reference ligands and "
                            "not typical of the library")
            else:
                run.say("\n  no timings.json: the notebook writes one, so "
                        "either it was not copied\n  back or the run cell did "
                        "not finish")
            if missing:
                fail(f"{len(missing)} pose file(s) did not come back. "
                     "Copy them from Drive into "
                     f"{RESULTS_BACK.relative_to(paths.ROOT)}/")
            run.count("pose files returned", len(got))
            run.say("\nAll poses are back. Next:\n"
                    "    uv run python pipeline/03_validation/03_redock.py")
            return

        # ---- outbound -------------------------------------------------
        if STAGED.exists():
            shutil.rmtree(STAGED)

        # Jobs whose output already exists here are DROPPED from the staged
        # copy. Their outputs are not uploaded (that would make the notebook
        # skip them while hiding stale results), so leaving them in the job
        # list means Colab re-runs work that is already finished and paid for.
        done = [j for j in jobs if (paths.ROOT / j["out"]).exists()
                and (paths.ROOT / j["out"]).stat().st_size > 0]
        jobs = [j for j in jobs if j not in done]
        if done:
            run.say(f"  {len(done)} job(s) already have results here and are "
                    "not being sent again")
        if not jobs:
            fail("every job already has a result. Nothing to send.")

        wanted: list[Path] = []
        for j in jobs:
            wanted.append(paths.ROOT / j["receptor"])
            wanted.append(paths.ROOT / j["ligand"])
        wanted.append(DOCKING / "receptors" / "manifest.json")
        wanted = sorted(set(wanted))

        absent = [w for w in wanted if not w.exists()]
        if absent:
            for w in absent:
                run.say(f"  MISSING  {w}")
            fail("inputs are missing. Run 01_prepare_receptors.py and "
                 "03_redock.py --dry-run.")

        # The pruned job list is written into the staged copy, not over the
        # local one, so the local file stays the full record of what was run.
        paths.ensure(STAGED / jobs_path.relative_to(paths.ROOT).parent)
        staged_jobs = STAGED / jobs_path.relative_to(paths.ROOT)
        staged_jobs.write_text(json.dumps(jobs, indent=2) + "\n",
                               encoding="utf-8")

        manifest = [{"path": str(jobs_path.relative_to(paths.ROOT)),
                     "sha256": paths.sha256(staged_jobs),
                     "bytes": staged_jobs.stat().st_size}]
        for src in wanted:
            rel = src.relative_to(paths.ROOT)
            dst = STAGED / rel
            dst.parent.mkdir(parents=True, exist_ok=True)
            shutil.copy2(src, dst)
            manifest.append({"path": str(rel),
                             "sha256": paths.sha256(src),
                             "bytes": src.stat().st_size})
            run.say(f"  {str(rel):<56s} {src.stat().st_size:>9,} bytes")

        # Stale outputs are NOT staged. The notebook skips any job whose
        # output already exists, so uploading a pose file from an earlier run
        # would silently keep the old result and the new settings would never
        # be applied.
        stale = list((DOCKING / "validation").glob("*_poses.sdf"))
        if stale:
            run.say(f"\n  {len(stale)} pose file(s) from an earlier run are "
                    "NOT being staged:")
            for s in stale:
                run.say(f"    {s.name}")
            run.say("  The notebook skips jobs whose output exists, so "
                    "uploading these would keep\n  the old results.")

        (STAGED / "CHECKSUMS.json").write_text(
            json.dumps({"files": manifest}, indent=2) + "\n", encoding="utf-8")

        total = sum(m["bytes"] for m in manifest)
        run.count("files staged", len(manifest))
        run.say(f"\nstaged   {STAGED}")
        run.say(f"         {total:,} bytes in {len(manifest)} files")
        run.say(f"""
WHAT TO DO, in order
--------------------
1. Upload the staged folder to Google Drive, so that it lands at

       MyDrive/tfm-idh1/

   The folder's INTERNAL layout must be preserved: the notebook expects
   MyDrive/tfm-idh1/data/interim/docking/... exactly as staged. Dragging
   the folder {STAGED.name}/ into MyDrive and renaming it tfm-idh1 does this.

2. Open notebooks/colab_dock.ipynb in Colab.
   Runtime > Change runtime type > T4 GPU. Then run every cell in order.
   It will verify the checksums before it docks anything.

3. When it finishes, it writes the poses back to

       MyDrive/tfm-idh1/results/

   Download that folder and put its contents into

       {RESULTS_BACK.relative_to(paths.ROOT)}/

4. Then, back here:

       uv run python pipeline/03_validation/04_stage_for_colab.py --collect
       uv run python pipeline/03_validation/03_redock.py

   The first checks everything came back and reports the measured timing.
   The second computes the RMSDs locally, with code that is under version
   control, rather than in a notebook cell.
""")


if __name__ == "__main__":
    main()
