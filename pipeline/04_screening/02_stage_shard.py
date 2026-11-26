"""Stage 04, step 2: build the upload for one shard of the screen.

Step 1 decided every run and cut them into shards. This prepares one of
them: it extracts that shard's ligands, gathers the receptors, writes a
checksum for every file, and prints what to do with the result.

**Why one shard at a time.** A shard is about eight hours, which fits inside
a Colab session with room to spare. Several can be staged and run at once on
different machines; they share no state, so nothing has to be coordinated
beyond not running the same shard twice (and even that only wastes time, it
cannot corrupt anything, because a job whose output exists is skipped).

**Why the staged layout is identical for every shard.** The shard's job list
is written to the fixed path the notebook reads, so the notebook needs no
shard number and nothing in it changes between shards. The shard number
travels in ``shard.json`` for labelling and for the collect step.

**Resume is free.** Jobs whose output is already here are dropped from the
staged copy, so a shard that half-finished is re-staged as only the part
that is left. The local job list is never pruned: it stays the record of
what the screen consists of.

Usage::

    uv run python pipeline/04_screening/02_stage_shard.py 0
    uv run python pipeline/04_screening/02_stage_shard.py 0 --dry-run
    uv run python pipeline/04_screening/02_stage_shard.py --all

**--all stages the whole screen as one folder.** Shards exist because a
Colab session dies at twelve hours and the upload goes through Drive. A
rented machine has neither limit: the entire screen is 37 MB of input, so
it is copied once with rsync and run from one job list. Use --all there,
and shards only when the work is genuinely split across machines (which
``run_shard.py --part i/N`` can also do without re-planning).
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

STAGE = "04_screening"
WORK = paths.INTERIM / "docking" / "screen"
LIGANDS = WORK / "ligands"
LIBRARY_3D = paths.PROCESSED / "library" / "library_3d.sdf"


def extract_ligands(wanted: set[str], out_dir: Path) -> tuple[int, set[str]]:
    """Write one SDF per wanted record, read from the library in one pass.

    The same conformer file serves all three regions of a record. Each
    region's receptor is already in its own frame with the box at the
    origin, and the search randomises the ligand's starting position inside
    that box, so the input coordinates are a starting conformer and not a
    placement. That is what makes sharding by record worth doing: the file
    is written and uploaded once rather than three times.
    """
    paths.ensure(out_dir)
    written, block = 0, []
    found: set[str] = set()
    with LIBRARY_3D.open(encoding="utf-8") as fh:
        for line in fh:
            block.append(line)
            if line.startswith("$$$$"):
                name = block[0].strip()
                if name in wanted:
                    (out_dir / f"{name}.sdf").write_text(
                        "".join(block), encoding="utf-8")
                    written += 1
                    found.add(name)
                block = []
    return written, wanted - found


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("shard", type=int, nargs="?",
                    help="which shard to stage")
    ap.add_argument("--all", action="store_true",
                    help="stage the whole screen as one folder, for a "
                         "machine that is not session-limited")
    ap.add_argument("--dry-run", action="store_true",
                    help="say what would be staged, write nothing")
    args = ap.parse_args()

    with Run(STAGE, "02_stage_shard", config="docking") as run:
        if (args.shard is None) == (not args.all):
            fail("give a shard number, or --all, but not both.")
        src = (WORK / "jobs.json") if args.all else \
            (WORK / "shards" / f"jobs_{args.shard:02d}.json")
        if not src.exists():
            fail(f"no {src}. Run 01_plan.py first.")
        jobs = json.loads(src.read_text(encoding="utf-8"))
        plan = json.loads((WORK / "plan.json").read_text(encoding="utf-8"))
        n_shards = len(plan["shards"])
        label = "all" if args.all else f"{args.shard:02d}"

        # Resume: anything already here is not sent again.
        done = [j for j in jobs
                if (paths.ROOT / j["out"]).exists()
                and (paths.ROOT / j["out"]).stat().st_size > 0]
        todo = [j for j in jobs if j not in done]
        if done:
            run.say(f"  {len(done)} of {len(jobs)} job(s) already have "
                    "results here and are not being sent again")
        if not todo:
            run.say(f"\nShard {label} is COMPLETE. Nothing to send.")
            run.count("jobs already finished", len(done))
            return

        records = sorted({j["copy"] for j in todo})
        run.say(f"\n  shard {label}"
                + ("" if args.all else f" of {n_shards}")
                + f": {len(todo):,} run(s) over {len(records):,} record(s)")

        if args.dry_run:
            run.count("runs that would be staged", len(todo))
            run.count("records that would be staged", len(records))
            run.say("\nDry run: nothing written.")
            return

        # ---- the ligands ----------------------------------------------
        if not LIBRARY_3D.exists():
            fail(f"no {LIBRARY_3D}. Run 02_library/03_conformers.py first.")
        have = {p.stem for p in LIGANDS.glob("*.sdf")} if LIGANDS.exists() \
            else set()
        need = set(records) - have
        if need:
            written, missing = extract_ligands(need, LIGANDS)
            if missing:
                for m in sorted(missing)[:10]:
                    run.say(f"  MISSING from the library: {m}")
                fail(f"{len(missing)} record(s) in the plan have no conformer "
                     "in library_3d.sdf. The plan and the library disagree; "
                     "re-run 01_plan.py.")
            run.say(f"  extracted {written:,} ligand file(s)")
        else:
            run.say(f"  all {len(records):,} ligand file(s) already extracted")

        # ---- gather ----------------------------------------------------
        staged = paths.INTERIM / "colab_upload_screen" / f"shard_{label}"
        if staged.exists():
            shutil.rmtree(staged)

        wanted = {paths.ROOT / j["receptor"] for j in todo}
        wanted |= {paths.ROOT / j["ligand"] for j in todo}
        wanted.add(WORK.parent / "receptors" / "manifest.json")
        absent = sorted(w for w in wanted if not w.exists())
        if absent:
            for w in absent[:10]:
                run.say(f"  MISSING  {w}")
            fail(f"{len(absent)} input file(s) are missing.")

        # The job list goes to a FIXED path, the same for every shard, so the
        # notebook reads one filename and never needs editing. Which shard it
        # is lives beside it, for the collect step and for the log.
        paths.ensure(staged / WORK.relative_to(paths.ROOT))
        (staged / WORK.relative_to(paths.ROOT) / "jobs.json").write_text(
            json.dumps(todo, indent=2) + "\n", encoding="utf-8")
        (staged / WORK.relative_to(paths.ROOT) / "shard.json").write_text(
            json.dumps({"shard": label, "of": n_shards,
                        "runs": len(todo), "records": len(records),
                        "estimatedHours": round(
                            len(todo) * plan["rateSeconds"] / 3600, 1)},
                       indent=2) + "\n", encoding="utf-8")

        manifest = []
        for rel in ("jobs.json", "shard.json"):
            f = staged / WORK.relative_to(paths.ROOT) / rel
            manifest.append({"path": str(WORK.relative_to(paths.ROOT) / rel),
                             "sha256": paths.sha256(f),
                             "bytes": f.stat().st_size})
        for src in sorted(wanted):
            rel = src.relative_to(paths.ROOT)
            dst = staged / rel
            dst.parent.mkdir(parents=True, exist_ok=True)
            shutil.copy2(src, dst)
            manifest.append({"path": str(rel), "sha256": paths.sha256(src),
                             "bytes": src.stat().st_size})

        (staged / "CHECKSUMS.json").write_text(
            json.dumps({"files": manifest}, indent=2) + "\n", encoding="utf-8")

        total = sum(m["bytes"] for m in manifest)
        hours = len(todo) * plan["rateSeconds"] / 3600
        run.count("runs staged", len(todo))
        run.count("records staged", len(records))
        run.count("files staged", len(manifest))
        run.say(f"\nstaged   {staged}")
        run.say(f"         {total / 1e6:,.1f} MB in {len(manifest):,} files")
        run.say(f"         about {hours:.1f} GPU-hours at the measured "
                f"{plan['rateSeconds']}s per run")
        if args.all:
            run.say(f"""
WHAT TO DO: ONE MACHINE, NO SHARDS
----------------------------------
The whole screen is staged at

    {staged}

whose internal layout mirrors the repository, so the relative paths inside
jobs.json resolve once it is copied to the remote working directory.

1. Copy it, and the runner, to the machine:

       rsync -az --info=progress2 {staged}/ USER@HOST:~/screen/
       scp pipeline/04_screening/run_shard.py USER@HOST:~/screen/

2. There, measure before committing to anything:

       cd ~/screen
       python3 run_shard.py --jobs data/interim/docking/screen/jobs.json \\
           --workers 8 --calibrate 40

   It prints runs per core-hour and the cores a 24-hour finish needs.

3. Then run it out, one worker per core:

       python3 run_shard.py --jobs data/interim/docking/screen/jobs.json \\
           --workers $(nproc)

   Across several machines instead, give each its own stride and nothing
   else changes: --part 0/3, --part 1/3, --part 2/3.

4. Bring the poses back, hourly rather than only at the end, because a
   marketplace host can vanish and take its disk with it:

       rsync -az USER@HOST:~/screen/data/interim/docking/screen/poses/ \\
           data/interim/docking/screen/poses/
       rsync -az USER@HOST:~/screen/timings.jsonl \\
           data/interim/docking/screen/

5. Then here, as often as you like:

       uv run python pipeline/04_screening/03_collect.py
""")
            return

        run.say(f"""
WHAT TO DO, in order
--------------------
1. Upload the CONTENTS of

       {staged}

   to Google Drive so they land at

       MyDrive/tfm-idh1-screen/

   keeping the internal layout, so that the notebook finds
   MyDrive/tfm-idh1-screen/data/interim/docking/screen/jobs.json

   Run several shards at once by using a different Drive folder, or a
   different account, for each. They share nothing.

2. Open notebooks/colab_screen.ipynb in Colab.
   Runtime > Change runtime type > GPU. Run every cell in order.
   It verifies the checksums before docking anything, and it skips any job
   whose output already exists, so a disconnected session is resumed by
   simply running it again.

3. It writes ONE archive back to

       MyDrive/tfm-idh1-screen/results/shard_{args.shard:02d}.tar.gz

   Download it, then here:

       uv run python pipeline/04_screening/03_collect.py \\
           --archive ~/Downloads/shard_{args.shard:02d}.tar.gz

   which unpacks it, checks every run came back, and reports what is left.
""")


if __name__ == "__main__":
    main()
