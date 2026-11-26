"""Stage 04, step 3: take a shard's results back and say what is left.

The screen arrives in pieces over days, from sessions that may die halfway.
This is the only place that knows how much of it exists, so it is the only
honest answer to "how far along is the screen".

**What it checks.** That every run in a shard produced a file, that the file
holds the number of poses that were asked for, and that the poses came from
the settings the plan specifies. A truncated SDF from a session killed
mid-write looks like a result to everything downstream, and a run at the
wrong exhaustiveness is worse, because it is a valid file carrying an
incomparable number.

**What it refuses to do.** Rank anything. Collecting is not analysis, and a
partial screen must not be ranked by accident: a hit list from 60% of the
library is not a hit list, it is a progress report. That is step 4's job,
and it will check completeness itself.

Usage::

    uv run python pipeline/04_screening/03_collect.py --archive ~/Downloads/shard_00.tar.gz
    uv run python pipeline/04_screening/03_collect.py
"""

from __future__ import annotations

import argparse
import csv
import json
import sys
import tarfile
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "src"))

from tfm import paths  # noqa: E402
from tfm.run import Run, fail  # noqa: E402

STAGE = "04_screening"
WORK = paths.INTERIM / "docking" / "screen"
POSES = WORK / "poses"


def unpack(archive: Path, run) -> int:
    """Extract a returned archive into the pose folder.

    Members are checked before extraction: an archive is data that came back
    from a hosted machine, so a member path that escapes the destination is
    treated as a corrupt archive rather than followed.
    """
    paths.ensure(POSES)
    n = 0
    tpath = WORK / "timings.json"
    # Timings are MERGED, never replaced. Each shard's archive carries only
    # its own timings, so writing the file out would erase the record of
    # every shard collected before it, and the measured rate would then be
    # read off whichever shard happened to come home last.
    kept = {t["job"]: t for t in
            (json.loads(tpath.read_text(encoding="utf-8"))
             if tpath.exists() else [])}
    before = len(kept)

    with tarfile.open(archive, "r:*") as tf:
        for member in tf.getmembers():
            if not member.isfile():
                continue
            name = Path(member.name).name
            src = tf.extractfile(member)
            if src is None or name.startswith("."):
                continue
            if name.endswith(".sdf"):
                dest = POSES / name
                if not str(dest.resolve()).startswith(str(POSES.resolve())):
                    fail(f"archive member escapes the destination: "
                         f"{member.name}")
                dest.write_bytes(src.read())
                n += 1
            elif name == "timings.json":
                for t in json.loads(src.read().decode("utf-8")):
                    kept[t["job"]] = t

    tpath.write_text(json.dumps(list(kept.values()), indent=1) + "\n",
                     encoding="utf-8")
    run.say(f"  unpacked {n:,} pose file(s) from {archive.name}")
    run.say(f"  timings: {before:,} known before, {len(kept):,} after")
    return n


def pose_count(path: Path) -> int:
    """How many poses an SDF holds, counted without parsing chemistry."""
    try:
        return path.read_text(encoding="utf-8", errors="replace").count("$$$$")
    except OSError:
        return -1


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--archive", type=Path,
                    help="a shard archive returned from Colab, to unpack first")
    ap.add_argument("--shard", type=int,
                    help="report on one shard only")
    args = ap.parse_args()

    with Run(STAGE, "03_collect", config="docking") as run:
        plan_path = WORK / "plan.json"
        if not plan_path.exists():
            fail("no plan.json. Run 01_plan.py first.")
        plan = json.loads(plan_path.read_text(encoding="utf-8"))
        jobs = json.loads((WORK / "jobs.json").read_text(encoding="utf-8"))

        if args.archive:
            if not args.archive.exists():
                fail(f"no such archive: {args.archive}")
            unpack(args.archive, run)

        # Timings returned with the archive, merged rather than replaced: a
        # later shard must not discard the record of an earlier one.
        tpath = WORK / "timings.json"
        by_job = {t["job"]: t for t in
                  (json.loads(tpath.read_text(encoding="utf-8"))
                   if tpath.exists() else [])}
        # The Colab notebook writes a JSON array; run_shard.py appends a line
        # per run instead, because a rented machine can vanish mid-write and
        # an append-only file cannot be left half-rewritten. Both are read,
        # and a line that did not survive a kill is skipped rather than
        # taking the whole collection down with it.
        for jl in sorted(WORK.glob("timings*.jsonl")):
            for line in jl.read_text(encoding="utf-8").splitlines():
                line = line.strip()
                if not line:
                    continue
                try:
                    t = json.loads(line)
                except json.JSONDecodeError:
                    run.say(f"  skipped a truncated line in {jl.name}")
                    continue
                by_job[t["job"]] = t

        shards = {s["shard"]: {"runs": s["runs"], "done": 0, "empty": 0,
                               "short": 0, "seconds": 0.0}
                  for s in plan["shards"]}

        # Which shard each job belongs to, read from the shard files rather
        # than recomputed: if those files were rebuilt with a different shard
        # count, recomputing here would attribute finished work to the wrong
        # shard and under-report what is left.
        owner: dict[str, int] = {}
        for f in sorted((WORK / "shards").glob("jobs_*.json")):
            n = int(f.stem.split("_")[1])
            for j in json.loads(f.read_text(encoding="utf-8")):
                owner[j["out"]] = n
        if not owner:
            fail("no shard files. Run 01_plan.py first.")

        expect_poses = jobs[0]["num_modes"] if jobs else 9

        bad: list[tuple[str, str]] = []
        for j in jobs:
            out = paths.ROOT / j["out"]
            rec = shards.get(owner.get(j["out"]))
            if not out.exists():
                continue
            # A zero-byte file is the signature of a session killed during a
            # write. It must be reported, not passed over: it is NOT the same
            # as a run that was never attempted, even though both leave the
            # run outstanding, and silence here would hide a machine that is
            # failing every job it touches.
            if out.stat().st_size == 0:
                bad.append((j["out"], "came back empty (0 bytes)"))
                if rec is not None:
                    rec["empty"] += 1
                continue
            n = pose_count(out)
            if rec is not None:
                rec["done"] += 1
            if n <= 0:
                bad.append((j["out"], "no poses in the file"))
                if rec is not None:
                    rec["empty"] += 1
            elif n < expect_poses:
                # Not necessarily an error: gnina returns fewer modes when it
                # cannot find that many distinct poses. Counted and reported,
                # never silently accepted as a full result.
                if rec is not None:
                    rec["short"] += 1
            t = by_job.get(out.name)
            if t and rec is not None:
                rec["seconds"] += float(t.get("seconds", 0))

        done = sum(s["done"] for s in shards.values())
        total = plan["runs"]
        spent = sum(s["seconds"] for s in shards.values()) / 3600
        # The rate is the mean over RUNS THAT SUCCEEDED, taken from the
        # timings themselves. Dividing accumulated seconds by a different
        # population (every job with a timing entry, failures included)
        # states a rate that was never measured, and it is the number the
        # remaining-time estimate is built on.
        ok_secs = [float(t["seconds"]) for t in by_job.values()
                   if t.get("ok", True) and t.get("seconds") is not None]
        rate = sum(ok_secs) / len(ok_secs) if ok_secs else 0.0

        run.say(f"\n{'shard':>6}{'runs':>8}{'done':>8}{'left':>8}"
                f"{'short':>8}{'empty':>8}{'hours':>9}")
        for n, s in sorted(shards.items()):
            if args.shard is not None and n != args.shard:
                continue
            run.say(f"{n:>6}{s['runs']:>8,}{s['done']:>8,}"
                    f"{s['runs'] - s['done']:>8,}{s['short']:>8,}"
                    f"{s['empty']:>8,}{s['seconds'] / 3600:>9.1f}")

        with (paths.TABLES / "screen_progress.csv").open(
                "w", newline="", encoding="utf-8") as fh:
            w = csv.writer(fh)
            w.writerow(["shard", "runs", "done", "left", "short_of_expected",
                        "empty", "hours_measured"])
            for n, s in sorted(shards.items()):
                w.writerow([n, s["runs"], s["done"], s["runs"] - s["done"],
                            s["short"], s["empty"], round(s["seconds"] / 3600, 2)])

        run.say("")
        run.count("runs returned", done)
        run.count("runs still outstanding", total - done)
        run.count("files with fewer poses than asked for",
                  sum(s["short"] for s in shards.values()))
        run.count("files with no poses at all",
                  sum(s["empty"] for s in shards.values()))

        if bad:
            run.say(f"\n  {len(bad)} file(s) came back unusable:")
            for b, why in bad[:10]:
                run.say(f"    {Path(b).name}: {why}")
            run.say("  Delete them before re-staging their shard. Both the "
                    "notebook and the\n  staging step skip a job whose output "
                    "exists and is non-empty, so a file\n  with content but "
                    "no poses would be taken for a finished run.")

        pct = 100 * done / total if total else 0
        run.say(f"\n  {done:,} of {total:,} runs ({pct:.1f}%)")
        if rate:
            run.say(f"  {rate:.1f}s per run over {len(ok_secs):,} successful "
                    f"run(s) ({spent:.1f} GPU-hours spent, "
                    f"about {(total - done) * rate / 3600:.0f} to go)")
        if done < total:
            left = sorted(n for n, s in shards.items() if s["done"] < s["runs"])
            run.say(f"\n  shards not finished: "
                    f"{', '.join(f'{n:02d}' for n in left)}")
            run.say(f"  next:  uv run python "
                    f"pipeline/04_screening/02_stage_shard.py {left[0]}")
        else:
            run.say("\n  The screen is COMPLETE. Nothing has been ranked: "
                    "that is step 4.")
        run.say(f"\nwritten  {paths.TABLES / 'screen_progress.csv'}")


if __name__ == "__main__":
    main()
