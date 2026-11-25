"""Stage 04, step 1: decide every docking run the screen will make.

Nothing is docked here. This writes the job list, splits it into shards that
can be run independently, and says what each will cost. Planning is separate
from running because the plan is the thing the methods chapter quotes and the
thing a half-finished screen is checked against.

**Why shards at all.** The screen is around 125 GPU-hours at the measured
rate. A Colab session is capped near twelve hours and disconnects sooner, so
this cannot run in one session however many are available. The work is cut
into pieces that are independent, resumable and order-free: run them one at a
time, or several at once, on one machine or five, and the result is the same.

**What makes a shard safe to re-run.** Each job names its own output file and
the notebook skips a job whose output already exists. So a shard that died
halfway resumes where it stopped, and a shard run twice does the second half
of nothing. No shard shares state with another.

**Which runs exist.** Not records times regions. A compound longer than a
region's side is not docked there (``screen.placement`` in
``config/docking.yaml``), because a pose that fits only along one diagonal is
scored against poses that had room to move.

Usage::

    uv run python pipeline/04_screening/01_plan.py
    uv run python pipeline/04_screening/01_plan.py --shard-hours 4
"""

from __future__ import annotations

import argparse
import csv
import hashlib
import json
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "src"))

from tfm import paths  # noqa: E402
from tfm.frames import box_for_gnina  # noqa: E402
from tfm.run import Run, fail  # noqa: E402

STAGE = "04_screening"
WORK = paths.INTERIM / "docking" / "screen"
RECEPTORS = paths.INTERIM / "docking" / "receptors"
REGIONS = paths.INTERIM / "receptors" / "regions.json"


def shard_of(record_id: str, n: int) -> int:
    """Which shard a record belongs to.

    From a hash of the id, not from its position in the list: the library
    gains and loses records between runs, and position-based assignment would
    move every later record into a different shard, stranding work already
    done under a different shard number.
    """
    h = hashlib.sha256(record_id.encode("utf-8")).digest()
    return int.from_bytes(h[:8], "big") % n


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--shard-hours", type=float, default=None,
                    help="override the target hours per shard")
    ap.add_argument("--rate-seconds", type=float, default=None,
                    help="override the measured seconds per run")
    args = ap.parse_args()

    with Run(STAGE, "01_plan", config="docking") as run:
        cfg = run.config
        scfg, scoring = cfg["screen"], cfg["scoring"]
        regions = {(r["entry"].lower(), r["region"]): r for r in
                   json.loads(REGIONS.read_text(encoding="utf-8"))["regions"]}

        # The measured rate, not an assumption. Written by 10_facts.py from
        # the library-compound runs at the screen's own exhaustiveness.
        facts_path = paths.APP_DATA / "facts.json"
        facts = json.loads(facts_path.read_text(encoding="utf-8")) \
            if facts_path.exists() else {}
        rate = args.rate_seconds or (facts.get("cost") or {}).get("meanSeconds")
        if not rate:
            fail("no measured rate. Run 03_validation/10_facts.py first, or "
                 "pass --rate-seconds.")

        # Every record's longest dimension, which decides where it can go.
        dims: dict[str, float] = {}
        names: dict[str, str] = {}
        for r in csv.DictReader(
                (paths.TABLES / "library_geometry.csv").open(encoding="utf-8")):
            if r.get("longest_dimension_A"):
                dims[r["library_id"]] = float(r["longest_dimension_A"])
                names[r["library_id"]] = r.get("pref_name", "")
        if not dims:
            fail("no library_geometry.csv.")

        # ---- the jobs ------------------------------------------------
        jobs, skipped, per_region = [], 0, {}
        for lid in sorted(dims):
            for site in scfg["regions"]:
                key = (site["entry"].lower(), site["region"])
                reg = regions.get(key)
                if reg is None:
                    fail(f"region {key} is in screen.regions but was never built")
                side = float(reg["side"]) if reg.get("side") \
                    else min(reg["sides"])
                tag = f"{key[0]}_{key[1]}"
                per_region.setdefault(tag, {"side": round(side, 2),
                                            "runs": 0, "skipped": 0})
                if dims[lid] > side:
                    skipped += 1
                    per_region[tag]["skipped"] += 1
                    continue
                per_region[tag]["runs"] += 1
                jobs.append({
                    "mode": "dock",
                    "entry": key[0], "copy": lid, "region": key[1],
                    "receptor": str((RECEPTORS / f"{tag}.pdb")
                                    .relative_to(paths.ROOT)),
                    "ligand": str((WORK / "ligands" / f"{lid}.sdf")
                                  .relative_to(paths.ROOT)),
                    "out": str((WORK / "poses" / f"{lid}_{tag}.sdf")
                               .relative_to(paths.ROOT)),
                    "box": box_for_gnina(reg),
                    "exhaustiveness": scoring["exhaustiveness"],
                    "num_modes": scoring["num_modes"],
                    "seed": scoring["seed"],
                    "cnn_scoring": scoring["cnn"],
                    "cpu": scoring.get("cpu"),
                })

        if not jobs:
            fail("no jobs. Check screen.regions and the library geometry.")

        # ---- the shards ----------------------------------------------
        sh = scfg.get("sharding", {})
        target_h = args.shard_hours or sh.get("target_hours_per_shard", 8)
        total_h = len(jobs) * rate / 3600
        n_shards = max(1, int(total_h / target_h + 0.999))

        # Records, not jobs, are assigned: a record's regions travel together
        # so its ligand file is uploaded once.
        by_record: dict[str, list] = {}
        for j in jobs:
            by_record.setdefault(j["copy"], []).append(j)
        shards: dict[int, list] = {i: [] for i in range(n_shards)}
        for lid, group in by_record.items():
            shards[shard_of(lid, n_shards)].extend(group)

        paths.ensure(WORK)
        (WORK / "jobs.json").write_text(
            json.dumps(jobs, indent=2) + "\n", encoding="utf-8")
        plan = {
            "rateSeconds": rate,
            "runs": len(jobs),
            "runsSkippedTooLarge": skipped,
            "records": len(by_record),
            "regions": per_region,
            "gpuHours": round(total_h, 1),
            "shards": [{"shard": i, "runs": len(v),
                        "records": len({j["copy"] for j in v}),
                        "hours": round(len(v) * rate / 3600, 1)}
                       for i, v in sorted(shards.items())],
        }
        (WORK / "plan.json").write_text(
            json.dumps(plan, indent=2) + "\n", encoding="utf-8")
        for i, v in shards.items():
            paths.ensure(WORK / "shards")
            (WORK / "shards" / f"jobs_{i:02d}.json").write_text(
                json.dumps(v, indent=2) + "\n", encoding="utf-8")

        with (paths.TABLES / "screen_plan.csv").open(
                "w", newline="", encoding="utf-8") as fh:
            w = csv.writer(fh)
            w.writerow(["region", "box_side_A", "runs", "records_too_large"])
            for tag, d in sorted(per_region.items()):
                w.writerow([tag, d["side"], d["runs"], d["skipped"]])

        run.say("")
        for tag, d in sorted(per_region.items()):
            run.say(f"  {tag:<10s} side {d['side']:5.2f} A   "
                    f"{d['runs']:>6,} runs   {d['skipped']:>4} too large")
        run.say("")
        run.count("docking runs planned", len(jobs))
        run.count("runs skipped, compound too large", skipped)
        run.count("records in the screen", len(by_record))
        run.say(f"\n  {rate:.1f}s per run measured  ->  {total_h:,.0f} GPU-hours")
        run.say(f"  cut into {n_shards} shards of about {target_h:g}h each:")
        for s in plan["shards"][:3]:
            run.say(f"      shard {s['shard']:02d}  {s['runs']:>5,} runs  "
                    f"{s['records']:>4} records  ~{s['hours']:.1f}h")
        if n_shards > 3:
            run.say(f"      ... and {n_shards - 3} more")
        run.say(f"\nwritten  {WORK / 'jobs.json'}")
        run.say(f"         {WORK / 'shards'}/  ({n_shards} files)")
        run.say(f"         {paths.TABLES / 'screen_plan.csv'}")
        run.say("\nNext: 02_stage_shard.py <n> writes the upload for one "
                "shard.\nShards are independent: run them in any order, on "
                "any number of machines.")


if __name__ == "__main__":
    main()
