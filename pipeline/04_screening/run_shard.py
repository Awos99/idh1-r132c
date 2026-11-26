"""Run docking jobs on whatever machine you are sitting on. NOT a local step.

Every other file in this stage runs on the authoring machine. This one runs
on the compute machine, which has no repository, no uv and no project
environment, so it imports nothing outside the standard library and is
copied across on its own.

**Why this exists beside the Colab notebook.** The notebook is tied to
Google Drive and to one session at a time. This is the same work with the
session removed: point it at a job list, say how many to run at once, and it
saturates the machine. One rented box with many cores finishes in a day what
sixteen Colab sessions finish in a week.

**Why parallelism is taken at the job level.** `config/docking.yaml` pins
``cpu: 1``, so each run is single-threaded and ``--workers`` decides how
many run side by side. The cores do the same work either way; what changes
is that thread scheduling stops being part of the result. A worker count
above the core count will oversubscribe and slow everything down.

**Crash safety.** Each job writes its own output file and is skipped if that
file already exists, so this can be interrupted and restarted freely.
Timings are appended a line at a time to ``timings.jsonl``, never rewritten,
so a kill at any moment loses at most the run in flight.

Usage, on the compute machine::

    python3 run_shard.py --jobs jobs.json --workers 32
    python3 run_shard.py --jobs jobs.json --workers 32 --part 0/4
    python3 run_shard.py --jobs jobs.json --workers 8 --calibrate 40

``--calibrate N`` runs N jobs, reports the measured rate and what the whole
screen would cost at it, and stops. Do that before renting anything.
"""

from __future__ import annotations

import argparse
import json
import os
import shutil
import subprocess
import sys
import time
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
from threading import Lock

LOCK = Lock()


def gnina_command(explicit: str | None) -> list[str]:
    """How to invoke gnina here, checked before any work is attempted.

    Failing now with a clear message costs a second. Failing on the first
    job, after the data has been copied to a rented machine, costs whatever
    that machine charges while someone works out why.
    """
    if explicit:
        return explicit.split()
    found = shutil.which("gnina")
    if found:
        return [found]
    if shutil.which("docker"):
        return ["docker", "run", "--rm", "--gpus", "all",
                "-v", f"{Path.cwd()}:{Path.cwd()}", "-w", str(Path.cwd()),
                "gnina/gnina", "gnina"]
    sys.exit("No gnina found. Install it, or pass --gnina '<command>'.\n"
             "On a machine with Docker and a GPU this needs nothing else:\n"
             "    --gnina 'docker run --rm --gpus all -v $PWD:$PWD -w $PWD "
             "gnina/gnina gnina'")


def build(job: dict, gnina: list[str], device: int | None = None) -> list[str]:
    b = job.get("box")
    cmd = gnina + ["-r", job["receptor"], "-l", job["ligand"],
                   "-o", job["out"], "--cnn_scoring", job["cnn_scoring"]]
    # NOTE: the card is chosen with CUDA_VISIBLE_DEVICES in the process
    # environment (see run_one), NOT with gnina's --device flag. gnina 1.3.3
    # accepts --device but still loads the CNN weights on cuda:0, so a job
    # sent to card 1 dies with "Expected all tensors to be on the same
    # device". Hiding the other card from the process avoids the question.
    if job.get("mode") == "score_only":
        return cmd + ["--score_only"]
    cmd += ["--center_x", str(b["center_x"]), "--center_y", str(b["center_y"]),
            "--center_z", str(b["center_z"]), "--size_x", str(b["size_x"]),
            "--size_y", str(b["size_y"]), "--size_z", str(b["size_z"]),
            "--exhaustiveness", str(job["exhaustiveness"]),
            "--num_modes", str(job["num_modes"]), "--seed", str(job["seed"])]
    if job.get("cpu"):
        cmd += ["--cpu", str(job["cpu"])]
    return cmd


def run_one(job: dict, gnina: list[str], tlog: Path,
            device: int | None = None) -> dict:
    out = Path(job["out"])
    out.parent.mkdir(parents=True, exist_ok=True)
    # Written to a temporary name in the same directory and moved into place
    # only on success. A kill during a write would otherwise leave a short
    # file that every later pass treats as a finished run.
    #
    # The temporary name KEEPS the .sdf suffix. gnina infers the output
    # format from the extension, so a plain ".partial" is rejected outright
    # with "Usage error: Invalid format".
    tmp = out.with_name(out.stem + ".partial" + out.suffix)
    t0 = time.time()
    env = os.environ.copy()
    if device is not None:
        env["CUDA_VISIBLE_DEVICES"] = str(device)
    p = subprocess.run(build({**job, "out": str(tmp)}, gnina, device),
                       capture_output=True, text=True, env=env)
    dt = time.time() - t0
    ok = p.returncode == 0 and tmp.exists() and tmp.stat().st_size > 0
    if ok:
        tmp.replace(out)
    elif tmp.exists():
        tmp.unlink()
    rec = {"job": out.name, "seconds": round(dt, 1), "ok": ok,
           "mode": job.get("mode", "dock"), "entry": job["entry"],
           "region": job["region"], "exhaustiveness": job["exhaustiveness"],
           "cnn_scoring": job["cnn_scoring"], "cpu_requested": job.get("cpu"),
           "cores_available": os.cpu_count(), "host": os.uname().nodename,
           "device": device}
    if not ok:
        rec["error"] = (p.stderr or p.stdout or "").strip().splitlines()[-1:]
    with LOCK:
        with tlog.open("a", encoding="utf-8") as fh:
            fh.write(json.dumps(rec) + "\n")
    return rec


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--jobs", type=Path, default=Path("jobs.json"))
    ap.add_argument("--workers", type=int, default=max(1, (os.cpu_count() or 2)))
    ap.add_argument("--part", help="split the list N ways and run part i: i/N")
    ap.add_argument("--gnina", help="how to invoke gnina")
    ap.add_argument("--calibrate", type=int, metavar="N",
                    help="run N jobs, report the measured rate, stop")
    ap.add_argument("--timings", type=Path, default=Path("timings.jsonl"))
    ap.add_argument("--devices", type=int, default=1,
                    help="how many GPUs to spread the runs over (default 1)")
    args = ap.parse_args()

    if not args.jobs.exists():
        sys.exit(f"no job list at {args.jobs}")
    jobs = json.loads(args.jobs.read_text(encoding="utf-8"))
    total_planned = len(jobs)

    if args.part:
        i, n = (int(x) for x in args.part.split("/"))
        if not 0 <= i < n:
            sys.exit(f"--part {args.part}: i must be in 0..{n - 1}")
        # Strided, not blocked: any contiguous block of a job list is
        # correlated (the same record's regions sit together), so blocks
        # would finish at noticeably different times. A stride gives every
        # part the same mix.
        jobs = jobs[i::n]
        print(f"part {i} of {n}: {len(jobs):,} of {total_planned:,} jobs")

    todo = [j for j in jobs
            if not (Path(j["out"]).exists()
                    and Path(j["out"]).stat().st_size > 0)]
    print(f"{len(jobs) - len(todo):,} already done, {len(todo):,} to run")
    if not todo:
        print("Nothing to do.")
        return

    if args.calibrate:
        todo = todo[: args.calibrate]
        print(f"CALIBRATION: {len(todo)} job(s) only")

    gnina = gnina_command(args.gnina)
    cores = os.cpu_count() or 1
    print(f"gnina: {' '.join(gnina[:3])}{' ...' if len(gnina) > 3 else ''}")
    print(f"{cores} cores, {args.workers} workers, "
          f"--cpu {todo[0].get('cpu')} per run")
    if args.workers > cores:
        print(f"  WARNING: {args.workers} workers on {cores} cores "
              "oversubscribes and will be slower, not faster")
    # Cores are rarely what runs out first. Every concurrent gnina holds its
    # own CUDA context and its own copy of the CNN weights, so GPU memory
    # and system RAM bind before the core count does on a machine with many
    # threads and a modest card. Finding that out after an hour of failures
    # on a rented box is avoidable, so say it before the first job.
    if args.workers > 16:
        print(f"  NOTE: {args.workers} concurrent runs, each with its own "
              "CUDA context and CNN weights.\n"
              "  GPU memory and system RAM, not cores, are the usual limit. "
              "Watch\n"
              "    nvidia-smi --query-gpu=memory.used,memory.total "
              "--format=csv -l 5\n"
              "  and ramp up: a failed run costs the whole job, a conserv"
              "ative worker count\n  costs only time.")

    done = failed = 0
    t0 = time.time()
    if args.devices > 1:
        print(f"spreading over {args.devices} GPUs, round robin")
    with ThreadPoolExecutor(max_workers=args.workers) as pool:
        work = ((j, i % args.devices if args.devices > 1 else None)
                for i, j in enumerate(todo))
        for rec in pool.map(lambda t: run_one(t[0], gnina, args.timings, t[1]),
                            work):
            done += 1
            failed += 0 if rec["ok"] else 1
            if done % 25 == 0 or done == len(todo):
                el = time.time() - t0
                per = el / done
                print(f"[{done:,}/{len(todo):,}] "
                      f"{per * args.workers:.1f}s per run per worker, "
                      f"{done / el * 3600:,.0f} runs/hour, "
                      f"{(len(todo) - done) * per / 3600:.1f}h left"
                      + (f", {failed} failed" if failed else ""))

    el = time.time() - t0
    rate = el / max(1, done)
    print(f"\n{done:,} run(s) in {el / 3600:.2f}h, {failed:,} failed")
    print(f"{done / el * 3600:,.0f} runs per hour on this machine "
          f"({cores} cores, {args.workers} workers)")
    if args.calibrate:
        full = total_planned * rate / 3600
        print(f"\nAt this rate the whole list of {total_planned:,} runs is "
              f"{full:,.1f} hours on THIS machine.")
        print(f"Per core-hour: {done / (el / 3600 * args.workers):,.0f} runs. "
              f"To finish in 24h you need about "
              f"{total_planned / (done / (el / 3600 * args.workers)) / 24:,.0f} "
              "cores running flat out.")
        print("\nPass the measured seconds back to the plan:\n"
              f"    uv run python pipeline/04_screening/01_plan.py "
              f"--rate-seconds {rate * args.workers:.1f}")


if __name__ == "__main__":
    main()
