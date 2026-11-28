"""Stage 03, step 13: what was considered, costed, and left for later.

Two methods were weighed as refinements to the screen and neither is part of
it. That is a decision, so it gets numbers rather than a sentence.

* **MM-GBSA** was actually run, on the validation poses, and is therefore
  judged on measurement: step 11 scored them, step 12 compared the ranking
  against the CNN's. This step only re-reads that result.
* **Boltz-2** was not run. It is costed from published figures, every one of
  them attributed in ``config/boltz2.yaml``, against quantities measured
  here: the size of this work's receptors and the size distribution of its
  library. Nothing in the viewer may imply it was tried.

**Why the library check matters.** Boltz-2's documentation sets a hard limit
of 128 atoms on the scored ligand and recommends staying under 56, a limit
set by its training data. Whether that is a real constraint depends on the
library, so it is measured rather than assumed, the same way the box-size
rule was.

**Why the receptor check matters.** The published runtime is quoted for one
benchmark input of 858 residues. Applying it to this work is only honest if
this work's receptors are about that size, so the prepared receptors are
counted and the gap is reported. Runtime scales roughly quadratically, so a
receptor far from the benchmark could not be costed from it at all.

Receptor residues are counted from the fixed columns of the PDB, per the
stage 01 convention, not through a structure library.

Usage::

    uv run python pipeline/03_validation/13_future_methods.py
"""

from __future__ import annotations

import csv
import json
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "src"))

from tfm import paths  # noqa: E402
from tfm.run import Run, fail, load_config  # noqa: E402

STAGE = "03_validation"
RECEPTORS = paths.INTERIM / "docking" / "receptors"
OUT = paths.APP_DATA / "validation" / "future.json"


def residues(pdb: Path) -> dict[str, int]:
    """Residues per chain, from the fixed columns of the ATOM records."""
    seen: dict[str, set] = {}
    with pdb.open(encoding="utf-8") as fh:
        for line in fh:
            if not line.startswith("ATOM"):
                continue
            chain = line[21:22]
            seen.setdefault(chain, set()).add(line[22:27])
    return {c: len(v) for c, v in sorted(seen.items())}


def main() -> None:
    with Run(STAGE, "13_future_methods", config="boltz2") as run:
        cfg = run.config
        rt, lim = cfg["runtime"], cfg["ligand_limits"]

        # ---- how big the thing to be predicted actually is -------------
        rec = []
        for pdb in sorted(RECEPTORS.glob("*_protonated.pdb")):
            per_chain = residues(pdb)
            rec.append({"entry": pdb.name.split("_")[0].upper(),
                        "chains": per_chain,
                        "residues": sum(per_chain.values())})
        if not rec:
            fail("no prepared receptors found.")
        lo = min(r["residues"] for r in rec)
        hi = max(r["residues"] for r in rec)
        bench = int(rt["benchmark_residues"])
        # The benchmark row is only usable if our receptors sit near it.
        # Quadratic scaling means a 20% gap in length is a 44% gap in cost,
        # so the test is stated and its margin reported rather than assumed.
        near = hi <= bench * 1.2 and lo >= bench * 0.6

        # ---- how much of the library it could score --------------------
        # Boltz-2 takes one neutral parent SMILES per SUBSTANCE (not one per
        # protonation/stereoisomer record). Deduplicate by parent_chembl_id
        # taking the maximum heavy-atom count across records of that substance.
        rec_heavy = []
        sub_heavy: dict[str, int] = {}
        for r in csv.DictReader(
                (paths.TABLES / "library_geometry.csv").open(encoding="utf-8")):
            if r.get("n_heavy_atoms"):
                nh = int(r["n_heavy_atoms"])
                rec_heavy.append(nh)
                pid = r.get("parent_chembl_id") or r["library_id"]
                sub_heavy[pid] = max(sub_heavy.get(pid, 0), nh)
        if not sub_heavy:
            fail("no library_geometry.csv.")
        heavy = list(sub_heavy.values())
        n = len(heavy)
        within = sum(1 for x in heavy if x <= int(lim["recommended_max_atoms"]))
        hard = sum(1 for x in heavy if x <= int(lim["max_atoms"]))

        # ---- what that would cost --------------------------------------
        shortlist = int(cfg["costing"]["shortlist_size"])
        secs = float(rt["seconds_per_complex_oss"])
        fast = float(rt["seconds_per_complex_tensorrt"])
        measured_raw = cfg.get("measured") or {}
        measured = {
            k: (v.isoformat() if hasattr(v, "isoformat") else v)
            for k, v in measured_raw.items()
        } if measured_raw else None
        boltz = {
            "status": cfg["status"],
            "licence": cfg["license"],
            "secondsPerComplex": secs,
            "secondsPerComplexFast": fast,
            "gpu": rt["gpu"],
            "benchmarkResidues": bench,
            "receptorResidues": [lo, hi],
            "receptorsNearBenchmark": near,
            "receptors": rec,
            "library": n,
            "libraryRecords": len(rec_heavy),
            "withinRecommended": within,
            "overRecommended": n - within,
            "overHardLimit": n - hard,
            "recommendedMaxAtoms": int(lim["recommended_max_atoms"]),
            "maxAtoms": int(lim["max_atoms"]),
            # One run per substance, NOT per compound per region: a co-folding
            # model is given no search regions, so the screen's 15,190 runs
            # do not apply to it.
            "runs": within,
            "wholeLibraryHours": round(within * secs / 3600, 1),
            "wholeLibraryHoursFast": round(within * fast / 3600, 1),
            "shortlistSize": shortlist,
            "shortlistHours": round(shortlist * secs / 3600, 1),
            "minGpuMemoryGb": int(cfg["requirements"]["min_gpu_memory_gb"]),
            "measured": measured,
        }

        # ---- the one that was actually run -----------------------------
        mm = {}
        sc_path = paths.APP_DATA / "validation" / "scoring.json"
        if sc_path.exists():
            sc = json.loads(sc_path.read_text(encoding="utf-8"))
            mcfg = load_config("mmgbsa").get("future") or {}
            mm = {
                "status": mcfg.get("status", "deferred"),
                "tested": True,
                "cost": sc.get("cost", {}),
                "summary": sc.get("summary", {}),
                "copies": sc.get("screenedCopies"),
            }
            if (mm["cost"].get("shortlistSize")
                    and mm["cost"]["shortlistSize"] != shortlist):
                run.say("  note: the two methods are costed on different "
                        "shortlist sizes, so their hours are not comparable")

        # ---- the screen they would be measured against -----------------
        facts_path = paths.APP_DATA / "facts.json"
        facts = json.loads(facts_path.read_text(encoding="utf-8")) \
            if facts_path.exists() else {}
        screen = {k: (facts.get("cost") or {}).get(k)
                  for k in ("runs", "gpuHours", "meanSeconds")}

        # YAML turns an unquoted date into a datetime.date, which json
        # cannot serialise. The viewer shows these dates beside the quoted
        # figures, so they are carried through as written rather than
        # dropped.
        sources = [{k: (v.isoformat() if hasattr(v, "isoformat") else v)
                    for k, v in src.items()}
                   for src in cfg.get("sources", [])]

        paths.ensure(OUT.parent)
        OUT.write_text(json.dumps(
            {"screen": screen, "mmgbsa": mm, "boltz2": boltz,
             "sources": sources},
            indent=2) + "\n", encoding="utf-8")

        with (paths.TABLES / "future_methods.csv").open(
                "w", newline="", encoding="utf-8") as fh:
            w = csv.writer(fh)
            w.writerow(["method", "run_in_this_work", "status",
                        "unit_cost_seconds", "unit", "runs_if_applied",
                        "hours_if_applied", f"hours_on_{shortlist}"])
            if mm:
                c = mm["cost"]
                w.writerow(["mmgbsa", "yes", mm["status"],
                            c.get("secondsPerRun"), "docking run (9 poses)",
                            screen.get("runs"),
                            c.get("wholeScreenHours"), c.get("shortlistHours")])
            w.writerow(["boltz2", "yes" if boltz["status"] == "run" else "no",
                        boltz["status"],
                        (measured["seconds_per_structure"]
                         if measured and measured.get("seconds_per_structure")
                         else secs),
                        "substance (co-folded, no regions)", boltz["runs"],
                        boltz["wholeLibraryHours"],
                        (measured["wall_clock_hours"]
                         if measured and measured.get("wall_clock_hours")
                         else boltz["shortlistHours"])])

        run.say("")
        for r in rec:
            run.say(f"  {r['entry']}  {r['residues']:>4} residues  "
                    + " ".join(f"{c}={v}" for c, v in r["chains"].items()))
        run.say(f"\n  benchmark row is {bench} residues; ours are {lo}-{hi}: "
                f"{'usable' if near else 'TOO FAR, do not cost from it'}")
        run.count("library records measured", n)
        run.count(f"within the recommended {boltz['recommendedMaxAtoms']} atoms",
                  within)
        run.count(f"over it (lower bound, heavy atoms only)", n - within)
        run.count(f"over the hard {boltz['maxAtoms']}-atom limit",
                  n - hard)
        run.say(f"\n  Boltz-2 would be {within:,} runs, one per compound, "
                f"not {screen.get('runs'):,}")
        run.say(f"  {secs:.1f}s each on an {rt['gpu']}  ->  "
                f"{boltz['wholeLibraryHours']:,.0f} GPU-hours "
                f"({boltz['wholeLibraryHoursFast']:,.0f} with TensorRT), "
                f"against {screen.get('gpuHours')} for the docking screen")
        run.say(f"  on a shortlist of {shortlist}: "
                f"{boltz['shortlistHours']:.0f} h")
        run.say(f"\n  BUT: {boltz['minGpuMemoryGb']} GB of GPU memory is the "
                "documented floor, and the docking here was timed on a 16 GB "
                "T4,\n  so none of the figures above was measured on this "
                "project's own hardware.")
        # Boltz-2 was deferred when this script was written and has since been
        # run, on a rented GPU, over the top 100 only. The costing above is
        # still a WHOLE-LIBRARY projection from someone else's benchmark, which
        # is what this script is for, so it stays; but the measured numbers
        # must be the ones quoted for what was actually done.
        m = load_config("boltz2").get("measured") or {}
        if m:
            run.say(f"\n  SINCE MEASURED on a rented RTX A6000 "
                    f"({m['date']}): {m['inputs_processed']} compounds of the "
                    f"top 100, {m['wall_clock_hours']} h, about "
                    f"${m['approximate_cost_usd']}.")
            run.say(f"  {m['seconds_per_structure']} s per structure against "
                    f"the {rt['seconds_per_complex_oss']} s benchmark above, "
                    "on a slower card at default settings;")
            run.say(f"  peak {m['peak_gpu_mib']:,} MiB, which confirms the "
                    f"{boltz['minGpuMemoryGb']} GB floor rather than "
                    "contradicting it.")
            run.say("  The projection above is therefore a FLOOR by a factor "
                    "of about 4 on this receptor.")
            run.say("  What the run found: see config/boltz2.yaml `result` "
                    "and results/tables/boltz_results.csv.")
        run.say(f"\nwritten  {OUT}")
        run.say(f"         {paths.TABLES / 'future_methods.csv'}")


if __name__ == "__main__":
    main()
