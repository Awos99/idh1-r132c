"""Stage 03, step 12: which scorer picks the right pose?

Three scorers see the same nine poses for each redocked copy: Vina's
empirical score, gnina's CNN, and MM-GBSA. Every pose has a measured RMSD
against the deposited ligand, so for once there is an answer to mark against.

**The measure.** For each copy, rank the nine poses by a scorer and ask where
the near-native pose ends up. Two numbers come out of that:

* **rank of the best pose** -- where the scorer put the pose with the lowest
  RMSD. 1 is perfect.
* **RMSD of the pose it chose** -- what you would actually get by trusting it.

The second matters more. A scorer that puts the right pose second but whose
own first choice is 4 A out is worse, in use, than one that ranks it first.

**Which copies count.** The headline is computed over the copies in the
regions the screen actually uses: one per structure, three in all. The other
two redocked copies sit in region B, which is not screened, and region B was
shown to differ from region A by less than redocking can resolve. They are
therefore not independent evidence, they are the same question asked twice,
and counting them would inflate n with pseudo-replicates. They are reported
separately, as a consistency check on whether a scorer behaves the same in
both copies of a pocket.

**What this cannot say.** Nothing about ranking compounds against each other.
Three known binders, with no known non-binders, cannot measure enrichment.
MM-GBSA scoring better here would mean it picks poses better, not that it
would find better drugs.

Usage::

    uv run python pipeline/03_validation/12_scoring_compare.py
"""

from __future__ import annotations

import csv
import json
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "src"))

from tfm import paths  # noqa: E402
from tfm.run import Run, fail  # noqa: E402

STAGE = "03_validation"
OUT = paths.APP_DATA / "validation" / "scoring.json"


def main() -> None:
    with Run(STAGE, "12_scoring_compare", config="mmgbsa") as run:
        val = json.loads((paths.APP_DATA / "validation" / "validation.json")
                         .read_text(encoding="utf-8"))
        mm: dict[tuple, float] = {}
        secs: list[float] = []
        p = paths.TABLES / "validation_mmgbsa.csv"
        if p.exists():
            for r in csv.DictReader(p.open(encoding="utf-8")):
                mm[(r["entry"], r["copy"], int(r["rank"]))] = \
                    float(r["mmgbsa_kcal_per_mol"])
                secs.append(float(r["seconds"]))
        if not mm:
            fail("no validation_mmgbsa.csv. Run 11_mmgbsa.py first.")

        threshold = val["threshold"]
        # The regions the screen runs in, read from the config rather than
        # listed here, so this cannot drift from what step 3 decided.
        from tfm.run import load_config  # noqa: PLC0415
        screened = {(x["entry"].lower(), x["region"]) for x in
                    load_config("docking").get("screen", {}).get("regions", [])}
        copies, rows = [], []
        for res in val["results"]:
            poses = res.get("allPoses") or []
            got = [{
                "rank": int(round(x["rank"])),
                "rmsd": x["rmsd_A"],
                "vina": x.get("vina_kcal_per_mol"),
                "cnn": x.get("cnn_score"),
                "mmgbsa": mm.get((res["entry"], res["copy"],
                                  int(round(x["rank"])))),
            } for x in poses]
            got = [g for g in got if g["rmsd"] is not None]
            if not got or any(g["mmgbsa"] is None for g in got):
                run.say(f"  {res['entry']} {res['copy']}: not fully rescored, "
                        "skipped")
                continue

            best_rmsd = min(g["rmsd"] for g in got)
            # Each scorer's own order. Vina and MM-GBSA: lower is better.
            # CNN: higher is better.
            orders = {
                "vina": sorted(got, key=lambda g: g["vina"]),
                "cnn": sorted(got, key=lambda g: -g["cnn"]),
                "mmgbsa": sorted(got, key=lambda g: g["mmgbsa"]),
            }
            entry = {"entry": res["entry"], "copy": res["copy"],
                     "drug": res["drug"], "nPoses": len(got),
                     "region": res["region"],
                     "screened": (res["entry"].lower(), res["region"]) in screened,
                     "bestAvailable": round(best_rmsd, 2), "by": {}}
            for name, order in orders.items():
                chosen = order[0]
                where = next(i + 1 for i, g in enumerate(order)
                             if abs(g["rmsd"] - best_rmsd) < 1e-6)
                entry["by"][name] = {
                    "chosenRmsd": round(chosen["rmsd"], 2),
                    "rankOfBest": where,
                    "ok": chosen["rmsd"] <= threshold,
                }
            copies.append(entry)
            rows.append(got)

        if not copies:
            fail("no copy had all of its poses rescored.")

        # The headline is the screened regions only. See the docstring: the
        # unscreened copies duplicate a question already answered.
        main = [c for c in copies if c["screened"]]
        extra = [c for c in copies if not c["screened"]]
        summary = {}
        for name in ("vina", "cnn", "mmgbsa"):
            picks = [c["by"][name] for c in main]
            summary[name] = {
                "withinThreshold": sum(1 for p in picks if p["ok"]),
                "copies": len(picks),
                "firstTry": sum(1 for p in picks if p["rankOfBest"] == 1),
                "meanChosenRmsd": round(
                    sum(p["chosenRmsd"] for p in picks) / len(picks), 2),
            }

        # ---- what it would cost to use, measured ---------------------
        # The viewer states that MM-GBSA is left as a future refinement on a
        # shortlist rather than added to the screen. That is a cost claim and
        # a benefit claim, so both are computed here from timings rather than
        # written into the page. Docking's own rate comes from facts.json,
        # which takes it from the library-compound runs at the screen's
        # exhaustiveness; MM-GBSA's comes from the run just completed.
        facts_path = paths.APP_DATA / "facts.json"
        facts = json.loads(facts_path.read_text(encoding="utf-8")) \
            if facts_path.exists() else {}
        fcost = facts.get("cost") or {}
        per_pose = sum(secs) / len(secs)
        poses_per_run = round(sum(c["nPoses"] for c in main) / len(main))
        per_run = per_pose * poses_per_run
        shortlist = int((run.config.get("future") or {})
                        .get("shortlist_size", 100))
        cost = {
            "meanSecondsPerPose": round(per_pose, 1),
            "posesScored": len(secs),
            "posesPerRun": poses_per_run,
            "secondsPerRun": round(per_run, 1),
            "dockSecondsPerRun": fcost.get("meanSeconds"),
            "shortlistSize": shortlist,
            "shortlistHours": round(shortlist * per_run / 3600, 1),
        }
        if fcost.get("meanSeconds") and fcost.get("runs"):
            cost["timesDocking"] = round(per_run / fcost["meanSeconds"], 1)
            cost["wholeScreenHours"] = round(
                fcost["runs"] * per_run / 3600)
            cost["screenGpuHours"] = fcost.get("gpuHours")

        paths.ensure(OUT.parent)
        OUT.write_text(json.dumps(
            {"threshold": threshold, "copies": copies, "summary": summary,
             "screenedCopies": len(main), "checkCopies": len(extra),
             "posesScored": sum(c["nPoses"] for c in main),
             "totalPosesScored": len(secs), "cost": cost},
            indent=2) + "\n", encoding="utf-8")

        with (paths.TABLES / "validation_scoring_compare.csv").open(
                "w", newline="", encoding="utf-8") as fh:
            w = csv.writer(fh)
            w.writerow(["entry", "copy", "region", "screened", "drug",
                        "best_available_rmsd_A", "scorer", "chosen_rmsd_A",
                        "rank_of_best_pose", "within_threshold"])
            for c in copies:
                for name, b in c["by"].items():
                    w.writerow([c["entry"], c["copy"], c["region"],
                                c["screened"], c["drug"], c["bestAvailable"],
                                name, b["chosenRmsd"], b["rankOfBest"],
                                b["ok"]])

        run.say(f"\n{'copy':<12}{'drug':<22}{'best':>6}"
                f"{'vina':>18}{'cnn':>18}{'mm-gbsa':>18}")
        for c in main + extra:
            if c is extra[0] if extra else False:
                run.say("\n  not screened, shown as a consistency check only:")
            b = c["by"]
            run.say(f"{c['entry'] + ' ' + c['copy']:<12}{c['drug'][:20]:<22}"
                    f"{c['bestAvailable']:6.2f}"
                    + "".join(
                        f"{b[n]['chosenRmsd']:10.2f} (#{b[n]['rankOfBest']})"
                        for n in ("vina", "cnn", "mmgbsa")))

        run.say("")
        for name in ("vina", "cnn", "mmgbsa"):
            s = summary[name]
            run.say(f"  {name:<8s} within {threshold} A: "
                    f"{s['withinThreshold']}/{s['copies']}   "
                    f"best pose ranked first: {s['firstTry']}/{s['copies']}   "
                    f"mean chosen RMSD {s['meanChosenRmsd']:.2f} A")

        run.say(f"\n  {cost['meanSecondsPerPose']:.0f}s per pose CPU  ->  "
                f"{cost['secondsPerRun']:.0f}s per docking run "
                f"({cost['posesPerRun']} poses)")
        if "timesDocking" in cost:
            run.say(f"  {cost['timesDocking']:.0f}x the measured docking cost "
                    f"per run: {cost['wholeScreenHours']:,} h over the whole "
                    f"screen against {cost['screenGpuHours']} GPU-hours")
        run.say(f"  on a shortlist of {cost['shortlistSize']}: "
                f"{cost['shortlistHours']:.0f} h")

        run.count("poses rescored in screened regions",
                  sum(c["nPoses"] for c in main))
        run.count("copies in screened regions", len(main))
        run.count("copies shown only as a check", len(extra))
        run.say(f"\nwritten  {OUT}")
        run.say(f"         {paths.TABLES / 'validation_scoring_compare.csv'}")


if __name__ == "__main__":
    main()
