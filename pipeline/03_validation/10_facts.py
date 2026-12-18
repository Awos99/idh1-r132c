"""Stage 03, step 10: every number the viewer asserts in prose, computed here.

A figure typed into a sentence is a figure that stops being true silently. The
viewer's prose was full of them: "0.78 to 1.07 A", "3 of 20 compounds", "about
133 GPU-hours". Each was correct when written and none of them would change if
the pipeline were rerun with different data, because they are not connected to
it.

This computes them from the tables and writes one file the viewer reads, so
the text and the measurement cannot drift apart. Nothing is defined here that
a table does not already contain, except two measurements that were made ad
hoc while writing and had no home:

* **what ivosidenib's wrong pose actually touches**, which is the evidence for
  saying the screen would find it despite the 4.15 A error;
* **how much of the library each transplanted axis region excludes**, which is
  the reason those regions are not screened.

Usage::

    uv run python pipeline/03_validation/10_facts.py
"""

from __future__ import annotations

import csv
import json
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "src"))

import numpy as np  # noqa: E402
from rdkit import Chem, RDLogger  # noqa: E402

from tfm import paths  # noqa: E402
from tfm.run import Run, fail, load_config  # noqa: E402
from tfm.structure import read_cif_atoms  # noqa: E402

STAGE = "03_validation"
OUT = paths.APP_DATA / "facts.json"


def read(name: str) -> list[dict]:
    p = paths.TABLES / name
    if not p.exists():
        return []
    with p.open(encoding="utf-8") as fh:
        return list(csv.DictReader(fh))


def rng(vals) -> dict:
    vals = [v for v in vals if v is not None]
    return {"min": round(min(vals), 2), "max": round(max(vals), 2)} if vals else None


def main() -> None:
    RDLogger.DisableLog("rdApp.*")

    with Run(STAGE, "10_facts", config="docking") as run:
        cfg = run.config
        f: dict = {}

        # ---- regions -------------------------------------------------
        regions = json.loads(
            (paths.INTERIM / "receptors" / "regions.json").read_text(
                encoding="utf-8"))["regions"]
        screen = cfg.get("screen", {}).get("regions", [])
        f["regions"] = {
            "built": len(regions),
            "screened": len(screen),
            "entries": len({r["entry"] for r in regions}),
            "list": [f'{s["entry"].upper()} {s["region"]}' for s in screen],
        }

        # ---- library -------------------------------------------------
        lib = json.loads((paths.APP_DATA / "library" / "summary.json")
                         .read_text(encoding="utf-8")) \
            if (paths.APP_DATA / "library" / "summary.json").exists() else {}
        attrition = read("library_attrition.csv")
        lib_std_cfg = load_config("library")["standardisation"]
        f["library"] = {
            "records": lib.get("records"),
            "with3d": lib.get("with3d"),
            "substances": lib.get("substances"),
            "raw": int(attrition[0]["remaining"]) if attrition else None,
            "excludedSubstances": len(lib.get("excludedSubstances") or []),
            "stereoCapped": len(lib.get("stereoCapped") or []),
            "stereoCap": lib_std_cfg.get("stereochemistry", {}).get("max_isomers"),
        }

        # ---- protonation, with its source ----------------------------
        # The viewer states a pH and names a paper. Both come from here, so
        # the citation in the interface is the citation the run used.
        lcfg = lib_std_cfg["protonation"]
        f["protonation"] = {
            "ph": lcfg["ph"],
            "window": lcfg["ph_window"],
            "tool": cfg["receptor"]["protonation"]["tool"],
            "method": cfg["receptor"]["protonation"]["method"],
            "reference": lcfg.get("ph_reference"),
        }

        # ---- the A-vs-B evidence -------------------------------------
        ev = json.loads((paths.APP_DATA / "validation" / "regions.json")
                        .read_text(encoding="utf-8"))
        f["pocket"] = {
            "within": rng(x["pocket"] for x in ev["within"]),
            "across": rng(x["pocket"] for x in ev["across"]),
            "residues": ev["pocketResidues"],
        }

        # ---- redocking -----------------------------------------------
        rows = read("validation_redock.csv")
        if not rows:
            fail("no validation_redock.csv")
        thr = cfg["validation"]["redock_rmsd_threshold_A"]
        ok = [r for r in rows if float(r["top_pose_rmsd_A"]) <= thr]
        drugs = {r["drug"] for r in rows}
        drugs_ok = {d for d in drugs
                    if all(float(r["top_pose_rmsd_A"]) <= thr
                           for r in rows if r["drug"] == d)}
        f["redock"] = {
            "copies": len(rows), "copiesOk": len(ok),
            "drugs": len(drugs), "drugsOk": len(drugs_ok),
            "drugsOkNames": sorted(drugs_ok),
            "drugsBadNames": sorted(drugs - drugs_ok),
            "accuracy": rng(float(r["top_pose_rmsd_A"]) for r in ok),
            "threshold": thr,
        }

        # ---- the A versus M comparison -------------------------------
        comp = read("validation_region_comparison.csv")
        acc = cfg["region_comparison"]["accept"]
        same = [c for c in comp if c["same_pose"] == "True"]
        f["merged"] = {
            "compounds": len(comp), "agreed": len(same),
            "threshold": acc["fraction_within_pose_rmsd"],
        }

        # ---- how many docking runs the screen is, actually -----------
        # Not regions x records. A compound longer than a region's side
        # cannot be placed in it, so it is not run there (screen.placement in
        # config/docking.yaml). The screen is the sum over regions of the
        # compounds each one can hold, and that is a smaller number than the
        # product by about six per cent.
        geom = read("library_geometry.csv")
        dims = [float(g["longest_dimension_A"]) for g in geom
                if g.get("longest_dimension_A")]
        reg_by = {(r["entry"].lower(), r["region"]): r for r in regions}
        placement, exact_sides, runs = [], [], 0
        for sc in screen:
            reg = reg_by.get((sc["entry"].lower(), sc["region"]))
            if not reg or not dims:
                continue
            side = float(reg["side"]) if reg.get("side") else min(reg["sides"])
            exact_sides.append(side)
            fits = sum(1 for d in dims if d <= side)
            runs += fits
            placement.append({
                "entry": sc["entry"].upper(), "region": sc["region"],
                "side": round(side, 2), "placeable": fits,
                "excluded": len(dims) - fits,
                "excludedPct": round((len(dims) - fits) / len(dims) * 100, 1),
            })
        # A compound placed in no region at all is not screened by this
        # design, and that is a coverage statement the study report has to make.
        smallest = min(exact_sides, default=None)
        largest = max(exact_sides, default=None)
        f["placement"] = {
            "regions": placement,
            "records": len(dims),
            "runs": runs,
            "runsIfUnfiltered": len(dims) * len(screen),
            "inEveryRegion": sum(1 for d in dims if smallest is not None and d <= smallest),
            "inNoRegion": sum(1 for d in dims if largest is not None and d > largest),
        }

        # ---- cost ----------------------------------------------------
        val = json.loads((paths.APP_DATA / "validation" / "validation.json")
                         .read_text(encoding="utf-8"))
        t = (val.get("timingsByExhaustiveness") or {}).get(
            str(cfg["scoring"]["exhaustiveness"]))
        # The run count comes from the placement rule, not from
        # regions x records, so the GPU-hours quoted are for the screen that
        # is actually run.
        runs = f["placement"]["runs"] or val.get("siteRegionRuns")
        progress_rows = read("screen_progress.csv")
        measured_hours = (
            round(sum(float(r["hours_measured"]) for r in progress_rows
                      if r.get("hours_measured")), 2)
            if progress_rows else None
        )
        f["cost"] = {
            "runs": runs,
            "runsIfAllRegions": (f["placement"]["runsIfUnfiltered"]
                                 // len(screen) * len(regions)
                                 if screen else None),
            "meanSeconds": t["meanSeconds"] if t else None,
            "meanSecondsPlaceableA": t.get("meanSecondsPlaceableA") if t else None,
            "gpuHours": (round(runs * t["meanSeconds"] / 3600)
                         if runs and t else None),
            "measuredGpuHours": measured_hours,
        }

        # ---- what the screen produced --------------------------------
        # Stage 04's own outputs, read here rather than in the viewer for the
        # same reason as everything else in this file: the map's prose must
        # not carry a number that no run computed. Absent until stage 04 has
        # been run, and the map prints an ellipsis rather than a wrong figure.
        f["screen"] = None
        ranking = paths.TABLES / "screen_ranking.csv"
        site_rule = read("screen_site_rule.csv")
        if ranking.exists():
            with ranking.open(encoding="utf-8") as fh:
                n_sub = sum(1 for _ in csv.DictReader(fh))
            # site_rank is the rank within the whole POOL that cleared the
            # site rule and the floor (334 of them), not membership of the
            # top 100. Taking every row with a rank reported 334 as the
            # shortlist and all 50 flagged compounds as flagged-in-top, both
            # wrong. The cut comes from config, not from a constant here.
            keep = int((load_config("docking").get("shortlist")
                        or {}).get("size", 100))
            shortlisted = [r for r in site_rule
                           if r.get("site_rank")
                           and int(r["site_rank"]) <= keep]
            f["screen"] = {
                "substances": n_sub,
                "checked": len(site_rule) or None,
                "shortlist": len(shortlisted) or None,
                "flaggedInTop": sum(1 for r in shortlisted
                                    if r.get("site_verdict") == "flagged") or None,
                "flaggedTotal": sum(1 for r in site_rule
                                    if r.get("site_verdict") == "flagged") or None,
            }

        # ---- what ivosidenib's wrong pose touches --------------------
        # Quoted in the viewer as the reason a 4.15 A error would still have
        # been found by the screen. Measured rather than asserted.
        sdf = paths.APP_DATA / "validation" / "sdf"
        bad = f["redock"]["drugsBadNames"]
        f["wrongPose"] = None
        if bad:
            r = next(x for x in rows if x["drug"] == bad[0])
            stem = f'{r["entry"].lower()}_{r["copy"]}'
            cry = Chem.MolFromMolFile(str(sdf / f"{stem}_crystal.sdf"),
                                      removeHs=False, sanitize=False)
            poses = [m for m in Chem.SDMolSupplier(
                str(sdf / f"{stem}_poses_deposited.sdf"),
                removeHs=False, sanitize=False) if m]
            if cry is not None and poses:
                def heavy_xyz(mol):
                    conf = mol.GetConformer()
                    return np.array([
                        list(conf.GetAtomPosition(a.GetIdx()))
                        for a in mol.GetAtoms() if a.GetAtomicNum() > 1
                    ], float)

                c = heavy_xyz(cry)
                p = heavy_xyz(poses[0])
                atoms = [a for a in read_cif_atoms(
                    paths.RAW / "pdb" / f'{r["entry"].lower()}.cif')
                    if a.group == "ATOM" and a.element != "H"]
                xyz = np.array([[a.x, a.y, a.z] for a in atoms])
                rcfg = load_config("receptors")
                cut = float((rcfg.get("allosteric_site") or {}).get(
                    "contact_cutoff_A", 4.5))

                def shell(pos):
                    d = np.linalg.norm(xyz[:, None, :] - pos[None, :, :],
                                       axis=2).min(1)
                    return {(atoms[i].chain, atoms[i].resseq, atoms[i].resname)
                            for i in np.where(d <= cut)[0]}

                sc, sp = shell(c), shell(p)
                f["wrongPose"] = {
                    "drug": r["drug"],
                    "rmsd": round(float(r["top_pose_rmsd_A"]), 2),
                    "centroidOffset": round(
                        float(np.linalg.norm(p.mean(0) - c.mean(0))), 2),
                    "crystalContacts": len(sc),
                    "sharedContacts": len(sc & sp),
                    "anchors": sorted({f"{x[2]}{x[1]}" for x in sp
                                       if x[2] in ("TRP", "ARG", "TYR")}),
                }

        # ---- what the unused axis regions would exclude --------------
        # The reason 6IO0 X and 6U4J X are not screened: a transplanted centre
        # shrinks the box until a large part of the library cannot be placed.
        dims = sorted(dims)
        f["axisRegions"] = []
        for reg in regions:
            if reg["region"] != "X":
                continue
            side = reg.get("side") or min(reg.get("sides", [0]))
            excl = sum(1 for d in dims if d > side) / len(dims) if dims else None
            f["axisRegions"].append({
                "entry": reg["entry"].upper(),
                "side": round(float(side), 2),
                "native": reg.get("provenance") == "native",
                "excludedPct": round(excl * 100, 1) if excl is not None else None,
            })

        paths.ensure(OUT.parent)
        # MERGE, never clobber. This step owns the keys it computes and no
        # others. Stage 05's export writes its own `safety` key into the same
        # file, because the figure a stage asserts should be computed by that
        # stage; a wholesale rewrite here would delete it on the next run of
        # this one, silently and only for whoever reloaded the viewer next.
        existing: dict = {}
        if OUT.exists():
            try:
                existing = json.loads(OUT.read_text(encoding="utf-8"))
            except json.JSONDecodeError:
                existing = {}
        if not isinstance(existing, dict):
            existing = {}
        existing.update(f)
        OUT.write_text(json.dumps(existing, indent=2) + "\n", encoding="utf-8")

        run.count("regions built", f["regions"]["built"])
        run.count("regions screened", f["regions"]["screened"])
        run.count("library records with 3D", f["library"]["with3d"] or 0)
        run.count("copies reproduced", f["redock"]["copiesOk"])
        run.say("")
        run.say(f"  pocket, within a dimer   {f['pocket']['within']['min']}"
                f" to {f['pocket']['within']['max']} A")
        run.say(f"  pocket, across structures {f['pocket']['across']['min']}"
                f" to {f['pocket']['across']['max']} A")
        if f["wrongPose"]:
            w = f["wrongPose"]
            run.say(f"  {w['drug']}'s wrong pose: centroid {w['centroidOffset']} A, "
                    f"{w['sharedContacts']} of {w['crystalContacts']} contacts kept")
        run.say("")
        for p_ in f["placement"]["regions"]:
            run.say(f"  {p_['entry']} {p_['region']}  side {p_['side']:5.2f} A  "
                    f"{p_['placeable']:>5,} placeable, {p_['excluded']:>4} too "
                    f"long ({p_['excludedPct']}%)")
        pl = f["placement"]
        run.say(f"\n  docking runs in the screen      {pl['runs']:>7,}")
        run.say(f"  if every record went everywhere {pl['runsIfUnfiltered']:>7,}"
                f"   ({pl['runsIfUnfiltered'] - pl['runs']:,} avoided)")
        run.say(f"  records placeable in all three  {pl['inEveryRegion']:>7,}")
        run.say(f"  records placeable in none       {pl['inNoRegion']:>7,}")
        run.say("")
        for a in f["axisRegions"]:
            run.say(f"  axis region {a['entry']} X  side {a['side']} A  "
                    f"excludes {a['excludedPct']}% of the library"
                    + ("  (native)" if a["native"] else ""))
        run.say(f"\nwritten  {OUT}")


if __name__ == "__main__":
    main()
