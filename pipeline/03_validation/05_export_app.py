"""Stage 03, step 5: export the redocking results for the viewer.

Same contract as the other stages: this writes its own view data into
``app/public/data/validation/`` and registers itself in the manifest, so
adding a stage to the viewer never means touching another stage's code.

Nothing here computes a result. It reshapes what 03_redock.py measured, plus
the coordinates themselves, into what a browser can load.

**Every pose is exported, not only the top one.** The ivosidenib failure is
only legible as a distribution: all nine poses are wrong, and they are scored
as confidently as the four that are right. A view showing the best pose per
copy would hide exactly the thing worth seeing.

Usage::

    uv run python pipeline/03_validation/05_export_app.py
"""

from __future__ import annotations

import csv
import json
import re
import shutil
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "src"))

from tfm import paths  # noqa: E402
from tfm.plausibility import GROUPS, SCREENABLE  # noqa: E402
from tfm.run import Run, fail  # noqa: E402

STAGE = "03_validation"
SLUG = "validation"
OUT = paths.APP_DATA / SLUG
WORK = paths.INTERIM / "docking" / "validation"
RECEPTORS = paths.INTERIM / "docking" / "receptors"


def read_csv(path: Path) -> list[dict]:
    if not path.exists():
        return []
    with path.open("r", encoding="utf-8") as fh:
        return list(csv.DictReader(fh))


def poses_from(path: Path) -> list[dict]:
    """Per-pose rank, RMSD and scores, read from the SD tags."""
    if not path.exists():
        return []
    from rdkit import Chem
    out = []
    for mol in Chem.SDMolSupplier(str(path), removeHs=False, sanitize=False):
        if mol is None:
            continue
        rec = {}
        for tag in ("rank", "rmsd_A", "vina_kcal_per_mol",
                    "cnn_score", "cnn_affinity"):
            if mol.HasProp(tag):
                try:
                    rec[tag] = float(mol.GetProp(tag))
                except ValueError:
                    pass
        if rec:
            out.append(rec)
    return sorted(out, key=lambda r: r.get("rank", 0))


def update_manifest(entry: dict) -> None:
    paths.ensure(paths.APP_DATA)
    p = paths.APP_DATA / "manifest.json"
    manifest = {"stages": []}
    if p.exists():
        try:
            manifest = json.loads(p.read_text(encoding="utf-8"))
        except json.JSONDecodeError:
            pass
    stages = [s for s in manifest.get("stages", []) if s.get("slug") != SLUG]
    stages.append(entry)
    stages.sort(key=lambda s: s.get("order", 99))
    p.write_text(json.dumps({"stages": stages}, indent=2) + "\n", encoding="utf-8")


def main() -> None:
    with Run(STAGE, "05_export_app", config="docking") as run:
        cfg = run.config
        threshold = cfg["validation"]["redock_rmsd_threshold_A"]

        n_records = 0
        geom = paths.TABLES / "library_geometry.csv"
        if geom.exists():
            with geom.open(encoding="utf-8") as fh:
                n_records = sum(1 for _ in csv.DictReader(fh))

        rows = read_csv(paths.TABLES / "validation_redock.csv")
        if not rows:
            fail("no validation_redock.csv. Run 03_redock.py first.")

        # Only what this step owns is removed. An earlier version cleared the
        # whole folder, which deleted regions.json written by 08_region_
        # evidence.py and left the viewer reading an object without the field
        # it needed. A step must not destroy another step's output.
        if (OUT / "sdf").exists():
            shutil.rmtree(OUT / "sdf")
        paths.ensure(OUT / "sdf")

        # Pose plausibility, keyed by (entry, copy, variant, rank). Absent if
        # 09_posebusters.py has not run, and the viewer says so rather than
        # implying every pose passed.
        pb_rows = read_csv(paths.TABLES / "validation_posebusters.csv")
        pb = {(x["entry"].lower(), x["copy"], x["variant"], int(x["rank"])): x
              for x in pb_rows}

        screenable_keys = {k for g in SCREENABLE for k in GROUPS[g]}

        def pb_for(entry, copy, variant, rank):
            x = pb.get((entry, copy, variant, rank))
            if not x:
                return None
            fails = [k for k in screenable_keys if x.get(k) == "False"]
            return {"valid": x["pb_valid"] == "True", "failed": sorted(fails)}

        # Measured seconds per job, so the cost of a setting is read from the
        # run that produced it rather than inferred from the setting's name.
        secs = {}
        tp = WORK / "timings.json"
        if tp.exists():
            for t in json.loads(tp.read_text(encoding="utf-8")):
                if t.get("mode", "dock") == "dock" and t.get("ok", True):
                    secs[t.get("job", "")] = t["seconds"]

        results = []
        for r in rows:
            entry, copy = r["entry"].lower(), r["copy"]
            stem = f"{entry}_{copy}"
            files = {}
            for kind, name in (("crystal", f"{stem}_crystal.sdf"),
                               ("input", f"{stem}_input.sdf"),
                               ("poses", f"{stem}_poses_deposited.sdf")):
                src = WORK / name
                if src.exists():
                    shutil.copy(src, OUT / "sdf" / name)
                    files[kind] = f"sdf/{name}"

            # Any rerun at a different exhaustiveness, so the viewer can show
            # whether more sampling fixed what failed.
            reruns = []
            for extra in sorted(WORK.glob(f"{stem}_*_poses_deposited.sdf")):
                # Any run at a setting other than the config's. The tag is
                # whatever 03_redock.py put between the copy label and
                # '_poses', so this picks up exhaustiveness variants, CNN
                # variants and combinations without knowing about them.
                tag = extra.name[len(stem) + 1:-len("_poses_deposited.sdf")]
                if not tag:
                    continue
                shutil.copy(extra, OUT / "sdf" / extra.name)
                table = read_csv(paths.TABLES / f"validation_redock_{tag}.csv")
                match = next((t for t in table
                              if t["entry"].lower() == entry and t["copy"] == copy),
                             None)
                exh_m = re.search(r"exh(\d+)", tag)
                cnn_m = re.search(r"cnn(\w+)", tag)
                reg_m = re.search(r"region([A-Za-z0-9]+)", tag)
                parts = []
                if reg_m:
                    parts.append(f"region {reg_m.group(1)}")
                if exh_m or not (reg_m or cnn_m):
                    parts.append(
                        f"exh {exh_m.group(1) if exh_m else cfg['scoring']['exhaustiveness']}"
                    )
                if cnn_m:
                    parts.append(f"cnn {cnn_m.group(1)}")
                reruns.append({
                    "tag": tag,
                    "label": " · ".join(parts),
                    "exhaustiveness": int(exh_m.group(1)) if exh_m
                        else cfg["scoring"]["exhaustiveness"],
                    "cnn": cnn_m.group(1) if cnn_m else cfg["scoring"]["cnn"],
                    "poses": f"sdf/{extra.name}",
                    "topPoseRmsd": float(match["top_pose_rmsd_A"]) if match else None,
                    "bestRmsd": float(match["best_rmsd_A"]) if match else None,
                    "firstRank": (int(match["first_rank_under_threshold"])
                                  if match and match["first_rank_under_threshold"]
                                  else None),
                    "allPoses": poses_from(extra),
                    "poseBusters": [pb_for(entry, copy, tag, i + 1)
                                    for i in range(len(poses_from(extra)))],
                    "seconds": secs.get(f"{stem}_{tag}_poses.sdf"),
                })

            results.append({
                "entry": r["entry"], "copy": copy, "region": r["region"],
                "ligand": r["ligand"], "drug": r["drug"],
                "inputShapeRmsd": float(r["input_shape_rmsd_A"]),
                "topPoseRmsd": float(r["top_pose_rmsd_A"]),
                "bestRmsd": float(r["best_rmsd_A"]),
                "firstRank": (int(r["first_rank_under_threshold"])
                              if r["first_rank_under_threshold"] else None),
                "vina": float(r["vina_kcal_per_mol"]) if r["vina_kcal_per_mol"] else None,
                "cnnScore": float(r["cnn_score"]) if r["cnn_score"] else None,
                "cnnAffinity": float(r["cnn_affinity"]) if r["cnn_affinity"] else None,
                "nPoses": int(r["n_poses"]),
                "passed": r["passed"] in ("True", "true", "1"),
                "files": files,
                "allPoses": poses_from(WORK / f"{stem}_poses_deposited.sdf"),
                "poseBusters": [
                    pb_for(entry, copy, "base", i + 1) for i in
                    range(len(poses_from(WORK / f"{stem}_poses_deposited.sdf")))],
                "seconds": secs.get(f"{stem}_poses.sdf"),
                "reruns": reruns,
            })

        # Timings. Three things are separated here that a mean over the file
        # would silently mix, each of which would misstate the screen's cost.
        #
        # **score_only runs do no search.** Their seconds measure a CNN pass
        # over poses already found, so they are not a docking cost at all.
        #
        # **The reference ligands are not typical of the library.** They are
        # 25 to 41 heavy atoms and they genuinely bind; the library's median
        # longest dimension is 11.48 A and most of it does not. They cost
        # three to seven times as much per run. The screen docks library
        # compounds, so the rate quoted for the screen is measured on library
        # compounds and the reference runs are reported separately.
        #
        # **Exhaustiveness is taken from the job filename**, because a single
        # rerun at a higher setting is not the rate for the screen and
        # averaging the two states a cost measured at neither.
        entries = {r["entry"].lower() for r in results}

        def is_reference(job: str) -> bool:
            """A redock of a deposited ligand, as opposed to a library run."""
            return any(job.lower().startswith(f"{e}_") for e in entries)

        timings_by_exh: dict[str, list] = {}
        reference_timings: list = []
        tpath = WORK / "timings.json"
        if tpath.exists():
            default_exh = str(cfg["scoring"]["exhaustiveness"])
            for t in json.loads(tpath.read_text(encoding="utf-8")):
                if t.get("mode", "dock") != "dock" or not t.get("ok", True):
                    continue
                job = t.get("job", "")
                m = re.search(r"_exh(\d+)_", job)
                exh = m.group(1) if m else default_exh
                if is_reference(job):
                    reference_timings.append({**t, "exhaustiveness": int(exh)})
                else:
                    timings_by_exh.setdefault(exh, []).append(t)

        # Placement-filtered run count for the screen, computed directly from
        # library_geometry.csv and regions.json so it matches Stage 04.
        screen_regions = run.config.get("screen", {}).get("regions", [])
        reg_path = paths.INTERIM / "receptors" / "regions.json"
        placement_runs = len(screen_regions) * n_records
        if geom.exists() and reg_path.exists():
            dims = [float(g["longest_dimension_A"])
                    for g in read_csv(geom) if g.get("longest_dimension_A")]
            reg_map = {(r["entry"].lower(), r["region"]): r
                       for r in json.loads(reg_path.read_text(encoding="utf-8"))["regions"]}
            if dims and reg_map:
                placement_runs = sum(
                    sum(1 for d in dims
                        if d <= float(reg_map[(sc["entry"].lower(), sc["region"])].get("side")
                                      or min(reg_map[(sc["entry"].lower(), sc["region"])]["sides"])))
                    for sc in screen_regions
                    if (sc["entry"].lower(), sc["region"]) in reg_map
                )

        # In regionM, 6IO0 B506 and 6U4J B504 reproduce the symmetric A copy
        # within 0.63 A; their >13 A RMSD is only against their own B label.
        # Exclude symmetric-copy regionM hits when counting genuinely wrong
        # top-ranked poses that passed PoseBusters.
        sym_regionM_ok = {
            (r["entry"].lower(), r["copy"])
            for r in read_csv(paths.TABLES / "validation_redock_regionM.csv")
            if float(r["top_pose_rmsd_A"]) > threshold
            and r["entry"].lower() in ("6io0", "6u4j")
        }

        def is_wrong_top_valid(x: dict) -> bool:
            if not (int(x["rank"]) == 1 and x["pb_valid"] == "True"
                    and x["rmsd_within_threshold"] == "False"):
                return False
            if (x["variant"] == "regionM"
                    and (x["entry"].lower(), x["copy"]) in sym_regionM_ok):
                return False
            return True

        # Separate placeable region-A timings from M and non-placeable runs.
        comp_rows = read_csv(paths.TABLES / "validation_region_comparison.csv")
        placeable_ids = {r["library_id"] for r in comp_rows
                         if r.get("placeable_in_A", "True") == "True"}

        def summarise_timings(v: list[dict]) -> dict:
            placeable_a = [
                x["seconds"] for x in v
                if x.get("job", "").endswith("_A_poses.sdf")
                and x["job"][:-len("_A_poses.sdf")] in placeable_ids
            ]
            return {
                "runs": len(v),
                "meanSeconds": round(sum(x["seconds"] for x in v) / len(v), 1),
                "meanSecondsPlaceableA": (
                    round(sum(placeable_a) / len(placeable_a), 1)
                    if placeable_a else None
                ),
                "placeableARuns": len(placeable_a),
                "jobs": v,
            }

        payload = {
            "threshold": threshold,
            "settings": {
                "exhaustiveness": cfg["scoring"]["exhaustiveness"],
                "numModes": cfg["scoring"]["num_modes"],
                "cnn": cfg["scoring"]["cnn"],
                "ph": cfg["receptor"]["protonation"]["ph"],
                "watersKept": cfg["receptor"]["waters"]["keep"],
                "cofactorKept": cfg["receptor"]["cofactor"]["keep"],
            },
            "results": results,
            "timingsByExhaustiveness": {
                k: summarise_timings(v)
                for k, v in timings_by_exh.items() if v
            },
            # The deposited-ligand redocks, kept apart from the rate above:
            # they are what the settings comparison is measured on, and they
            # are the wrong basis for a per-compound screen cost.
            "referenceTimings": reference_timings,
            # What plausibility adds over RMSD, as a headline the viewer can
            # state rather than leaving the reader to count rows.
            "poseBusters": {
                "checked": len(pb_rows),
                "valid": sum(1 for x in pb_rows if x["pb_valid"] == "True"),
                "topRanked": sum(1 for x in pb_rows if int(x["rank"]) == 1),
                "topRankedValid": sum(1 for x in pb_rows if int(x["rank"]) == 1
                                      and x["pb_valid"] == "True"),
                # The one that matters: a pose ranked first, genuinely wrong
                # by RMSD (excluding symmetric-copy matches in regionM), and
                # physically unobjectionable.
                "topWrongButValid": sum(1 for x in pb_rows if is_wrong_top_valid(x)),
                "topWrongButValidBase": sum(
                    1 for x in pb_rows
                    if x["variant"] == "base" and is_wrong_top_valid(x)),
                "worstRankInvalid": (
                    min((int(x["rank"]) for x in pb_rows
                         if x["pb_valid"] == "False"), default=None)),
            } if pb_rows else None,
            "libraryScores": sorted(
                float(x["vina_A"]) for x in comp_rows if x.get("vina_A")) or None,
            "screenRegions": screen_regions,
            "siteRegionRuns": placement_runs,
            "crossDocking": [
                {
                    "pair": r["pair"],
                    "drug": r["drug"],
                    "ligand": r["ligand"],
                    "sourceEntry": r["source_entry"],
                    "sourceCopy": r["source_copy"],
                    "targetEntry": r["target_entry"],
                    "targetRegion": r["target_region"],
                    "pocketCaRmsd": float(r["pocket_ca_rmsd_A"]),
                    "topRmsdGlobal": float(r["top_pose_rmsd_A"]),
                    "bestRmsdGlobal": float(r["best_rmsd_A"]),
                    "topRmsdLocal": float(r["top_pose_rmsd_local_A"]),
                    "bestRmsdLocal": float(r["best_rmsd_local_A"]),
                    "firstGoodGlobal": int(r["first_rank_under_threshold"]) if r.get("first_rank_under_threshold") else None,
                    "firstGoodLocal": int(r["first_rank_under_threshold_local"]) if r.get("first_rank_under_threshold_local") else None,
                    "vina": float(r["vina_kcal_per_mol"]) if r.get("vina_kcal_per_mol") else None,
                    "cnnScore": float(r["cnn_score"]) if r.get("cnn_score") else None,
                    "cnnAffinity": float(r["cnn_affinity"]) if r.get("cnn_affinity") else None,
                    "nPoses": int(r["n_poses"]),
                    "passed": r["passed"] == "True",
                }
                for r in read_csv(paths.TABLES / "validation_crossdock.csv")
            ] or None,
        }
        (OUT / "validation.json").write_text(
            json.dumps(payload, indent=2) + "\n", encoding="utf-8")

        passed = sum(1 for r in results if r["passed"])
        update_manifest({
            "slug": SLUG, "order": 3, "title": "Validation",
            "subtitle": "Redocking the deposited ligands",
            "stage": STAGE, "chapter": "3.4", "ready": True,
        })
        run.count("copies exported", len(results))
        run.count(f"reproduced within {threshold} A", passed)
        run.say(f"\nwritten  {OUT / 'validation.json'}")
        run.say(f"         {OUT / 'sdf'}/")


if __name__ == "__main__":
    main()
