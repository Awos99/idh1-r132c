"""Stage 04, step 7: keep only poses that are physically possible.

The ranking in step 6 is built on a score, and a score is not a geometry
checker. A pose can carry a bond length no chemistry allows, or push a ligand
atom through a side chain, and still be rated highly: the CNN was trained to
recognise binding poses, not to audit them. Stage 03 measured exactly this on
poses whose answer was known, which is what licenses applying it here, where
no answer exists.

**The rule, and why it is this rule.** A compound's score is the best score
among its poses that PASS. Not "drop the compound if its top pose fails", and
not "keep the top pose anyway and note the failure". A compound that docks
badly in its best pose but plausibly in its third is still a candidate, on the
strength of the third; its score falls to that pose's score, which is the
honest price. A compound with no valid pose anywhere has nothing to rank and
leaves the list.

**Why the search is in rounds.** Every candidate's best pose is checked first,
in one batch per receptor; only the compounds that failed go on to their
second pose, and so on. This stops as soon as a compound has a valid pose,
which is all that is needed to rank it, and it still batches, which matters
because PoseBusters parses the receptor once per call and the receptor is an
800-residue dimer.

**Why more than 100 compounds are checked.** The question is not "are the top
100 valid" but "which 100 are the top once invalid poses are removed". A
compound at rank 250 rises if enough above it fall, so the check runs deep
enough that the hundredth survivor cannot be displaced by anything below the
cut. The depth used and the margin it leaves are reported, not assumed.

Usage::

    uv run python pipeline/04_screening/07_plausible.py
    uv run python pipeline/04_screening/07_plausible.py --depth 400 --workers 8
"""

from __future__ import annotations

import argparse
import csv
import json
import sys
import tempfile
import time
from collections import defaultdict
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "src"))

from tfm import paths  # noqa: E402
from tfm.plausibility import SCREENABLE, failed_checks, group_result, verdict  # noqa: E402
from tfm.run import Run, fail  # noqa: E402

STAGE = "04_screening"
WORK = paths.INTERIM / "docking" / "screen"
POSES = WORK / "poses"
RECEPTORS = paths.INTERIM / "docking" / "receptors"
SCORES = {"consensus_cs_cv": +1, "cnn_vs": +1, "cnn_score": +1, "cnn_affinity": +1, "vina_kcal": -1}


TEMPLATES = paths.PROCESSED / "library" / "library_3d.sdf"
_TMPL_CACHE: dict = {}


def _template(library_id: str):
    """The library's own molecule for a record, sanitised, heavy atoms only.

    Loaded once per worker process and cached. The file is scanned without
    sanitising so that one bad record cannot stop the others being found.
    """
    from rdkit import Chem
    if not _TMPL_CACHE:
        for mol in Chem.SDMolSupplier(str(TEMPLATES), removeHs=False,
                                      sanitize=False):
            if mol is None:
                continue
            try:
                Chem.SanitizeMol(mol)
                _TMPL_CACHE[mol.GetProp("_Name")] = Chem.RemoveHs(mol)
            except Exception:
                continue
    return _TMPL_CACHE.get(library_id)


def _read_pose(src, rank: int, library_id: str):
    """One pose, repaired from the library template if it will not sanitise.

    **Why this is needed, and why it is not cheating.** gnina writes its
    output through OpenBabel, which does not round-trip every bond order.
    The tetrazolate anion in losartan and candesartan comes back as N with a
    formal charge of -1 AND a double bond, a valence of 3 that RDKit
    correctly refuses. The POSE is fine: the atoms are where the search put
    them. It is the bonding written beside them that is wrong, and the
    correct bonding is already known, because the library built the molecule
    in the first place.

    So the coordinates are kept and the bond orders are taken from the
    library record. Nothing about the geometry is altered, and a pose that
    still will not sanitise afterwards is reported as a failure, not hidden.
    """
    from rdkit import Chem
    from rdkit.Chem import AllChem
    mols = list(Chem.SDMolSupplier(str(src), removeHs=False, sanitize=True))
    if len(mols) >= rank and mols[rank - 1] is not None:
        return mols[rank - 1], False
    raw = list(Chem.SDMolSupplier(str(src), removeHs=False, sanitize=False))
    if len(raw) < rank or raw[rank - 1] is None:
        return None, False
    tmpl = _template(library_id)
    if tmpl is None:
        return None, False
    try:
        fixed = AllChem.AssignBondOrdersFromTemplate(
            tmpl, Chem.RemoveHs(raw[rank - 1], sanitize=False))
        Chem.SanitizeMol(fixed)
        return fixed, True
    except Exception:
        return None, False


def check_batch(task: tuple) -> list[dict]:
    """Check one batch of poses against one receptor, in a worker process.

    Imports happen inside the worker: RDKit and PoseBusters are expensive to
    import and the parent never needs them.
    """
    receptor, items = task
    from rdkit import Chem, RDLogger
    from rdkit.Chem import Descriptors
    RDLogger.DisableLog("rdApp.*")
    from posebusters import PoseBusters

    out: list[dict] = []
    with tempfile.TemporaryDirectory() as tmp:
        tmp = Path(tmp)
        files, keys = [], []
        for key, src, rank, library_id in items:
            mol, repaired = _read_pose(src, rank, library_id)
            if mol is None:
                # A pose that will not sanitise even from its own template is
                # a FAILURE, reported with its cause, never quietly skipped.
                out.append({"key": key, "rank": rank, "valid": False,
                            "failed": ["unreadable_by_rdkit"], "repaired": False,
                            "rotatable": None,
                            "groups": {g: None for g in SCREENABLE}})
                continue
            f = tmp / f"{len(files)}.sdf"
            w = Chem.SDWriter(str(f))
            w.write(mol)
            w.close()
            files.append(f)
            keys.append((key, rank, repaired,
                         Descriptors.NumRotatableBonds(mol)))
        if files:
            # 'dock' is the configuration without the RMSD check, which is the
            # set a compound with no crystal structure can be given.
            df = PoseBusters(config="dock").bust(files, mol_cond=Path(receptor),
                                                 full_report=True)
            for (key, rank, repaired, rot), (_i, series) in zip(keys,
                                                                df.iterrows()):
                res = series.to_dict()
                # The internal-energy check compares the pose's conformer
                # energy with an ensemble of generated conformers, to catch a
                # strained conformation. A molecule with NO rotatable bonds
                # has no conformational freedom to strain, and the ratio is
                # then one near-zero number over another: chloroform returns
                # 0.205 over 1.8e-07, a ratio of 1,112,899, and fails. That is
                # numerical noise, not strain, so the check is recorded for
                # such molecules and excluded from their verdict. It is not
                # excluded for anything with a rotatable bond, where it is
                # exactly the check it was built to be.
                degenerate = (rot == 0 and res.get("internal_energy") is False)
                if degenerate:
                    res = {**res, "internal_energy": None}
                out.append({"key": key, "rank": rank, "valid": verdict(res),
                            "failed": failed_checks(res), "repaired": repaired,
                            "rotatable": rot,
                            "energyCheckDropped": bool(degenerate),
                            "groups": group_result(res)})
    return out


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--depth", type=int, default=400,
                    help="how many ranked substances to check (default 400)")
    ap.add_argument("--keep", type=int, default=100,
                    help="size of the shortlist being established")
    ap.add_argument("--tag", default="",
                    help="read screen_ranking<TAG>.csv and write "
                         "screen_shortlist<TAG>.csv; for sensitivity runs")
    ap.add_argument("--predominant-only", action="store_true",
                    help="restrict the pose pool to records docked in each "
                         "substance's reference (predominant) charge state")
    ap.add_argument("--workers", type=int, default=0,
                    help="processes (default: one per core)")
    args = ap.parse_args()

    with Run(STAGE, "07_plausible", config="docking") as run:
        rank_csv = paths.TABLES / f"screen_ranking{args.tag}.csv"
        if not rank_csv.exists():
            fail(f"no {rank_csv}. Run 06_rank.py first.")
        ranked = list(csv.DictReader(rank_csv.open(encoding="utf-8")))
        primary = (run.config.get("ranking") or {}).get("primary")
        if primary not in SCORES:
            fail("config/docking.yaml has no usable ranking.primary")
        better = SCORES[primary]

        allowed_lids: set[str] | None = None
        if args.predominant_only:
            lib = paths.PROCESSED / "library" / "library_standardised.csv"
            refc = paths.TABLES / "library_reference_charge.csv"
            for f in (lib, refc):
                if not f.exists():
                    fail(f"--predominant-only needs {f}")
            want = {r["parent_chembl_id"]: int(r["reference_charge"])
                    for r in csv.DictReader(refc.open(encoding="utf-8"))}
            allowed_lids = {
                r["library_id"]
                for r in csv.DictReader(lib.open(encoding="utf-8"))
                if r["parent_chembl_id"] in want
                and int(float(r["formal_charge"])) == want[r["parent_chembl_id"]]
            }
            run.say(f"\n  --predominant-only: restricting pose pool to "
                    f"{len(allowed_lids):,} predominant-charge record(s)")

        # Every pose of every run, with its own score, so a compound can fall
        # back from its best pose to its next best WHEREVER that pose is.
        poses: dict[str, list[dict]] = defaultdict(list)
        with (WORK / "scores.csv").open(encoding="utf-8") as fh:
            for p in csv.DictReader(fh):
                if not p[primary]:
                    continue
                if allowed_lids is not None and p["library_id"] not in allowed_lids:
                    continue
                poses[p["library_id"]].append(
                    {"library_id": p["library_id"], "entry": p["entry"],
                     "region": p["region"], "rank": int(p["rank"]),
                     "score": float(p[primary]),
                     **{k: (float(p[k]) if p[k] else None) for k in SCORES}})

        depth = min(args.depth, len(ranked))
        cand = ranked[:depth]
        run.say(f"\nchecking the top {depth:,} of {len(ranked):,} substances, "
                f"to establish a shortlist of {args.keep}")

        # All poses of all forms and regions of each candidate, best first.
        pool: dict[str, list[dict]] = {}
        for c in cand:
            forms = [lid for lid in poses
                     if lid.split("_p")[0] == c["parent_chembl_id"]
                     or lid == c["best_library_id"]]
            allp = [p for lid in set(forms) for p in poses[lid]]
            allp.sort(key=lambda p: -better * p["score"])
            pool[c["parent_chembl_id"]] = allp
        total_poses = sum(len(v) for v in pool.values())
        run.say(f"  {total_poses:,} poses available to them "
                f"({total_poses / max(1, len(pool)):.1f} each on average)")

        workers = args.workers or None
        results: dict[str, dict] = {}
        rejected: dict[str, list[dict]] = defaultdict(list)
        checked = repaired_n = energy_dropped = 0
        t0 = time.time()
        pending = {k: 0 for k in pool}          # index of next pose to try

        round_no = 0
        while pending:
            round_no += 1
            batch: dict[str, list] = defaultdict(list)
            for key, idx in list(pending.items()):
                if key in results or idx >= len(pool[key]):
                    pending.pop(key, None)
                    continue
                p = pool[key][idx]
                rec = RECEPTORS / f"{p['entry']}_{p['region']}.pdb"
                batch[str(rec)].append(
                    (key, POSES / f"{p['library_id']}_{p['entry']}_"
                                  f"{p['region']}.sdf", p["rank"],
                     p["library_id"]))
            if not batch:
                break
            n = sum(len(v) for v in batch.values())
            run.say(f"  round {round_no}: {n:,} pose(s) across "
                    f"{len(batch)} receptor(s)")
            # One task per receptor chunk: PoseBusters parses the receptor
            # once per call, and the receptor is the expensive part.
            tasks = []
            for rec, items in batch.items():
                for i in range(0, len(items), 25):
                    tasks.append((rec, items[i:i + 25]))
            with ProcessPoolExecutor(max_workers=workers) as ex:
                for res in ex.map(check_batch, tasks):
                    for r in res:
                        checked += 1
                        if r.get("repaired"):
                            repaired_n += 1
                        if r.get("energyCheckDropped"):
                            energy_dropped += 1
                        key = r["key"]
                        if r["valid"]:
                            results[key] = {**pool[key][pending[key]],
                                            "pb": r}
                        else:
                            rejected[key].append(
                                {**pool[key][pending[key]], "pb": r})
            for key in list(pending):
                if key in results:
                    pending.pop(key)
                else:
                    pending[key] += 1
        el = time.time() - t0
        run.say(f"\n  {checked:,} pose(s) checked in {el / 60:.1f} min "
                f"({el / max(1, checked):.2f}s each)")
        if repaired_n:
            run.say(f"  {repaired_n:,} pose(s) had their bond orders restored "
                    "from the library template before checking\n"
                    "    (gnina writes through OpenBabel, which does not "
                    "round-trip the tetrazolate anion)")
        if energy_dropped:
            run.say(f"  {energy_dropped:,} pose(s) of molecules with no "
                    "rotatable bond had the internal-energy check\n"
                    "    excluded from their verdict: with no conformational "
                    "freedom its ratio is noise")

        # ---- rebuild the ranking on valid poses only -------------------
        kept = []
        for c in cand:
            key = c["parent_chembl_id"]
            best = results.get(key)
            if best is None:
                continue
            kept.append({**c, "valid_score": best["score"],
                         # The exact record AND pose the row stands on. A
                         # shortlist entry that cannot be traced back to one
                         # file is not reproducible, and the form that won
                         # (protonation state, stereoisomer) is part of the
                         # claim, not an implementation detail.
                         "valid_library_id": best["library_id"],
                         "valid_entry": best["entry"],
                         "valid_region": best["region"],
                         "valid_pose_rank": best["rank"],
                         "poses_rejected": len(rejected.get(key, [])),
                         "scores": {k: best[k] for k in SCORES}})
        kept.sort(key=lambda r: -better * r["valid_score"])
        for i, r in enumerate(kept, 1):
            r["new_rank"] = i

        dropped = [c for c in cand
                   if c["parent_chembl_id"] not in results]
        lost_top = [r for r in kept if r["poses_rejected"] > 0]

        run.say("")
        run.count("substances checked", len(cand))
        run.count("substances with at least one valid pose", len(kept))
        run.count("substances with NO valid pose, removed", len(dropped))
        run.count("substances that lost their best pose but kept a lower one",
                  len(lost_top))

        # Is the shortlist safe? The hundredth survivor must not be
        # displaceable by anything we did not check.
        safe = len(kept) >= args.keep
        margin = len(kept) - args.keep
        unchecked_best = None
        if safe and len(ranked) > depth:
            unchecked_best = float(ranked[depth][f"best_{primary}"])
            kth_score = kept[args.keep - 1]["valid_score"]
            if better * unchecked_best > better * kth_score:
                safe = False
        run.say(f"\n  {len(kept):,} survivors from the top {depth:,}, so the "
                f"shortlist of {args.keep} has a margin of {margin:,}.")
        if not safe:
            run.say("  NOT SAFE: unchecked substances below the depth cut can "
                    "still displace the shortlist. Re-run with a larger --depth.")
        else:
            run.say(f"  Everything below rank {depth:,} scores at most "
                    f"{unchecked_best:.4f} (vs the {args.keep}th survivor's "
                    f"{kept[args.keep - 1]['valid_score']:.4f}), so nothing "
                    "below the cut can enter the shortlist.")

        # What the filter actually did to the order.
        moved = [(r["pref_name"] or r["parent_chembl_id"],
                  int(r["rank"]), r["new_rank"])
                 for r in kept[:args.keep]]
        big = sorted(moved, key=lambda m: -(m[1] - m[2]))[:8]
        run.say(f"\n  Biggest rises into the top {args.keep}:")
        for nm, old, new in big:
            if old != new:
                run.say(f"    {nm[:30]:<30s} {old:>5} -> {new:<5} "
                        f"({old - new:+d})")

        if dropped:
            run.say(f"\n  Removed entirely (no physically valid pose):")
            for c in dropped[:15]:
                key = c["parent_chembl_id"]
                why = defaultdict(int)
                for rj in rejected.get(key, []):
                    for f in rj["pb"]["failed"]:
                        why[f] += 1
                top = ", ".join(f"{k} x{v}" for k, v in
                                sorted(why.items(), key=lambda x: -x[1])[:3])
                run.say(f"    rank {int(c['rank']):>5}  "
                        f"{(c['pref_name'] or key)[:28]:<28s} "
                        f"{len(rejected.get(key, []))} pose(s): {top}")
            if len(dropped) > 15:
                run.say(f"    ... and {len(dropped) - 15} more")

        # Which checks do the rejecting, over everything examined.
        tally: dict[str, int] = defaultdict(int)
        for rjs in rejected.values():
            for rj in rjs:
                for f in rj["pb"]["failed"]:
                    tally[f] += 1
        run.say("\n  Why poses were rejected (every rejection, not every "
                "compound):")
        for k, v in sorted(tally.items(), key=lambda x: -x[1]):
            run.say(f"    {v:>5}  {k}")

        # ---- outputs ---------------------------------------------------
        out_csv = paths.TABLES / f"screen_shortlist{args.tag}.csv"
        with out_csv.open("w", newline="", encoding="utf-8") as fh:
            w = csv.writer(fh)
            w.writerow(["new_rank", "rank_before_filter", "parent_chembl_id",
                        "pref_name", "n_heavy_atoms", "valid_library_id",
                        "valid_entry",
                        "valid_region", "valid_pose_rank", "poses_rejected",
                        "is_known_drug", "control_role"]
                       + [f"valid_{k}" for k in SCORES])
            for r in kept:
                w.writerow([r["new_rank"], r["rank"], r["parent_chembl_id"],
                            r["pref_name"], r["n_heavy_atoms"],
                            r["valid_library_id"],
                            r["valid_entry"], r["valid_region"],
                            r["valid_pose_rank"], r["poses_rejected"],
                            r["is_known_drug"], r["control_role"]]
                           + [round(r["scores"][k], 4)
                              if r["scores"][k] is not None else ""
                              for k in SCORES])

        payload = {
            "depth": depth, "keep": args.keep, "primary": primary,
            "posesChecked": checked, "secondsPerPose": round(el / max(1, checked), 2),
            "survivors": len(kept), "removed": len(dropped),
            "lostBestPose": len(lost_top), "margin": margin,
            "rejectionsByCheck": dict(sorted(tally.items(),
                                             key=lambda x: -x[1])),
            "removedCompounds": [
                {"rank": int(c["rank"]),
                 "name": c["pref_name"] or c["parent_chembl_id"],
                 "heavy": float(c["n_heavy_atoms"]) if c["n_heavy_atoms"] else None,
                 "poses": len(rejected.get(c["parent_chembl_id"], [])),
                 "why": sorted({f for rj in rejected.get(c["parent_chembl_id"], [])
                                for f in rj["pb"]["failed"]})}
                for c in dropped],
            "rows": [
                {"rank": r["new_rank"], "was": int(r["rank"]),
                 "id": r["parent_chembl_id"],
                 "name": r["pref_name"] or r["parent_chembl_id"],
                 "heavy": float(r["n_heavy_atoms"]) if r["n_heavy_atoms"] else None,
                 "libraryId": r["valid_library_id"],
                 "entry": r["valid_entry"], "region": r["valid_region"],
                 "poseRank": r["valid_pose_rank"],
                 "posesRejected": r["poses_rejected"],
                 "scores": {k: (round(r["scores"][k], 4)
                                if r["scores"][k] is not None else None)
                            for k in SCORES},
                 "control": r["control_role"] or None}
                for r in kept[:args.keep]],
        }
        out_json = paths.APP_DATA / "screen" / f"shortlist{args.tag}.json"
        paths.ensure(out_json.parent)
        out_json.write_text(json.dumps(payload, indent=1) + "\n",
                            encoding="utf-8")
        run.say(f"\nwritten  {out_csv}")
        run.say(f"         {out_json}")


if __name__ == "__main__":
    main()
