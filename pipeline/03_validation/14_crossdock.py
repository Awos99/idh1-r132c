"""Stage 03, step 14: cross-docking diagnostic across the two Arg119 sub-pocket
crystal structures (6IO0 and 6U4J).

Chapter 3 §3.4. Self-redocking tests whether gnina recovers a crystal pose in
the pocket shaped by that same ligand. Cross-docking places each inhibitor into
the receptor conformation shaped by the OTHER inhibitor, mirroring the real
virtual-screening problem:

1. Compound A (AOU, from 6IO0 A501) -> 6U4J region A (shaped by olutasidenib)
2. Olutasidenib (PWV, from 6U4J A503) -> 6IO0 region A (shaped by compound A)

Ivosidenib (8T7O) is omitted because it binds at the dimer two-fold axis rather
than the Arg119 sub-pocket.

Poses are docked in the target region's rotated frame, transformed back to the
target receptor's deposited frame with ``tfm.frames.from_region``, and compared
(symmetry-corrected heavy-atom RMSD via RDKit ``rdMolAlign.CalcRMS``) against
the source crystal pose mapped into the target receptor's deposited frame using
the Stage 01 dimer superposition (``data/interim/receptors/superposition.json``).

Usage::

    uv run python pipeline/03_validation/14_crossdock.py --dry-run
    uv run python pipeline/03_validation/04_stage_for_colab.py
    # ... run notebooks/colab_dock.ipynb, copy results/ back ...
    uv run python pipeline/03_validation/04_stage_for_colab.py --collect
    uv run python pipeline/03_validation/14_crossdock.py
"""

from __future__ import annotations

import argparse
import csv
import json
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "src"))

import numpy as np  # noqa: E402
from rdkit import Chem  # noqa: E402
from rdkit.Chem import rdMolAlign  # noqa: E402

from tfm import paths  # noqa: E402
from tfm.frames import box_for_gnina, from_region  # noqa: E402
from tfm.gnina import Gnina, GninaMissing, read_poses  # noqa: E402
from tfm.run import Run, fail  # noqa: E402
from tfm.structure import read_cif_atoms  # noqa: E402

STAGE = "03_validation"
WORK = paths.INTERIM / "docking" / "validation"
RECEPTORS = paths.INTERIM / "docking" / "receptors"
REGIONS = paths.INTERIM / "receptors" / "regions.json"
SUPERPOS = paths.INTERIM / "receptors" / "superposition.json"

PAIRS = [
    {
        "name": "AOU_into_6u4j_A",
        "source_entry": "6io0",
        "source_copy": "A501",
        "ligand_code": "AOU",
        "drug": "Compound A",
        "target_entry": "6u4j",
        "target_region": "A",
    },
    {
        "name": "PWV_into_6io0_A",
        "source_entry": "6u4j",
        "source_copy": "A503",
        "ligand_code": "PWV",
        "drug": "Olutasidenib",
        "target_entry": "6io0",
        "target_region": "A",
    },
]


def best_rms(probe: Chem.Mol, ref: Chem.Mol) -> float:
    """Symmetry-corrected heavy-atom RMSD without moving either molecule."""
    p = Chem.RemoveHs(Chem.Mol(probe))
    r = Chem.RemoveHs(Chem.Mol(ref))
    return float(rdMolAlign.CalcRMS(p, r))


def map_crystal_to_target(xtal: Chem.Mol, source_entry: str,
                          target_entry: str, superpos: dict) -> Chem.Mol:
    """Map a source crystal ligand into the target receptor's deposited frame.

    ``superposition.json`` stores ``x_6io0 = x_mobile @ R.T + t`` for each
    non-reference entry mapped onto ``6io0``.
    """
    ref_entry = superpos["reference"].lower()
    src = source_entry.lower()
    tgt = target_entry.lower()

    mol = Chem.Mol(xtal)
    conf = mol.GetConformer()
    pts = np.array(conf.GetPositions(), dtype=float)

    if src != ref_entry:
        tr = superpos["transforms"][src]
        R = np.array(tr["rotation"], dtype=float)
        t = np.array(tr["translation"], dtype=float)
        pts = pts @ R.T + t

    if tgt != ref_entry:
        tr = superpos["transforms"][tgt]
        R = np.array(tr["rotation"], dtype=float)
        t = np.array(tr["translation"], dtype=float)
        pts = (pts - t) @ R

    conf.SetPositions(pts)
    return mol


def map_crystal_pocket_local(xtal: Chem.Mol, source_entry: str,
                             target_entry: str,
                             pocket_residues: list[int]) -> tuple[Chem.Mol, float]:
    """Map source crystal ligand into target frame via local Kabsch fit on the
    44 pocket-lining CA atoms (chains A and B), removing global dimer-hinge
    drift."""
    pset = set(pocket_residues)

    def ca_map(entry: str) -> dict[tuple[str, int], np.ndarray]:
        atoms = read_cif_atoms(paths.RAW / "pdb" / f"{entry.lower()}.cif")
        return {
            (a.chain, a.resseq): np.array([a.x, a.y, a.z], dtype=float)
            for a in atoms
            if a.name == "CA" and a.resseq in pset
        }

    src_ca = ca_map(source_entry)
    tgt_ca = ca_map(target_entry)
    keys = sorted(set(src_ca) & set(tgt_ca))
    P = np.array([src_ca[k] for k in keys], dtype=float)
    Q = np.array([tgt_ca[k] for k in keys], dtype=float)

    cp, cq = P.mean(axis=0), Q.mean(axis=0)
    H = (P - cp).T @ (Q - cq)
    U, _s, Vt = np.linalg.svd(H)
    d = np.linalg.det(Vt.T @ U.T)
    R = Vt.T @ np.diag([1.0, 1.0, d]) @ U.T
    t = cq - cp @ R.T
    ca_rmsd = float(np.sqrt(((P @ R.T + t - Q) ** 2).sum(axis=1).mean()))

    mol = Chem.Mol(xtal)
    conf = mol.GetConformer()
    pts = np.array(conf.GetPositions(), dtype=float)
    conf.SetPositions(pts @ R.T + t)
    return mol, ca_rmsd


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--dry-run", action="store_true",
                    help="write jobs.json for Colab, run nothing")
    args = ap.parse_args()

    with Run(STAGE, "14_crossdock", config="docking") as run:
        cfg = run.config
        scfg = cfg["scoring"]
        exh = scfg["exhaustiveness"]
        cnn = scfg["cnn"]
        cpu = scfg.get("cpu")
        threshold = cfg["validation"]["redock_rmsd_threshold_A"]

        regions = json.loads(REGIONS.read_text(encoding="utf-8"))["regions"]
        superpos = json.loads(SUPERPOS.read_text(encoding="utf-8"))

        if not (RECEPTORS / "manifest.json").exists():
            fail("no prepared receptors. Run 01_prepare_receptors.py.")

        engine = None

        def need_engine():
            nonlocal engine
            if engine is None:
                try:
                    engine = Gnina.locate(cfg["engine"].get("container"))
                except GninaMissing as exc:
                    fail(f"{exc}\n\nUse --dry-run + 04_stage_for_colab.py "
                         "to run on Colab, then re-run this script.")
                run.say(f"engine   {engine.version}")
            return engine

        if args.dry_run:
            run.say("DRY RUN: writing cross-docking jobs.json for Colab")
        run.say(f"search   exhaustiveness {exh}, {scfg['num_modes']} modes, "
                f"seed {scfg['seed']:#x}, cnn {cnn}, cpu {cpu}")
        run.say("")

        jobs, rows = [], []
        for pair in PAIRS:
            src_entry = pair["source_entry"]
            src_copy = pair["source_copy"]
            tgt_entry = pair["target_entry"]
            tgt_reg_name = pair["target_region"]

            target_reg = next(
                (r for r in regions
                 if r["entry"].lower() == tgt_entry
                 and r["region"] == tgt_reg_name),
                None,
            )
            if target_reg is None:
                fail(f"no region {tgt_entry} {tgt_reg_name} in regions.json")

            lig_path = WORK / f"{src_entry}_{src_copy}_input.sdf"
            xtal_path = WORK / f"{src_entry}_{src_copy}_crystal.sdf"
            if not lig_path.exists() or not xtal_path.exists():
                fail(f"missing {lig_path.name} or {xtal_path.name}. "
                     "Run 03_redock.py --dry-run first.")

            receptor = RECEPTORS / f"{tgt_entry}_{tgt_reg_name}.pdb"
            out_path = WORK / f"crossdock_{pair['name']}_poses.sdf"
            box = box_for_gnina(target_reg)

            run.say(f"=== {pair['drug']} ({pair['ligand_code']}, "
                    f"{src_entry.upper()} {src_copy}) -> "
                    f"{tgt_entry.upper()} region {tgt_reg_name} ===")
            run.say(f"  box {box['size_x']:.2f} A  receptor {receptor.name}")

            if args.dry_run:
                jobs.append({
                    "entry": tgt_entry,
                    "copy": f"{src_entry}_{src_copy}",
                    "region": tgt_reg_name,
                    "receptor": str(receptor.relative_to(paths.ROOT)),
                    "ligand": str(lig_path.relative_to(paths.ROOT)),
                    "out": str(out_path.relative_to(paths.ROOT)),
                    "box": box,
                    "exhaustiveness": exh,
                    "num_modes": scfg["num_modes"],
                    "seed": scfg["seed"],
                    "cnn_scoring": cnn,
                    "cpu": cpu,
                })
                continue

            if out_path.exists() and out_path.stat().st_size > 0:
                run.say(f"  reusing {out_path.name}")
            else:
                res = need_engine().dock(
                    receptor, lig_path, out_path, box,
                    exhaustiveness=exh, num_modes=scfg["num_modes"],
                    seed=scfg["seed"], cnn_scoring=cnn, cpu=cpu,
                )
                if not res["ok"]:
                    fail(f"gnina failed on {pair['name']}:\n"
                         f"{res['stderr'][-2000:]}")

            poses = read_poses(out_path)
            if not poses:
                fail(f"gnina produced no poses for {pair['name']}")

            xtal = Chem.SDMolSupplier(
                str(xtal_path), removeHs=False, sanitize=True)[0]
            xtal_in_target = map_crystal_to_target(
                xtal, src_entry, tgt_entry, superpos)
            xtal_local, pocket_ca_rmsd = map_crystal_pocket_local(
                xtal, src_entry, tgt_entry, superpos["pocket_residues"])

            # Save superposed reference in target frame for visual inspection.
            w_ref = Chem.SDWriter(
                str(WORK / f"crossdock_{pair['name']}_xtal_in_target.sdf"))
            w_ref.write(xtal_in_target)
            w_ref.close()

            first_good = None
            first_good_local = None
            for mol, scores in poses:
                conf = mol.GetConformer()
                local = np.array(conf.GetPositions())
                conf.SetPositions(from_region(local, target_reg))
                rms = best_rms(mol, xtal_in_target)
                rms_local = best_rms(mol, xtal_local)
                scores["rmsd_A"] = rms
                scores["rmsd_local_pocket_A"] = rms_local
                if first_good is None and rms <= threshold:
                    first_good = scores["rank"]
                if first_good_local is None and rms_local <= threshold:
                    first_good_local = scores["rank"]

            top = poses[0][1]
            best_rmsd = min(s["rmsd_A"] for _m, s in poses)
            best_rmsd_local = min(s["rmsd_local_pocket_A"] for _m, s in poses)
            rows.append({
                "pair": pair["name"],
                "drug": pair["drug"],
                "ligand": pair["ligand_code"],
                "source_entry": src_entry.upper(),
                "source_copy": src_copy,
                "target_entry": tgt_entry.upper(),
                "target_region": tgt_reg_name,
                "pocket_ca_rmsd_A": round(pocket_ca_rmsd, 3),
                "top_pose_rmsd_A": round(top["rmsd_A"], 3),
                "best_rmsd_A": round(best_rmsd, 3),
                "top_pose_rmsd_local_A": round(top["rmsd_local_pocket_A"], 3),
                "best_rmsd_local_A": round(best_rmsd_local, 3),
                "first_rank_under_threshold": first_good or "",
                "first_rank_under_threshold_local": first_good_local or "",
                "vina_kcal_per_mol": top.get("vina_kcal_per_mol", ""),
                "cnn_score": top.get("cnn_score", ""),
                "cnn_affinity": top.get("cnn_affinity", ""),
                "cnn_vs": top.get("cnn_vs", ""),
                "n_poses": len(poses),
                "passed": top["rmsd_A"] <= threshold,
            })

            run.say(f"  top pose {top['rmsd_A']:.2f} A (global) / "
                    f"{top['rmsd_local_pocket_A']:.2f} A (pocket-local)  "
                    f"best {best_rmsd:.2f} / {best_rmsd_local:.2f} A  "
                    f"Vina {top.get('vina_kcal_per_mol', 0):+.2f} kcal/mol  "
                    f"CNNscore {top.get('cnn_score', 0):.3f}  "
                    f"[{'PASS' if top['rmsd_A'] <= threshold else 'FAIL'}]")

            w = Chem.SDWriter(
                str(WORK / f"crossdock_{pair['name']}_poses_deposited.sdf"))
            for mol, scores in poses:
                for k, v in scores.items():
                    mol.SetProp(str(k), str(v))
                w.write(mol)
            w.close()
            run.say("")

        if args.dry_run:
            (WORK / "jobs.json").write_text(
                json.dumps(jobs, indent=2) + "\n", encoding="utf-8")
            run.count("cross-docking jobs written", len(jobs))
            run.say(f"\nwritten  {WORK / 'jobs.json'}")
            run.say("Next: uv run python pipeline/03_validation/04_stage_for_colab.py")
            return

        paths.ensure(paths.TABLES)
        out_csv = paths.TABLES / "validation_crossdock.csv"
        with out_csv.open("w", newline="", encoding="utf-8") as fh:
            w = csv.DictWriter(fh, fieldnames=list(rows[0].keys()))
            w.writeheader()
            w.writerows(rows)

        passed = sum(1 for r in rows if r["passed"])
        run.count("cross-docking pairs", len(rows))
        run.count(f"top pose within {threshold} A", passed)
        run.say(f"\nwritten  {out_csv}")


if __name__ == "__main__":
    main()
