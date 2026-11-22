"""Stage 03, step 3: redock each deposited ligand into its own structure.

Chapter 3 §3.4. The question this answers is the only one worth asking before
48,429 screening runs are started: **can this protocol find a pose it already
knows the answer to?**

Each deposited ligand copy is rebuilt from its chemical component definition,
given a *fresh* conformer, and docked back into the structure it came from.
The top pose is then compared with the crystal pose. The conventional
criterion is 2 A, but the criterion alone is not the result:

- **The RMSD is symmetry-corrected.** A phenyl ring flipped by 180 degrees is
  the same pose, and an atom-order RMSD would report it as a failure of about
  1.5 A. RDKit's ``GetBestRMS`` enumerates the substructure matches.
- **The rank of the first pose under 2 A is reported**, not only the top
  pose's RMSD. A protocol that only succeeds at rank 7 has not succeeded: in a
  screen, nothing tells you which rank to look at.
- **The starting conformer is not the crystal one.** Docking from the
  deposited coordinates would let the answer leak into the question. The input
  is embedded fresh, and its RMSD to the crystal pose is reported too, so the
  distance the search actually had to cover is visible.

Poses come back in the region's rotated frame and are carried into the
deposited frame by ``tfm.frames.from_region`` before anything is measured.
``02_selftest_frames.py`` is the gate on that step.

Usage::

    uv run python pipeline/03_validation/03_redock.py
    uv run python pipeline/03_validation/03_redock.py --dry-run
"""

from __future__ import annotations

import argparse
import csv
import json
import urllib.request
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "src"))

import numpy as np  # noqa: E402
from rdkit import Chem  # noqa: E402
from rdkit.Chem import AllChem, rdMolAlign  # noqa: E402

from tfm import paths  # noqa: E402
from tfm.frames import box_for_gnina, from_region  # noqa: E402
from tfm.gnina import Gnina, GninaMissing, read_poses  # noqa: E402
from tfm.run import Run, fail  # noqa: E402
from tfm.structure import group_by_residue, read_cif_atoms  # noqa: E402

STAGE = "03_validation"
WORK = paths.INTERIM / "docking" / "validation"
RECEPTORS = paths.INTERIM / "docking" / "receptors"
REGIONS = paths.INTERIM / "receptors" / "regions.json"
CCD = paths.RAW / "ccd"
USER_AGENT = "tfm-idh1-pipeline/1.0"


def crystal_mol(entry: str, code: str, chain: str, resseq: int,
                atoms: list) -> Chem.Mol:
    """The deposited ligand copy, with bond orders from its CCD template.

    A PDB or mmCIF gives positions and element symbols; it does not give bond
    orders. Taking them from the chemical component definition is what makes
    the comparison a comparison of molecules rather than of point clouds.
    """
    group = [a for a in atoms
             if a.resname == code and a.chain == chain and a.resseq == resseq]

    # PDB is a fixed-column format and RDKit reads it strictly. An off-by-one
    # puts the residue name in the altLoc column and the parser returns a
    # molecule with ZERO atoms rather than an error, which then surfaces much
    # later as a confusing complaint about bond orders. Columns: 1-6 record,
    # 7-11 serial, 13-16 name, 17 altLoc, 18-20 resName, 22 chain, 23-26
    # resSeq, 31-38/39-46/47-54 xyz, 77-78 element.
    #
    # PDB rather than a molblock, deliberately: RDKit infers connectivity from
    # proximity when it reads a PDB. A hand-written molblock with a zero bond
    # count gives an atom cloud with no bonds, and the template match then
    # fails with "No matching found", which reads like a chemistry problem and
    # is a file-format one.
    lines = []
    for i, a in enumerate(group, 1):
        name = a.name if len(a.name) >= 4 else f" {a.name:<3s}"
        lines.append(
            f"HETATM{i:5d} {name:<4s}{' ':1s}{code:>3s} {a.chain:1s}"
            f"{a.resseq:4d}{' ':1s}   "
            f"{a.x:8.3f}{a.y:8.3f}{a.z:8.3f}"
            f"{1.00:6.2f}{a.bfactor:6.2f}          {a.element:>2s}")
    lines.append("END")
    raw = Chem.MolFromPDBBlock("\n".join(lines), removeHs=False, sanitize=False)
    if raw is None:
        fail(f"could not read the deposited coordinates of {code} {chain}{resseq}")

    # Same cache and same naming as 02_library/06_crystal_check.py, which is
    # where these are normally fetched. Downloaded here if absent, because
    # 6IO0's compound A is not an approved drug and so never passed through
    # the library's crystal check.
    tpl_path = CCD / f"{code}_ideal.sdf"
    if not tpl_path.exists():
        paths.ensure(CCD)
        url = f"https://files.rcsb.org/ligands/download/{code}_ideal.sdf"
        req = urllib.request.Request(url, headers={"User-Agent": USER_AGENT})
        with urllib.request.urlopen(req, timeout=60) as resp:
            tpl_path.write_bytes(resp.read())
    template = Chem.MolFromMolFile(str(tpl_path), removeHs=True)
    if template is None:
        fail(f"could not read the component template {tpl_path}")
    try:
        return AllChem.AssignBondOrdersFromTemplate(template, raw)
    except Exception as exc:                            # noqa: BLE001
        fail(f"could not assign bond orders for {code}: {exc}")


def fresh_conformer(mol: Chem.Mol, seed: int) -> Chem.Mol:
    """A new 3D conformer, with no memory of the crystal coordinates."""
    m = Chem.Mol(mol)
    m.RemoveAllConformers()
    m = Chem.AddHs(m)
    params = AllChem.ETKDGv3()
    params.randomSeed = seed
    if AllChem.EmbedMolecule(m, params) != 0:
        params.useRandomCoords = True
        if AllChem.EmbedMolecule(m, params) != 0:
            fail("could not embed the reference ligand")
    AllChem.MMFFOptimizeMolecule(m, maxIters=2000)
    return m


def shape_rms(probe: Chem.Mol, ref: Chem.Mol) -> float:
    """Symmetry-corrected RMSD AFTER optimal superposition: shape only.

    For the starting conformer this is the right question. Where RDKit happens
    to place a freshly embedded molecule in space is arbitrary, and gnina puts
    it in the box regardless, so an unaligned distance measures nothing. What
    matters is how far the input's torsions sit from the crystal's, which is
    the distance the search has to cover.
    """
    p = Chem.RemoveHs(Chem.Mol(probe))
    r = Chem.RemoveHs(Chem.Mol(ref))
    return float(rdMolAlign.GetBestRMS(p, r))


def best_rms(probe: Chem.Mol, ref: Chem.Mol) -> float:
    """Symmetry-corrected RMSD, on heavy atoms, without moving either molecule.

    ``GetBestRMS`` superposes by default, which would answer a different
    question: how similar are the SHAPES. Here the molecules are already in a
    common frame and the question is how far apart they SIT, so the probe is
    copied and the alignment suppressed by passing the identity map through
    ``CalcRMS``.
    """
    p = Chem.RemoveHs(Chem.Mol(probe))
    r = Chem.RemoveHs(Chem.Mol(ref))
    return float(rdMolAlign.CalcRMS(p, r))


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--dry-run", action="store_true",
                    help="write the inputs and the commands, run nothing")
    ap.add_argument("--exhaustiveness", type=int, default=None,
                    help="override the config value. Output files carry the "
                         "value in their name when it differs, so runs at "
                         "different settings cannot overwrite each other")
    ap.add_argument("--only", default=None,
                    help="restrict to one entry, e.g. 8t7o")
    ap.add_argument("--region", default=None,
                    help="dock into THIS region instead of the one that takes "
                         "the copy as its own centre. Use M to redock into "
                         "the merged region: same ligand, same settings, "
                         "bigger box, which is the comparison between three "
                         "boxes and one region covering the whole cleft")
    ap.add_argument("--cpu", type=int, default=None,
                    help="search threads. The pose search is CPU Monte Carlo, "
                         "so this is the wall-clock lever; it also changes "
                         "the result, since there is one chain per thread")
    ap.add_argument("--cnn", default=None,
                    choices=["rescore", "refinement", "none", "all"],
                    help="override CNN scoring. 'none' leaves Vina-style "
                         "scoring alone, which is the cheap first pass: how "
                         "much cheaper is the question this measures")
    args = ap.parse_args()

    with Run(STAGE, "03_redock", config="docking") as run:
        cfg = run.config
        scfg = cfg["scoring"]
        exh = args.exhaustiveness or scfg["exhaustiveness"]
        cnn = args.cnn or scfg["cnn"]
        cpu = args.cpu if args.cpu is not None else scfg.get("cpu")

        # Any setting that differs from the config appears in the output
        # names, so runs at different settings cannot overwrite each other or
        # be silently reused as if they were comparable.
        parts = []
        if exh != scfg["exhaustiveness"]:
            parts.append(f"exh{exh}")
        if cnn != scfg["cnn"]:
            parts.append(f"cnn{cnn}")
        if args.region:
            parts.append(f"region{args.region}")
        tag = ("_" + "_".join(parts)) if parts else ""
        threshold = cfg["validation"]["redock_rmsd_threshold_A"]

        regions = json.loads(REGIONS.read_text(encoding="utf-8"))["regions"]
        ligands = json.loads(
            (paths.INTERIM / "receptors" / "ligands.json").read_text(encoding="utf-8"))
        if not (RECEPTORS / "manifest.json").exists():
            fail("no prepared receptors. Run 01_prepare_receptors.py.")

        paths.ensure(WORK)

        # The engine is located LAZILY, only when a job actually has to be
        # run. Poses produced on Colab are measured here, and this machine has
        # no gnina; demanding one in order to read SDF files that already
        # exist would make the results unmeasurable on the machine that owns
        # the analysis.
        engine = None

        def need_engine():
            nonlocal engine
            if engine is None:
                try:
                    engine = Gnina.locate(cfg["engine"].get("container"))
                except GninaMissing as exc:
                    fail(f"{exc}\n\nPoses already present are reused, so this "
                         "is only needed for jobs that have\nnot been run. "
                         "Use --dry-run to write inputs for Colab instead.")
                run.say(f"engine   {engine.version}")
                run.say(f"         {engine.binary or engine.docker_image}")
            return engine

        if args.dry_run:
            run.say("DRY RUN: inputs and commands are written, nothing is run")
        run.say(f"box      axis-aligned, origin-centred, in each region's own frame")
        run.say(f"search   exhaustiveness {exh}, {scfg['num_modes']} modes, "
                f"seed {scfg['seed']:#x}, cnn {cnn}, "
                f"cpu {cpu if cpu else 'every core the machine reports'}")
        run.say("")

        rows, jobs = [], []
        entries = sorted({r["entry"].lower() for r in regions})
        if args.only:
            entries = [e for e in entries if e == args.only.lower()]
            if not entries:
                fail(f"--only {args.only} matches no entry")
        for entry in entries:
            atoms = read_cif_atoms(paths.RAW / "pdb" / f"{entry}.cif")
            code = ligands[entry]["code"]
            copies = group_by_residue([a for a in atoms if a.resname == code])

            run.say(f"=== {entry.upper()} · {ligands[entry]['drug']} ({code}) ===")

            for (chain, resseq, _icode), _group in sorted(copies.items()):
                label = f"{chain}{resseq}"
                xtal = crystal_mol(entry, code, chain, resseq, atoms)
                start = fresh_conformer(xtal, scfg["seed"])
                start_rms = shape_rms(start, xtal)

                # Which region holds this copy. A copy sitting in A is redocked
                # into A: redocking it into B would be a different experiment.
                home = None
                if args.region:
                    home = next((r for r in regions
                                 if r["entry"].lower() == entry
                                 and r["region"] == args.region), None)
                    if home is None:
                        fail(f"{entry} has no region {args.region}")
                else:
                    for reg in regions:
                        if reg["entry"].lower() != entry or reg["region"] == "M":
                            continue
                        if reg.get("source", "").endswith(f":{label}"):
                            home = reg
                            break
                if home is None:
                    run.say(f"  {label}: no region takes this copy as its own "
                            "centre, skipped")
                    continue

                lig_path = WORK / f"{entry}_{label}_input.sdf"
                w = Chem.SDWriter(str(lig_path))
                w.write(start)
                w.close()
                xtal_path = WORK / f"{entry}_{label}_crystal.sdf"
                w = Chem.SDWriter(str(xtal_path))
                w.write(xtal)
                w.close()

                receptor = RECEPTORS / f"{entry}_{home['region']}.pdb"
                out_path = WORK / f"{entry}_{label}{tag}_poses.sdf"
                box = box_for_gnina(home)

                run.say(f"  {label} -> region {home['region']}  "
                        f"box {box['size_x']:.2f} A  "
                        f"input conformer differs in shape by "
                        f"{start_rms:.2f} A")

                if args.dry_run:
                    # Paths RELATIVE TO THE REPOSITORY ROOT. Absolute paths
                    # would name a directory that exists only on this machine,
                    # so the job file would be unusable anywhere else, and
                    # they would carry the author's home directory into a file
                    # meant to be uploaded.
                    jobs.append({
                        "entry": entry, "copy": label, "region": home["region"],
                        "receptor": str(receptor.relative_to(paths.ROOT)),
                        "ligand": str(lig_path.relative_to(paths.ROOT)),
                        "out": str(out_path.relative_to(paths.ROOT)),
                        "box": box,
                            "exhaustiveness": exh,
                        "num_modes": scfg["num_modes"],
                        "seed": scfg["seed"], "cnn_scoring": cnn,
                        "cpu": cpu,
                    })
                    continue

                if out_path.exists() and out_path.stat().st_size > 0:
                    run.say(f"      poses already present, reusing "
                            f"{out_path.name}")
                else:
                    res = need_engine().dock(
                        receptor, lig_path, out_path, box,
                        exhaustiveness=exh, num_modes=scfg["num_modes"],
                        seed=scfg["seed"], cnn_scoring=cnn, cpu=cpu)
                    if not res["ok"]:
                        fail(f"gnina failed on {entry} {label}:\n"
                             f"{res['stderr'][-2000:]}")

                poses = read_poses(out_path)
                if not poses:
                    fail(f"gnina produced no poses for {entry} {label}")

                # Back to the deposited frame BEFORE anything is measured.
                first_good = None
                for mol, scores in poses:
                    conf = mol.GetConformer()
                    local = np.array(conf.GetPositions())
                    conf.SetPositions(from_region(local, home))
                    rms = best_rms(mol, xtal)
                    scores["rmsd_A"] = rms
                    if first_good is None and rms <= threshold:
                        first_good = scores["rank"]

                top_mol, top = poses[0][0], poses[0][1]
                rows.append({
                    "entry": entry.upper(), "copy": label,
                    "region": home["region"], "ligand": code,
                    "drug": ligands[entry]["drug"],
                    "input_shape_rmsd_A": round(start_rms, 3),
                    "top_pose_rmsd_A": round(top["rmsd_A"], 3),
                    "best_rmsd_A": round(min(s["rmsd_A"] for _m, s in poses), 3),
                    "first_rank_under_threshold": first_good or "",
                    "vina_kcal_per_mol": top.get("vina_kcal_per_mol", ""),
                    "cnn_score": top.get("cnn_score", ""),
                    "cnn_affinity": top.get("cnn_affinity", ""),
                    "n_poses": len(poses),
                    "passed": top["rmsd_A"] <= threshold,
                })
                run.say(f"      top pose {top['rmsd_A']:.2f} A  "
                        f"best of {len(poses)} "
                        f"{min(s['rmsd_A'] for _m, s in poses):.2f} A  "
                        f"first under {threshold} A at rank "
                        f"{first_good or 'none'}  "
                        f"[{'PASS' if top['rmsd_A'] <= threshold else 'FAIL'}]")

                w = Chem.SDWriter(str(
                    WORK / f"{entry}_{label}{tag}_poses_deposited.sdf"))
                for mol, scores in poses:
                    for k, v in scores.items():
                        mol.SetProp(str(k), str(v))
                    w.write(mol)
                w.close()
            run.say("")

        if args.dry_run:
            (WORK / "jobs.json").write_text(
                json.dumps(jobs, indent=2) + "\n", encoding="utf-8")
            run.count("jobs written", len(jobs))
            run.say(f"\nwritten  {WORK / 'jobs.json'}")
            run.say("Inputs are ready. Run them where a GPU is, with the "
                    "Colab notebook, then re-run this\nscript without "
                    "--dry-run to score and measure them.")
            return

        if not rows:
            fail("nothing was redocked.")

        paths.ensure(paths.TABLES)
        with (paths.TABLES / f"validation_redock{tag}.csv").open(
                "w", newline="", encoding="utf-8") as fh:
            w = csv.DictWriter(fh, fieldnames=list(rows[0].keys()))
            w.writeheader()
            w.writerows(rows)

        passed = sum(1 for r in rows if r["passed"])
        run.count("ligand copies redocked", len(rows))
        run.count(f"top pose within {threshold} A", passed)
        run.say(f"\nwritten  "
                f"{paths.TABLES / f'validation_redock{tag}.csv'}")
        if passed < len(rows):
            run.say("\nNOT every copy was reproduced. This is a result, not "
                    "an error, and it belongs in\nthe methods: it bounds what "
                    "the screen can be expected to find.")


if __name__ == "__main__":
    main()
