"""Stage 03, step 11: does a physics score pick better poses than the CNN?

The screen ranks with gnina: a Vina-style empirical score, then a CNN. Step 4
showed the CNN is what separates a right pose from a wrong one. This asks
whether a more physical method does it better, or at all.

**The question is deliberately narrow.** MM-GBSA is usually sold as a better
way to rank COMPOUNDS. That claim cannot be tested here: ranking compounds
needs known actives and known inactives, and this validation set has three
actives and no inactives. What it does have is five redocked copies with nine
poses each and a measured RMSD for every one of them. So the question becomes
one that three drugs can actually answer:

    given the same nine poses, which scorer puts the near-native one first?

That is pose selection, and RMSD decides it. The answer sits beside the
CNN-versus-Vina comparison the viewer already shows, as a third column.

**What is computed.** For each pose: build the complex (Amber14 protein,
OpenFF Sage ligand with NAGL charges, GBn2 implicit solvent), freeze
everything beyond the pocket, minimise briefly, then take the three energies
from that one geometry::

    dG = E(complex) - E(receptor) - E(ligand)

Single-trajectory, no entropy, no cofactor. Every one of those is a
simplification with a consequence, and ``config/mmgbsa.yaml`` says what each
one costs rather than leaving it to be discovered.

Usage::

    uv run python pipeline/03_validation/11_mmgbsa.py
    uv run python pipeline/03_validation/11_mmgbsa.py --only 6io0 --max-poses 3
"""

from __future__ import annotations

import argparse
import csv
import sys
import time
import warnings
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "src"))

warnings.filterwarnings("ignore")

import numpy as np  # noqa: E402
import openmm  # noqa: E402
import openmm.app as app  # noqa: E402
import openmm.unit as u  # noqa: E402
from openff.toolkit import Molecule  # noqa: E402
from openmmforcefields.generators import SMIRNOFFTemplateGenerator  # noqa: E402
from rdkit import RDLogger  # noqa: E402

from tfm import paths  # noqa: E402
from tfm.run import Run, fail  # noqa: E402

STAGE = "03_validation"
SDF = paths.APP_DATA / "validation" / "sdf"
RECEPTORS = paths.INTERIM / "docking" / "receptors"
KCAL = u.kilocalorie_per_mole


def receptor_without_cofactor(entry: str) -> app.Modeller:
    """The protonated receptor, cofactor and waters removed.

    See ``config/mmgbsa.yaml``: NADPH has no Amber template, touches no pose,
    and contributes identically to every pose of a copy, so it cancels in the
    within-copy comparison this step makes.
    """
    pdb = app.PDBFile(str(RECEPTORS / f"{entry}_protonated.pdb"))
    mod = app.Modeller(pdb.topology, pdb.positions)
    drop = [r for r in mod.topology.residues()
            if r.name in ("NDP", "NAP", "HOH", "GOL", "CIT", "FLC", "EDO")]
    if drop:
        mod.delete(drop)
    return mod


def energies(ff, mod, n_lig: int, cfg) -> tuple[float, float, float]:
    """Complex, receptor and ligand energy at one geometry.

    Single-trajectory MM-GBSA: all three come from the minimised COMPLEX, so
    the receptor and ligand terms include the strain each adopted in order to
    bind. Taking them from separately relaxed structures instead would fold
    conformational change into the result and add far more noise than signal
    on a single snapshot.
    """
    eng = cfg["engine"]
    pos = mod.positions
    top = mod.topology

    def build(topology):
        return ff.createSystem(
            topology, nonbondedMethod=app.CutoffNonPeriodic,
            nonbondedCutoff=eng["nonbonded_cutoff_nm"] * u.nanometer,
            constraints=None,
            soluteDielectric=eng["solute_dielectric"],
            solventDielectric=eng["solvent_dielectric"])

    def single_point(topology, positions):
        system = build(topology)
        ctx = openmm.Context(
            system, openmm.VerletIntegrator(0.001 * u.picoseconds),
            openmm.Platform.getPlatformByName("CPU"))
        ctx.setPositions(positions)
        e = ctx.getState(getEnergy=True).getPotentialEnergy()
        del ctx
        return e.value_in_unit(KCAL)

    e_cplx = single_point(top, pos)

    # The receptor alone, at the geometry it holds in the complex.
    rec = app.Modeller(top, pos)
    rec.delete(list(top.residues())[-1:])
    e_rec = single_point(rec.topology, rec.positions)

    # The ligand alone, likewise.
    lig = app.Modeller(top, pos)
    lig.delete(list(top.residues())[:-1])
    e_lig = single_point(lig.topology, lig.positions)
    return e_cplx, e_rec, e_lig


def main() -> None:
    RDLogger.DisableLog("rdApp.*")
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--only", help="one entry, e.g. 6io0")
    ap.add_argument("--max-poses", type=int, default=None,
                    help="stop after N poses per copy, for a quick check")
    args = ap.parse_args()

    with Run(STAGE, "11_mmgbsa", config="mmgbsa") as run:
        cfg = run.config
        eng, mini = cfg["engine"], cfg["minimisation"]

        rows = list(csv.DictReader(
            (paths.TABLES / "validation_redock.csv").open(encoding="utf-8")))
        if not rows:
            fail("no validation_redock.csv. Run 03_redock.py first.")
        if args.only:
            rows = [r for r in rows if r["entry"].lower() == args.only.lower()]

        out: list[dict] = []
        for r in rows:
            entry, copy = r["entry"].lower(), r["copy"]
            poses_file = SDF / f"{entry}_{copy}_poses_deposited.sdf"
            if not poses_file.exists():
                run.say(f"  {entry} {copy}: no poses, skipped")
                continue

            mols = Molecule.from_file(str(poses_file), file_format="SDF",
                                      allow_undefined_stereo=True)
            mols = mols if isinstance(mols, list) else [mols]
            if args.max_poses:
                mols = mols[: args.max_poses]

            run.say(f"\n--- {r['entry']} {copy} · {r['drug']} "
                    f"({len(mols)} poses) ---")
            base = receptor_without_cofactor(entry)

            for rank, lig in enumerate(mols, 1):
                t0 = time.time()
                lig.assign_partial_charges(eng["ligand_charges"])
                gen = SMIRNOFFTemplateGenerator(
                    molecules=lig, forcefield=eng["ligand_forcefield"])
                ff = app.ForceField(eng["protein_forcefield"],
                                    eng["implicit_solvent"])
                ff.registerTemplateGenerator(gen.generator)

                mod = app.Modeller(base.topology, base.positions)
                mod.add(lig.to_topology().to_openmm(),
                        lig.conformers[0].to_openmm())

                system = ff.createSystem(
                    mod.topology, nonbondedMethod=app.CutoffNonPeriodic,
                    nonbondedCutoff=eng["nonbonded_cutoff_nm"] * u.nanometer,
                    constraints=None,
                    soluteDielectric=eng["solute_dielectric"],
                    solventDielectric=eng["solvent_dielectric"])

                # Freeze everything outside the pocket, so the dimer cannot
                # drift between poses and the energies stay comparable.
                pos = np.array(mod.positions.value_in_unit(u.nanometer))
                lp = pos[-lig.n_atoms:]
                d = np.linalg.norm(pos[:, None, :] - lp[None, :, :],
                                   axis=2).min(1)
                far = np.where(d > mini["mobile_radius_nm"])[0]
                for i in far:
                    system.setParticleMass(int(i), 0.0)

                sim = app.Simulation(
                    mod.topology, system,
                    openmm.VerletIntegrator(0.001 * u.picoseconds),
                    openmm.Platform.getPlatformByName("CPU"))
                sim.context.setPositions(mod.positions)
                sim.minimizeEnergy(maxIterations=mini["max_iterations"])
                state = sim.context.getState(getPositions=True, getEnergy=True)

                relaxed = app.Modeller(mod.topology, state.getPositions())
                e_c, e_r, e_l = energies(ff, relaxed, lig.n_atoms, cfg)
                dg = e_c - e_r - e_l
                del sim

                out.append({
                    "entry": r["entry"], "copy": copy, "drug": r["drug"],
                    "rank": rank,
                    "mmgbsa_kcal_per_mol": round(dg, 2),
                    "e_complex": round(e_c, 1), "e_receptor": round(e_r, 1),
                    "e_ligand": round(e_l, 1),
                    "mobile_atoms": int(len(pos) - len(far)),
                    "seconds": round(time.time() - t0, 1),
                })
                run.say(f"   rank {rank:>2}  dG {dg:9.2f} kcal/mol   "
                        f"[{time.time() - t0:.0f}s]")

        if not out:
            fail("nothing scored.")

        paths.ensure(paths.TABLES)
        path = paths.TABLES / "validation_mmgbsa.csv"
        with path.open("w", newline="", encoding="utf-8") as fh:
            w = csv.DictWriter(fh, fieldnames=list(out[0].keys()))
            w.writeheader()
            w.writerows(out)

        run.count("poses rescored", len(out))
        run.count("mean seconds per pose",
                  int(sum(x["seconds"] for x in out) / len(out)))
        run.say(f"\nwritten  {path}")
        run.say("\nNext: 12_scoring_compare.py ranks the poses by each scorer "
                "and\nreports which one puts the near-native pose first.")


if __name__ == "__main__":
    main()
