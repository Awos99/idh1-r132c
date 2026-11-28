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
import concurrent.futures
import csv
import io
import os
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
from pdbfixer import PDBFixer  # noqa: E402
from rdkit import RDLogger  # noqa: E402

from tfm import paths  # noqa: E402
from tfm.run import Run, fail, load_config  # noqa: E402

STAGE = "03_validation"
WORK = paths.INTERIM / "docking" / "validation"
SDF = paths.APP_DATA / "validation" / "sdf"
RECEPTORS = paths.INTERIM / "docking" / "receptors"
KCAL = u.kilocalorie_per_mole


def _split_pdb_at_breaks(pdb_path: Path) -> str:
    """Insert TER records at internal chain breaks (missing loops) and drop cofactors.

    pdb2pqr writes no TER at missing-loop gaps, so OpenMM's PDBFile otherwise
    connects flanking residues across 5-26 A gaps with artificial peptide
    bonds (+30,000 to +86,000 kcal/mol). Splitting at resseq gaps or C-N
    distances > 2.0 A lets PDBFixer cap each broken terminus cleanly without
    rebuilding unmodelled loops or altering internal PROPKA protonation states.
    """
    drop_res = {"NDP", "NAP", "HOH", "GOL", "CIT", "FLC", "EDO"}
    out: list[str] = []
    prev_chain = prev_resseq = prev_c = None
    res_lines: list[str] = []
    cur_key = None

    def flush() -> None:
        nonlocal prev_chain, prev_resseq, prev_c
        if not res_lines:
            return
        resname = res_lines[0][17:20].strip()
        if resname in drop_res:
            return
        chain = res_lines[0][21]
        resseq = int(res_lines[0][22:26])
        n_xyz = c_xyz = None
        for ln in res_lines:
            aname = ln[12:16].strip()
            if aname == "N":
                n_xyz = np.array([float(ln[30:38]), float(ln[38:46]), float(ln[46:54])])
            elif aname == "C":
                c_xyz = np.array([float(ln[30:38]), float(ln[38:46]), float(ln[46:54])])
        if prev_chain is not None:
            is_break = (
                chain != prev_chain
                or resseq > prev_resseq + 1
                or (prev_c is not None and n_xyz is not None
                    and float(np.linalg.norm(prev_c - n_xyz)) > 2.0)
            )
            if is_break:
                out.append("TER")
        out.extend(res_lines)
        prev_chain, prev_resseq, prev_c = chain, resseq, c_xyz

    for ln in pdb_path.read_text(encoding="utf-8").splitlines():
        if ln.startswith("ATOM"):
            key = (ln[21], ln[22:27])
            if key != cur_key:
                flush()
                res_lines = []
                cur_key = key
            res_lines.append(ln)
        elif ln.startswith("TER"):
            flush()
            res_lines = []
            cur_key = None
            prev_chain = prev_resseq = prev_c = None
            out.append("TER")
    flush()
    out.append("END")
    return "\n".join(out) + "\n"


def receptor_without_cofactor(entry: str, eng: dict, ph: float) -> app.Modeller:
    """The protonated receptor with cofactor removed and internal chain breaks split.

    See ``config/mmgbsa.yaml``: NADPH has no Amber template, touches no pose,
    and contributes identically to every pose of a copy, so it cancels in the
    within-copy comparison this step makes.
    """
    txt = _split_pdb_at_breaks(RECEPTORS / f"{entry}_protonated.pdb")
    fixer = PDBFixer(pdbfile=io.StringIO(txt))
    fixer.findMissingResidues()
    fixer.missingResidues = {}  # do not invent missing loop coordinates
    fixer.findMissingAtoms()
    fixer.addMissingAtoms()

    ff = app.ForceField(eng["protein_forcefield"], eng["implicit_solvent"])
    mod = app.Modeller(fixer.topology, fixer.positions)
    # Replace amide H on newly split N-termini with proper N-terminal hydrogens
    # while leaving every internal PROPKA-assigned protonation state untouched.
    n_term_h = [
        a for ch in mod.topology.chains()
        for a in list(ch.residues())[0].atoms()
        if a.name in ("H", "H1", "H2", "H3")
    ]
    if n_term_h:
        mod.delete(n_term_h)
    mod.addHydrogens(ff, pH=ph)

    pos = mod.positions.value_in_unit(u.angstrom)
    long_bonds = [
        float(np.linalg.norm(np.array(pos[a1.index]) - np.array(pos[a2.index])))
        for a1, a2 in mod.topology.bonds()
        if float(np.linalg.norm(np.array(pos[a1.index]) - np.array(pos[a2.index]))) > 2.2
    ]
    if long_bonds:
        fail(f"{entry}: {len(long_bonds)} unphysical bond(s) > 2.2 A remain "
             f"(max {max(long_bonds):.2f} A)")
    return mod


def energies(ff, mod, cfg, threads: int) -> tuple[float, float, float]:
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
    plat = openmm.Platform.getPlatformByName("CPU")
    props = {"Threads": str(threads)}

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
            plat, props)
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


def _score_one_pose(task: tuple) -> dict:
    """Worker-safe single-pose MM-GBSA minimisation and energy evaluation."""
    entry_u, copy, drug, rank, poses_file_str, cfg, ph, threads = task
    RDLogger.DisableLog("rdApp.*")
    warnings.filterwarnings("ignore")
    eng, mini = cfg["engine"], cfg["minimisation"]
    entry = entry_u.lower()

    mols = Molecule.from_file(poses_file_str, file_format="SDF",
                              allow_undefined_stereo=True)
    mols = mols if isinstance(mols, list) else [mols]
    lig = mols[rank - 1]

    base = receptor_without_cofactor(entry, eng, ph)
    t0 = time.time()
    lig.assign_partial_charges(eng["ligand_charges"])
    gen = SMIRNOFFTemplateGenerator(
        molecules=lig, forcefield=eng["ligand_forcefield"])
    ff = app.ForceField(eng["protein_forcefield"], eng["implicit_solvent"])
    ff.registerTemplateGenerator(gen.generator)

    mod = app.Modeller(base.topology, base.positions)
    mod.add(lig.to_topology().to_openmm(), lig.conformers[0].to_openmm())

    system = ff.createSystem(
        mod.topology, nonbondedMethod=app.CutoffNonPeriodic,
        nonbondedCutoff=eng["nonbonded_cutoff_nm"] * u.nanometer,
        constraints=None,
        soluteDielectric=eng["solute_dielectric"],
        solventDielectric=eng["solvent_dielectric"])

    pos = np.array(mod.positions.value_in_unit(u.nanometer))
    lp = pos[-lig.n_atoms:]
    d = np.linalg.norm(pos[:, None, :] - lp[None, :, :], axis=2).min(1)
    far = np.where(d > mini["mobile_radius_nm"])[0]
    for i in far:
        system.setParticleMass(int(i), 0.0)

    plat = openmm.Platform.getPlatformByName("CPU")
    sim = app.Simulation(
        mod.topology, system,
        openmm.VerletIntegrator(0.001 * u.picoseconds),
        plat, {"Threads": str(threads)})
    sim.context.setPositions(mod.positions)
    sim.minimizeEnergy(maxIterations=mini["max_iterations"])
    state = sim.context.getState(getPositions=True, getEnergy=True)

    relaxed = app.Modeller(mod.topology, state.getPositions())
    e_c, e_r, e_l = energies(ff, relaxed, cfg, threads)
    dg = e_c - e_r - e_l
    del sim

    return {
        "entry": entry_u, "copy": copy, "drug": drug,
        "rank": rank,
        "mmgbsa_kcal_per_mol": round(dg, 2),
        "e_complex": round(e_c, 1), "e_receptor": round(e_r, 1),
        "e_ligand": round(e_l, 1),
        "mobile_atoms": int(len(pos) - len(far)),
        "seconds": round(time.time() - t0, 1),
    }


def main() -> None:
    RDLogger.DisableLog("rdApp.*")
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--only", help="one entry, e.g. 6io0")
    ap.add_argument("--max-poses", type=int, default=None,
                    help="stop after N poses per copy, for a quick check")
    ap.add_argument("--workers", type=int, default=1,
                    help="parallel worker processes (default 1)")
    args = ap.parse_args()

    with Run(STAGE, "11_mmgbsa", config="mmgbsa") as run:
        cfg = run.config
        ph = float(load_config("docking")["receptor"]["protonation"]["ph"])
        workers = max(1, int(args.workers))
        threads = max(1, (os.cpu_count() or 1) // workers)

        rows = list(csv.DictReader(
            (paths.TABLES / "validation_redock.csv").open(encoding="utf-8")))
        if not rows:
            fail("no validation_redock.csv. Run 03_redock.py first.")
        if args.only:
            rows = [r for r in rows if r["entry"].lower() == args.only.lower()]

        tasks: list[tuple] = []
        for r in rows:
            entry, copy = r["entry"].lower(), r["copy"]
            poses_file = WORK / f"{entry}_{copy}_poses_deposited.sdf"
            if not poses_file.exists():
                poses_file = SDF / f"{entry}_{copy}_poses_deposited.sdf"
            if not poses_file.exists():
                run.say(f"  {entry} {copy}: no poses, skipped")
                continue

            mols = Molecule.from_file(str(poses_file), file_format="SDF",
                                      allow_undefined_stereo=True)
            mols = mols if isinstance(mols, list) else [mols]
            if args.max_poses:
                mols = mols[: args.max_poses]
            for rank in range(1, len(mols) + 1):
                tasks.append((
                    r["entry"], copy, r["drug"], rank,
                    str(poses_file), cfg, ph, threads,
                ))

        if not tasks:
            fail("nothing scored.")

        run.say(f"scoring {len(tasks)} poses ({workers} worker(s), "
                f"{threads} OpenMM CPU thread(s)/worker)")
        if workers == 1:
            out = []
            for t in tasks:
                rec = _score_one_pose(t)
                out.append(rec)
                run.say(f"   {rec['entry']} {rec['copy']:<5s} rank {rec['rank']:>2}  "
                        f"dG {rec['mmgbsa_kcal_per_mol']:9.2f} kcal/mol  "
                        f"E_rec {rec['e_receptor']:9.1f}  [{rec['seconds']:.0f}s]")
        else:
            out = []
            with concurrent.futures.ProcessPoolExecutor(max_workers=workers) as ex:
                for rec in ex.map(_score_one_pose, tasks):
                    out.append(rec)
                    run.say(f"   {rec['entry']} {rec['copy']:<5s} rank {rec['rank']:>2}  "
                            f"dG {rec['mmgbsa_kcal_per_mol']:9.2f} kcal/mol  "
                            f"E_rec {rec['e_receptor']:9.1f}  [{rec['seconds']:.0f}s]")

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
