"""Stage 04, step 18b: local restrained OpenMM relaxation of steered Boltz-2 PoseBusters failures.

Tests whether the 16 raw PoseBusters failures in ``boltz_steered_ablation.csv``
are minor diffusion-packing steric overlaps that resolve under brief local
force-field minimization (Amber14 + OpenFF 2.2.1 + NAGL + GBn2, 300 iterations,
atoms > 1.0 nm from ligand frozen), or genuine structural incompatibilities.

Updates ``results/tables/boltz_steered_ablation.csv`` in place with
``steered_posebusters_relaxed``, ``relax_lig_rmsd_A``, and
``steered_pb_failures_relaxed``.

Usage::

    uv run python pipeline/04_screening/18b_relax_boltz_steered.py
"""

from __future__ import annotations

import csv
import sys
import tempfile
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
from posebusters import PoseBusters  # noqa: E402
from rdkit import Chem, RDLogger  # noqa: E402
from rdkit.Chem import AllChem  # noqa: E402

from tfm import paths  # noqa: E402
from tfm.run import Run, fail  # noqa: E402

RDLogger.DisableLog("rdApp.*")

STAGE = "04_screening"
ABLATION_CSV = paths.TABLES / "boltz_steered_ablation.csv"
COHORT_CSV = paths.TABLES / "phase2_cohort.csv"
REF_CHARGE = paths.TABLES / "library_reference_charge.csv"
PREDS_6IO0 = paths.INTERIM / "boltz_steered" / "predictions"
PREDS_8T7O = paths.INTERIM / "boltz_steered_8t7o" / "predictions"


def find_cif(pocket: str, rank: int, name: str) -> Path | None:
    base = PREDS_8T7O if pocket == "8t7o_X" else PREDS_6IO0
    clean = "".join(c if c.isalnum() else "_" for c in name.upper()).strip("_")
    while "__" in clean:
        clean = clean.replace("__", "_")
    cand = base / f"{rank:03d}_{clean}"
    if cand.exists():
        cifs = list(cand.glob("*_model_0.cif"))
        if cifs:
            return cifs[0]
    # Fallback search by name substring
    for d in base.iterdir():
        if d.is_dir() and clean in d.name.upper():
            cifs = list(d.glob("*_model_0.cif"))
            if cifs:
                return cifs[0]
    return None


def relax_one(cif_path: Path, smiles: str, threads: int = 8) -> tuple[str, float, str]:
    """Minimize Boltz-2 complex with OpenMM (mobile radius 1.0 nm) and re-check PoseBusters."""
    with tempfile.TemporaryDirectory() as td:
        work = Path(td)
        cif = app.PDBxFile(str(cif_path))

        # 1. Extract chain E ligand, assign bond orders from template SMILES, add H
        lig_mod = app.Modeller(cif.topology, cif.positions)
        lig_mod.delete([c for c in lig_mod.topology.chains() if c.id != "E"])
        lig_pdb = work / "lig_raw.pdb"
        with lig_pdb.open("w", encoding="utf-8") as fh:
            app.PDBFile.writeFile(lig_mod.topology, lig_mod.positions, fh, keepIds=True)

        raw_mol = Chem.MolFromPDBFile(str(lig_pdb), removeHs=True, sanitize=False)
        tmpl = Chem.MolFromSmiles(smiles)
        if raw_mol is None or tmpl is None:
            return "not_assessed", -1.0, "rdkit_load_failed"
        try:
            fixed = AllChem.AssignBondOrdersFromTemplate(tmpl, raw_mol)
        except Exception as exc:
            return "not_assessed", -1.0, f"bond_order:{str(exc)[:40]}"
        fixed_h = Chem.AddHs(fixed, addCoords=True)
        lig_in_sdf = work / "lig_in.sdf"
        w = Chem.SDWriter(str(lig_in_sdf))
        w.write(fixed_h)
        w.close()

        # 2. Extract protein chains A + B and add missing C-terminal OXT via PDBFixer
        prot_mod = app.Modeller(cif.topology, cif.positions)
        prot_mod.delete([c for c in prot_mod.topology.chains() if c.id not in ("A", "B")])
        prot_raw = work / "prot_raw.pdb"
        with prot_raw.open("w", encoding="utf-8") as fh:
            app.PDBFile.writeFile(prot_mod.topology, prot_mod.positions, fh, keepIds=True)
        fixer = PDBFixer(filename=str(prot_raw))
        fixer.missingResidues = {}
        fixer.findMissingAtoms()
        fixer.addMissingAtoms()
        prot_mod = app.Modeller(fixer.topology, fixer.positions)

        lig_off = Molecule.from_file(str(lig_in_sdf), file_format="SDF", allow_undefined_stereo=True)
        if isinstance(lig_off, list):
            lig_off = lig_off[0]
        lig_off.assign_partial_charges("openff-gnn-am1bcc-1.0.0.pt")
        gen = SMIRNOFFTemplateGenerator(molecules=lig_off, forcefield="openff-2.2.1")
        ff = app.ForceField("amber14-all.xml", "implicit/gbn2.xml")
        ff.registerTemplateGenerator(gen.generator)

        prot_mod.addHydrogens(ff, pH=7.1)
        n_prot_atoms = prot_mod.topology.getNumAtoms()

        cplx = app.Modeller(prot_mod.topology, prot_mod.positions)
        cplx.add(lig_off.to_topology().to_openmm(), lig_off.conformers[0].to_openmm())

        system = ff.createSystem(
            cplx.topology,
            nonbondedMethod=app.CutoffNonPeriodic,
            nonbondedCutoff=1.2 * u.nanometer,
            constraints=None,
            soluteDielectric=1.0,
            solventDielectric=78.5,
        )

        pos_nm = np.array(cplx.positions.value_in_unit(u.nanometer))
        lp_before = pos_nm[n_prot_atoms:]
        d = np.linalg.norm(pos_nm[:, None, :] - lp_before[None, :, :], axis=2).min(1)
        for i in np.where(d > 1.0)[0]:
            system.setParticleMass(int(i), 0.0)

        sim = app.Simulation(
            cplx.topology,
            system,
            openmm.VerletIntegrator(0.001 * u.picoseconds),
            openmm.Platform.getPlatformByName("CPU"),
            {"Threads": str(threads)},
        )
        sim.context.setPositions(cplx.positions)
        sim.minimizeEnergy(maxIterations=300)
        new_pos = sim.context.getState(getPositions=True).getPositions()
        del sim

        # Compute heavy-atom ligand RMSD before vs. after relaxation
        new_nm = np.array(new_pos.value_in_unit(u.nanometer))
        heavy_idx = [
            i for i, a in enumerate(lig_off.atoms) if a.atomic_number > 1
        ]
        lp_after = new_nm[n_prot_atoms:]
        rmsd_A = float(
            np.sqrt(np.mean(np.sum((lp_after[heavy_idx] - lp_before[heavy_idx]) ** 2, axis=1))) * 10.0
        )

        # Write relaxed protein PDB (heavy atoms + H) and relaxed ligand SDF
        rec_out = app.Modeller(cplx.topology, new_pos)
        rec_out.delete(list(cplx.topology.residues())[-1:])
        prot_pdb = work / "prot_relaxed.pdb"
        with prot_pdb.open("w", encoding="utf-8") as fh:
            app.PDBFile.writeFile(rec_out.topology, rec_out.positions, fh, keepIds=True)

        # Update RDKit conformer coordinates from relaxed ligand positions
        conf = fixed_h.GetConformer()
        lp_ang = lp_after * 10.0
        for i in range(fixed_h.GetNumAtoms()):
            conf.SetAtomPosition(i, (float(lp_ang[i, 0]), float(lp_ang[i, 1]), float(lp_ang[i, 2])))
        lig_out_sdf = work / "lig_relaxed.sdf"
        w = Chem.SDWriter(str(lig_out_sdf))
        w.write(Chem.RemoveHs(fixed_h))
        w.close()

        buster = PoseBusters(config="dock")
        df = buster.bust([str(lig_out_sdf)], None, str(prot_pdb))
        row = df.iloc[0]
        failed = [c for c in df.columns if isinstance(row[c], (bool, np.bool_)) and not bool(row[c])]
        if not failed:
            return "pass", round(rmsd_A, 3), ""
        return "fail", round(rmsd_A, 3), "; ".join(failed)


def main() -> None:
    with Run(STAGE, "18b_relax_boltz_steered") as run:
        if not ABLATION_CSV.exists():
            fail(f"missing {ABLATION_CSV}")
        smiles_map = {
            r["pref_name"].strip().upper(): r["reference_smiles"].strip()
            for r in csv.DictReader(COHORT_CSV.open(encoding="utf-8"))
        }
        for r in csv.DictReader(REF_CHARGE.open(encoding="utf-8")):
            if r["pref_name"].strip().upper() == "ENASIDENIB":
                smiles_map["ENASIDENIB"] = r["reference_smiles"].strip()
                break

        rows = list(csv.DictReader(ABLATION_CSV.open(encoding="utf-8")))
        n_raw_pass = 0
        n_relaxed_pass = 0

        for r in rows:
            name = r["pref_name"].strip()
            if r["steered_posebusters_raw"] == "pass":
                r["steered_posebusters_relaxed"] = "pass"
                r["relax_lig_rmsd_A"] = "0.0"
                r["steered_pb_failures_relaxed"] = ""
                n_raw_pass += 1
                n_relaxed_pass += 1
                continue

            cif = find_cif(r["steered_pocket"], int(r["consensus_site_rank"]), name)
            smi = smiles_map.get(name.upper(), "")
            if cif is None or not smi:
                r["steered_posebusters_relaxed"] = "not_assessed"
                r["relax_lig_rmsd_A"] = ""
                r["steered_pb_failures_relaxed"] = "missing_cif_or_smiles"
                continue

            try:
                st, rmsd_A, failed = relax_one(cif, smi, threads=8)
            except Exception as exc:
                st, rmsd_A, failed = "not_assessed", -1.0, str(exc)[:60]

            r["steered_posebusters_relaxed"] = st
            r["relax_lig_rmsd_A"] = f"{rmsd_A:.3f}" if rmsd_A >= 0 else ""
            r["steered_pb_failures_relaxed"] = failed
            if st == "pass":
                n_relaxed_pass += 1
            run.say(f"  {name:18s} ({r['steered_pocket']}): raw=fail -> relaxed={st:12s} (RMSD={r['relax_lig_rmsd_A']:>5s} A) {failed}")

        fields = list(rows[0].keys())
        with ABLATION_CSV.open("w", newline="", encoding="utf-8") as fh:
            w = csv.DictWriter(fh, fieldnames=fields)
            w.writeheader()
            w.writerows(rows)

        run.say(f"\nPoseBusters pass rate: {n_raw_pass}/{len(rows)} raw -> {n_relaxed_pass}/{len(rows)} after 300-step OpenMM relaxation")


if __name__ == "__main__":
    main()
