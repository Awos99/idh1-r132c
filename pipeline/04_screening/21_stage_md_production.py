"""Stage 04, step 21: stage the 22-complex explicit-solvent OpenMM MD production bundle (Step 2.2b).

Packages all 22 locked complexes from ``results/tables/phase2_cohort.csv``
(3 approved controls, 15 primary blind GO2 oral candidates, 4 labelled secondary
paediatric sub-12 candidates), validates every ligand locally with RDKit and
OpenFF 2.2.1 + NAGL before packing, and builds a self-contained multi-GPU bundle
at ``data/interim/md_production/md_prod_bundle.tar.gz``.

Remote protocol per complex (OpenMM 8.6 CUDA, 4 fs HMR):
  1. Amber14 protein + OpenFF 2.2.1 (NAGL AM1-BCC) ligand + TIP3P-FB water
     (1.0 nm padding, 0.15 M NaCl), PME 1.0 nm cutoff, mixed precision.
  2. Energy minimisation (up to 2,000 steps) with 5 kcal/mol/A^2 heavy-atom
     restraints.
  3. 100 ps NVT warmup (2 fs timestep, 300 K, 5 kcal/mol/A^2 heavy-atom
     restraints).
  4. 400 ps NPT equilibration (4 fs HMR, 300 K / 1 bar, 1 kcal/mol/A^2
     heavy-atom restraints).
  5. 25.0 ns unrestrained NPT production (4 fs HMR, 6,250,000 steps):
     - Solute-only trajectory ``traj_solute.dcd`` (500 frames, every 50 ps)
     - Solute topology ``solute_top.pdb``
     - Per-frame thermodynamics ``prod_log.csv``
     - Portable continuation files ``system.xml.gz`` + ``state_25ns.xml.gz``
       so any subset or all 22 can be seamlessly extended 25 -> 50 ns later.

Usage::

    uv run python pipeline/04_screening/21_stage_md_production.py
"""

from __future__ import annotations

import csv
import json
import shutil
import sys
import tarfile
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "src"))

from openff.toolkit import Molecule  # noqa: E402
from rdkit import Chem  # noqa: E402

from tfm import paths  # noqa: E402
from tfm.run import Run, fail  # noqa: E402

STAGE = "04_screening"
COHORT_CSV = paths.TABLES / "phase2_cohort.csv"
RECEPTOR_DIR = paths.INTERIM / "docking" / "receptors"
POSE_DIR = paths.INTERIM / "docking" / "screen" / "poses"

WORK = paths.INTERIM / "md_production"
STAGE_DIR = WORK / "stage"
TAR_OUT = WORK / "md_prod_bundle.tar.gz"

REMOTE_RUN_ONE = r'''"""Run 25 ns explicit-solvent OpenMM MD for one complex from manifest.json."""
from __future__ import annotations

import csv
import gzip
import io
import json
import sys
import time
import warnings
from pathlib import Path

warnings.filterwarnings("ignore")

import numpy as np
import openmm
import openmm.app as app
import openmm.unit as u
from openff.toolkit import Molecule
from openmmforcefields.generators import SMIRNOFFTemplateGenerator
from pdbfixer import PDBFixer


class SoluteDCDReporter:
    """Writes only protein+ligand coordinates to DCD so output stays compact."""

    def __init__(self, path: Path, report_interval: int, solute_topology: app.Topology, n_solute: int) -> None:
        self._reportInterval = report_interval
        self._n_solute = n_solute
        self._fh = open(path, "wb")
        self._dcd = app.DCDFile(self._fh, solute_topology, dt=0.004 * u.picoseconds, interval=report_interval)

    def describeNextReport(self, simulation: app.Simulation):
        steps = self._reportInterval - simulation.currentStep % self._reportInterval
        return {"steps": steps, "periodic": True, "include": ["positions"]}

    def report(self, simulation: app.Simulation, state: openmm.State) -> None:
        pos = state.getPositions()[: self._n_solute]
        box = state.getPeriodicBoxVectors()
        self._dcd.writeModel(pos, periodicBoxVectors=box)

    def close(self) -> None:
        if not self._fh.closed:
            self._fh.close()


def split_pdb_at_breaks(pdb_path: Path) -> str:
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
            gap = (
                chain != prev_chain
                or resseq != prev_resseq + 1
                or (prev_c is not None and n_xyz is not None and float(np.linalg.norm(n_xyz - prev_c)) > 2.0)
            )
            if gap:
                out.append("TER\n")
        out.extend(res_lines)
        prev_chain, prev_resseq, prev_c = chain, resseq, c_xyz

    for ln in pdb_path.read_text(encoding="utf-8").splitlines(keepends=True):
        if ln.startswith(("ATOM  ", "HETATM")):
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
            out.append("TER\n")
            prev_chain = prev_resseq = prev_c = None
    flush()
    out.append("END\n")
    return "".join(out)


def add_restraint_force(system: openmm.System, positions, heavy_indices: list[int], k_kj: float) -> openmm.CustomExternalForce:
    restraint = openmm.CustomExternalForce("0.5 * k_pos * periodicdistance(x, y, z, x0, y0, z0)^2")
    restraint.addGlobalParameter("k_pos", k_kj)
    restraint.addPerParticleParameter("x0")
    restraint.addPerParticleParameter("y0")
    restraint.addPerParticleParameter("z0")
    for idx in heavy_indices:
        p = positions[idx].value_in_unit(u.nanometer)
        restraint.addParticle(idx, [p[0], p[1], p[2]])
    system.addForce(restraint)
    return restraint


def run_complex(entry: dict) -> None:
    cid = entry["id"]
    out_dir = Path("out") / cid
    done_path = out_dir / "done.json"
    if done_path.exists():
        print(f"[{cid}] already completed, skipping.", flush=True)
        return
    out_dir.mkdir(parents=True, exist_ok=True)
    t_start = time.time()

    rec_pdb = Path("receptors") / f"{entry['region']}.pdb"
    lig_sdf = Path("ligands") / f"{cid}.sdf"

    print(f"[{cid}] ({entry['pref_name']} in {entry['region']}) 1/5 parameterising ligand...", flush=True)
    lig = Molecule.from_file(str(lig_sdf), file_format="SDF", allow_undefined_stereo=True)
    if isinstance(lig, list):
        lig = lig[0]
    lig.assign_partial_charges("openff-gnn-am1bcc-1.0.0.pt")
    gen = SMIRNOFFTemplateGenerator(molecules=lig, forcefield="openff-2.2.1")

    ff = app.ForceField("amber14-all.xml", "amber14/tip3pfb.xml")
    ff.registerTemplateGenerator(gen.generator)

    print(f"[{cid}] 2/5 building receptor + ligand + TIP3P-FB solvent...", flush=True)
    fixer = PDBFixer(pdbfile=io.StringIO(split_pdb_at_breaks(rec_pdb)))
    fixer.missingResidues = {}
    fixer.findMissingAtoms()
    fixer.addMissingAtoms()
    mod = app.Modeller(fixer.topology, fixer.positions)
    mod.delete([a for a in mod.topology.atoms() if a.element == app.element.hydrogen])
    mod.addHydrogens(ff, pH=7.1)
    n_protein = mod.topology.getNumAtoms()

    mod.add(lig.to_topology().to_openmm(), lig.conformers[0].to_openmm())
    n_solute = mod.topology.getNumAtoms()
    n_ligand = n_solute - n_protein

    # Save solute-only topology + starting coordinates before solvation
    solute_pdb_path = out_dir / "solute_top.pdb"
    with open(solute_pdb_path, "w", encoding="utf-8") as fh:
        app.PDBFile.writeFile(mod.topology, mod.positions, fh, keepIds=True)
    solute_topology = app.PDBFile(str(solute_pdb_path)).topology
    heavy_indices = [
        a.index for a in mod.topology.atoms()
        if a.element is not None and a.element != app.element.hydrogen
    ]

    mod.addSolvent(ff, model="tip3p", padding=1.0 * u.nanometer, ionicStrength=0.15 * u.molar)
    n_total = mod.topology.getNumAtoms()
    print(f"[{cid}]    atoms: protein={n_protein}, ligand={n_ligand}, total={n_total:,}", flush=True)

    # --- Stage 1: Minimisation + 100 ps NVT (2 fs, k=5 kcal/mol/A^2 = 2092 kJ/mol/nm^2) ---
    print(f"[{cid}] 3/5 minimisation + 100 ps NVT warmup (2 fs)...", flush=True)
    sys_nvt = ff.createSystem(
        mod.topology,
        nonbondedMethod=app.PME,
        nonbondedCutoff=1.0 * u.nanometer,
        constraints=app.HBonds,
        hydrogenMass=1.5 * u.amu,
    )
    add_restraint_force(sys_nvt, mod.positions, heavy_indices, 2092.0)
    int_nvt = openmm.LangevinMiddleIntegrator(300.0 * u.kelvin, 1.0 / u.picosecond, 0.002 * u.picoseconds)
    plat = openmm.Platform.getPlatformByName("CUDA")
    sim_nvt = app.Simulation(mod.topology, sys_nvt, int_nvt, plat, {"Precision": "mixed"})
    sim_nvt.context.setPositions(mod.positions)
    sim_nvt.minimizeEnergy(maxIterations=2000)
    sim_nvt.context.setVelocitiesToTemperature(300.0 * u.kelvin)
    sim_nvt.step(50000)  # 100 ps at 2 fs
    state_nvt = sim_nvt.context.getState(getPositions=True, getVelocities=True)
    del sim_nvt, int_nvt, sys_nvt

    # --- Stage 2: 400 ps NPT equilibration (4 fs HMR, k=1 kcal/mol/A^2 = 418.4 kJ/mol/nm^2) ---
    print(f"[{cid}] 4/5 400 ps NPT equilibration (4 fs HMR)...", flush=True)
    sys_npt = ff.createSystem(
        mod.topology,
        nonbondedMethod=app.PME,
        nonbondedCutoff=1.0 * u.nanometer,
        constraints=app.HBonds,
        hydrogenMass=1.5 * u.amu,
    )
    add_restraint_force(sys_npt, mod.positions, heavy_indices, 418.4)
    sys_npt.addForce(openmm.MonteCarloBarostat(1.0 * u.bar, 300.0 * u.kelvin, 25))
    int_npt = openmm.LangevinMiddleIntegrator(300.0 * u.kelvin, 1.0 / u.picosecond, 0.004 * u.picoseconds)
    sim = app.Simulation(mod.topology, sys_npt, int_npt, plat, {"Precision": "mixed"})
    sim.context.setPositions(state_nvt.getPositions())
    sim.context.setVelocities(state_nvt.getVelocities())
    sim.context.setPeriodicBoxVectors(*state_nvt.getPeriodicBoxVectors())
    sim.step(100000)  # 400 ps at 4 fs

    # --- Stage 3: 25.0 ns unrestrained NPT production (4 fs HMR, 6,250,000 steps) ---
    sim.context.setParameter("k_pos", 0.0)
    sim.currentStep = 0
    sim.context.setTime(0.0 * u.picoseconds)

    dcd_rep = SoluteDCDReporter(out_dir / "traj_solute.dcd", 12500, solute_topology, n_solute)
    log_rep = app.StateDataReporter(
        str(out_dir / "prod_log.csv"),
        12500,
        step=True,
        time=True,
        potentialEnergy=True,
        kineticEnergy=True,
        temperature=True,
        volume=True,
        density=True,
        speed=True,
    )
    sim.reporters.append(dcd_rep)
    sim.reporters.append(log_rep)

    print(f"[{cid}] 5/5 25.0 ns NPT production (5 x 5 ns chunks)...", flush=True)
    t_prod = time.time()
    for chunk in range(1, 6):
        sim.step(1250000)  # 5.0 ns
        elapsed = time.time() - t_prod
        done_ns = chunk * 5.0
        ns_day = (done_ns / elapsed) * 86400.0
        st = sim.context.getState(getEnergy=True)
        epot = st.getPotentialEnergy().value_in_unit(u.kilojoules_per_mole)
        print(f"[{cid}]    {done_ns:4.1f}/25.0 ns  speed={ns_day:5.1f} ns/day  Epot={epot:.0f} kJ/mol", flush=True)

    prod_dt = time.time() - t_prod
    ns_per_day = (25.0 / prod_dt) * 86400.0
    dcd_rep.close()

    # Save portable XML system + 25 ns state for optional seamless 25 -> 50 ns continuation
    with gzip.open(out_dir / "system.xml.gz", "wt", encoding="utf-8") as fh:
        fh.write(openmm.XmlSerializer.serialize(sys_npt))
    final_state = sim.context.getState(
        getPositions=True,
        getVelocities=True,
        getEnergy=True,
        getParameters=True,
    )
    with gzip.open(out_dir / "state_25ns.xml.gz", "wt", encoding="utf-8") as fh:
        fh.write(openmm.XmlSerializer.serialize(final_state))

    summary = {
        "id": cid,
        "pref_name": entry["pref_name"],
        "cohort": entry["cohort"],
        "region": entry["region"],
        "n_protein_atoms": n_protein,
        "n_ligand_atoms": n_ligand,
        "n_solute_atoms": n_solute,
        "n_total_atoms": n_total,
        "production_ns": 25.0,
        "frames": 500,
        "prod_seconds": round(prod_dt, 1),
        "total_seconds": round(time.time() - t_start, 1),
        "ns_per_day": round(ns_per_day, 2),
        "final_epot_kj_mol": round(final_state.getPotentialEnergy().value_in_unit(u.kilojoules_per_mole), 1),
        "status": "ok",
    }
    done_path.write_text(json.dumps(summary, indent=2) + "\n", encoding="utf-8")
    print(f"[{cid}] DONE in {summary['total_seconds']:.0f}s ({ns_per_day:.1f} ns/day)", flush=True)


def main() -> None:
    if len(sys.argv) != 2:
        sys.exit("Usage: python run_one_md.py <complex_id>")
    cid = sys.argv[1]
    manifest = json.loads(Path("manifest.json").read_text(encoding="utf-8"))
    by_id = {row["id"]: row for row in manifest}
    if cid not in by_id:
        sys.exit(f"Unknown complex id: {cid}")
    run_complex(by_id[cid])


if __name__ == "__main__":
    main()
'''

LAUNCH_SH = r'''#!/usr/bin/env bash
set -u
cd /root/md_prod
mkdir -p logs out

PY=/root/md_env/bin/python
N_GPUS=$(nvidia-smi -L | wc -l)
echo "Launching 22-complex 25 ns MD across ${N_GPUS} GPUs at $(date -u +%FT%TZ)" > runall.log

# Populate dynamic queue with any complex missing out/<id>/done.json
rm -f queue.txt queue.lock
while IFS= read -r cid; do
  if [ ! -f "out/${cid}/done.json" ]; then
    echo "$cid" >> queue.txt
  fi
done < order.txt
touch queue.txt

worker() {
  local gpu=$1
  while true; do
    local cid=""
    cid=$(flock queue.lock bash -c '
      if [ -s queue.txt ]; then
        head -n 1 queue.txt
        tail -n +2 queue.txt > queue.tmp && mv queue.tmp queue.txt
      fi
    ')
    if [ -z "$cid" ]; then
      echo "[GPU ${gpu}] queue empty at $(date -u +%FT%TZ)" >> runall.log
      break
    fi
    echo "[GPU ${gpu}] START ${cid} at $(date -u +%FT%TZ)" >> runall.log
    CUDA_VISIBLE_DEVICES=${gpu} "${PY}" run_one_md.py "${cid}" > "logs/${cid}.log" 2>&1
    rc=$?
    echo "[GPU ${gpu}] END   ${cid} rc=${rc} at $(date -u +%FT%TZ)" >> runall.log
  done
}

t0=$(date +%s)
pids=()
for ((g=0; g<N_GPUS; g++)); do
  worker "$g" &
  pids+=($!)
done
for pid in "${pids[@]}"; do
  wait "$pid"
done

t1=$(date +%s)
elapsed=$((t1 - t0))
completed=$(find out -name done.json | wc -l)
failed=$((22 - completed))
echo "ALLDONE COMPLETED=${completed}/22 FAILED=${failed} SECONDS=${elapsed}" >> runall.log
'''


def main() -> None:
    with Run(STAGE, "21_stage_md_production") as run:
        if not COHORT_CSV.exists():
            fail(f"missing {COHORT_CSV}")
        with open(COHORT_CSV, newline="", encoding="utf-8") as fh:
            rows = list(csv.DictReader(fh))
        if len(rows) != 22:
            fail(f"expected 22 cohort rows, got {len(rows)}")

        if STAGE_DIR.exists():
            shutil.rmtree(STAGE_DIR)
        paths.ensure(STAGE_DIR / "receptors")
        paths.ensure(STAGE_DIR / "ligands")

        manifest: list[dict] = []
        regions_needed: set[str] = set()

        for row in rows:
            cid = row["parent_chembl_id"]
            lib_id = row["valid_library_id"]
            region = row["best_region"]
            pose_rank = int(row["valid_pose_rank"])
            regions_needed.add(region)

            sdf_in = POSE_DIR / f"{lib_id}_{region}.sdf"
            if not sdf_in.exists():
                fail(f"missing pose SDF: {sdf_in}")

            suppl = Chem.SDMolSupplier(str(sdf_in), removeHs=False, sanitize=True)
            mol = suppl[pose_rank - 1]
            if mol is None:
                suppl2 = Chem.SDMolSupplier(str(sdf_in), removeHs=False, sanitize=False)
                mol = suppl2[pose_rank - 1]
                if mol is None:
                    fail(f"failed to load pose {pose_rank} from {sdf_in}")
                Chem.SanitizeMol(mol)

            sdf_out = STAGE_DIR / "ligands" / f"{cid}.sdf"
            w = Chem.SDWriter(str(sdf_out))
            w.write(mol)
            w.close()

            # Pre-flight OpenFF + NAGL validation locally so 0 ligands fail on remote GPUs
            off_mol = Molecule.from_file(str(sdf_out), file_format="SDF", allow_undefined_stereo=True)
            if isinstance(off_mol, list):
                off_mol = off_mol[0]
            off_mol.assign_partial_charges("openff-gnn-am1bcc-1.0.0.pt")

            manifest.append(
                {
                    "id": cid,
                    "pref_name": row["pref_name"],
                    "cohort": row["cohort"],
                    "consensus_site_rank": int(row["consensus_site_rank"]),
                    "valid_library_id": lib_id,
                    "region": region,
                    "valid_pose_rank": pose_rank,
                    "n_atoms_lig": off_mol.n_atoms,
                }
            )
            run.say(f"validated {cid:14s} ({row['pref_name']:14s}) in {region} pose={pose_rank} ({off_mol.n_atoms} atoms)")

        for region in sorted(regions_needed):
            src = RECEPTOR_DIR / f"{region}.pdb"
            if not src.exists():
                fail(f"missing receptor PDB: {src}")
            shutil.copy2(src, STAGE_DIR / "receptors" / f"{region}.pdb")

        (STAGE_DIR / "manifest.json").write_text(json.dumps(manifest, indent=2) + "\n", encoding="utf-8")
        (STAGE_DIR / "order.txt").write_text("\n".join(m["id"] for m in manifest) + "\n", encoding="utf-8")
        (STAGE_DIR / "run_one_md.py").write_text(REMOTE_RUN_ONE, encoding="utf-8")
        lsh = STAGE_DIR / "launch_md.sh"
        lsh.write_text(LAUNCH_SH, encoding="utf-8")
        lsh.chmod(0o755)

        with tarfile.open(TAR_OUT, "w:gz") as tf:
            tf.add(STAGE_DIR, arcname=".")
        run.say(f"packed {TAR_OUT} ({TAR_OUT.stat().st_size / 1024:.1f} KiB) for {len(manifest)} complexes")


if __name__ == "__main__":
    main()
