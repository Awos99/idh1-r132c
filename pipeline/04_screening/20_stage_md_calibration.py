"""Stage 04, step 20: stage a 1-complex explicit-solvent OpenMM MD calibration bundle (Step 2.2a).

Prepares a self-contained bundle for **olutasidenib (#1 positive control)** in
``6u4j_A`` (using the exact winning docked pose and prepared receptor) to run a
10-minute GPU throughput calibration on Vast.ai (~$0.08 on 1x RTX 4090/5090).

The remote benchmark script:
  1. Builds the full explicit-solvent system (Amber14 + TIP3P-FB + 0.15 M NaCl
     + OpenFF 2.2.1 / NAGL for olutasidenib, 1.0 nm box padding, ~140k atoms).
  2. Minimises, equilibrates briefly (20 ps NVT), and runs a timed 0.5 ns
     NPT production benchmark with 4 fs Hydrogen Mass Repartitioning (HMR).
  3. Reports exact total atom count, measured ``ns/day``, and exact projected
     GPU-hours for 22x50 ns, 22x25 ns, and 13x25 ns cohorts before any full MD
     budget is committed.

Packs ``data/interim/md_calibration/md_cal_bundle.tar.gz``.

Usage::

    uv run python pipeline/04_screening/20_stage_md_calibration.py
"""

from __future__ import annotations

import shutil
import sys
import tarfile
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "src"))

from rdkit import Chem  # noqa: E402

from tfm import paths  # noqa: E402
from tfm.run import Run, fail  # noqa: E402

STAGE = "04_screening"
RECEPTOR_PDB = paths.INTERIM / "docking" / "receptors" / "6u4j_A.pdb"
POSE_SDF = paths.INTERIM / "docking" / "screen" / "poses" / "CHEMBL4297610_p0_s0_6u4j_A.sdf"

WORK = paths.INTERIM / "md_calibration"
STAGE_DIR = WORK / "stage"
TAR_OUT = WORK / "md_cal_bundle.tar.gz"

REMOTE_PY = r'''"""1-complex explicit-solvent OpenMM MD calibration benchmark (IDH1 dimer + olutasidenib)."""
from __future__ import annotations

import io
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


def main() -> None:
    t_start = time.time()
    rec_pdb = Path("6u4j_A.pdb")
    lig_sdf = Path("olutasidenib_pose1.sdf")

    print("1. Parameterising ligand (OpenFF 2.2.1 + NAGL)...", flush=True)
    lig = Molecule.from_file(str(lig_sdf), file_format="SDF", allow_undefined_stereo=True)
    if isinstance(lig, list):
        lig = lig[0]
    lig.assign_partial_charges("openff-gnn-am1bcc-1.0.0.pt")
    gen = SMIRNOFFTemplateGenerator(molecules=lig, forcefield="openff-2.2.1")

    ff = app.ForceField("amber14-all.xml", "amber14/tip3pfb.xml")
    ff.registerTemplateGenerator(gen.generator)

    print("2. Preparing receptor + adding hydrogens (pH 7.1)...", flush=True)
    fixer = PDBFixer(pdbfile=io.StringIO(split_pdb_at_breaks(rec_pdb)))
    fixer.missingResidues = {}
    fixer.findMissingAtoms()
    fixer.addMissingAtoms()
    mod = app.Modeller(fixer.topology, fixer.positions)
    # Strip existing hydrogens so addHydrogens produces clean Amber14 templates
    mod.delete([a for a in mod.topology.atoms() if a.element == app.element.hydrogen])
    mod.addHydrogens(ff, pH=7.1)
    mod.add(lig.to_topology().to_openmm(), lig.conformers[0].to_openmm())

    print("3. Solvating in TIP3P-FB water box (1.0 nm padding, 0.15 M NaCl)...", flush=True)
    mod.addSolvent(ff, model="tip3p", padding=1.0 * u.nanometer, ionicStrength=0.15 * u.molar)
    n_atoms = mod.topology.getNumAtoms()
    print(f"   Total solvated system: {n_atoms:,} atoms", flush=True)

    print("4. Creating PME + 4 fs HMR OpenMM system on CUDA...", flush=True)
    system = ff.createSystem(
        mod.topology,
        nonbondedMethod=app.PME,
        nonbondedCutoff=1.0 * u.nanometer,
        constraints=app.HBonds,
        hydrogenMass=1.5 * u.amu,
    )
    system.addForce(openmm.MonteCarloBarostat(1.0 * u.bar, 300.0 * u.kelvin))
    integrator = openmm.LangevinMiddleIntegrator(300.0 * u.kelvin, 1.0 / u.picosecond, 0.004 * u.picoseconds)
    plat = openmm.Platform.getPlatformByName("CUDA")
    sim = app.Simulation(mod.topology, system, integrator, plat, {"Precision": "mixed"})
    sim.context.setPositions(mod.positions)

    print("5. Minimising energy (500 steps) + 20 ps NVT warmup...", flush=True)
    sim.minimizeEnergy(maxIterations=500)
    sim.context.setVelocitiesToTemperature(300.0 * u.kelvin)
    sim.step(5000)  # 20 ps warmup

    print("6. Running timed 0.4 ns (100,000 steps) NPT benchmark...", flush=True)
    t0 = time.time()
    sim.step(100000)  # 0.4 ns at 4 fs
    sim.context.getState(getEnergy=True)
    dt = time.time() - t0
    ns_per_day = (0.4 / dt) * 86400.0

    print(f"   0.4 ns completed in {dt:.2f} s -> {ns_per_day:.1f} ns/day", flush=True)
    for label, total_ns in [("22x50ns (1100ns)", 1100), ("22x25ns (550ns)", 550), ("13x25ns (325ns)", 325)]:
        gpu_h = (total_ns / ns_per_day) * 24.0
        print(f"   Projected {label:18s}: {gpu_h:6.1f} GPU-hours", flush=True)
    print(f"ALLDONE EXIT=0 ATOMS={n_atoms} NS_PER_DAY={ns_per_day:.2f} SECONDS={int(time.time()-t_start)}", flush=True)


if __name__ == "__main__":
    main()
'''

RUN_SH = """#!/usr/bin/env bash
set -u
cd /root/md_cal
python3 md_calibrate.py > /root/md_cal/runall.log 2>&1
rc=$?
if ! grep -q "ALLDONE" /root/md_cal/runall.log; then
  echo "ALLDONE EXIT=$rc ATOMS=0 NS_PER_DAY=0" >> /root/md_cal/runall.log
fi
"""


def main() -> None:
    with Run(STAGE, "20_stage_md_calibration") as run:
        if not RECEPTOR_PDB.exists() or not POSE_SDF.exists():
            fail("missing 6u4j_A.pdb or olutasidenib pose SDF")
        if STAGE_DIR.exists():
            shutil.rmtree(STAGE_DIR)
        paths.ensure(STAGE_DIR)

        shutil.copy2(RECEPTOR_PDB, STAGE_DIR / "6u4j_A.pdb")
        suppl = Chem.SDMolSupplier(str(POSE_SDF), removeHs=False, sanitize=True)
        mol = suppl[0]
        if mol is None:
            fail(f"failed to load pose 1 from {POSE_SDF}")
        w = Chem.SDWriter(str(STAGE_DIR / "olutasidenib_pose1.sdf"))
        w.write(mol)
        w.close()

        (STAGE_DIR / "md_calibrate.py").write_text(REMOTE_PY, encoding="utf-8")
        rsh = STAGE_DIR / "run_cal.sh"
        rsh.write_text(RUN_SH, encoding="utf-8")
        rsh.chmod(0o755)

        with tarfile.open(TAR_OUT, "w:gz") as tf:
            tf.add(STAGE_DIR, arcname=".")
        run.say(f"packed {TAR_OUT} ({TAR_OUT.stat().st_size / 1024:.1f} KiB)")


if __name__ == "__main__":
    main()
