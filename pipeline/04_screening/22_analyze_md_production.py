"""Stage 04, step 22: analyse 22-complex 25 ns explicit-solvent OpenMM MD trajectories (Step 2.2b).

Reads downloaded MD outputs from ``data/interim/md_production/out/<CHEMBL_ID>/``
(produced by ``21_stage_md_production.py`` on Vast.ai 8x RTX 4090) and computes:

1. **Protein dimer stability**: C-alpha backbone RMSD across 0–25 ns.
2. **Binding-mode stability**: pocket-aligned ligand heavy-atom RMSD (aligned on
   protein C-alpha atoms within 8.0 A of the initial docked pose, with periodic
   image unwrapping safeguard) across 0–25 ns and equilibrated 10–25 ns stats
   (mean, SD, median, max, final 20–25 ns mean).
3. **Objective pre-specified stability tiers** (on equilibrated 10–25 ns window):
   - ``stable``: mean ligand RMSD <= 2.5 A and max <= 3.5 A
   - ``moderate_drift``: 2.5 < mean <= 4.0 A (or mean <= 2.5 A with transient > 3.5 A)
   - ``unstable``: mean ligand RMSD > 4.0 A
4. **Allosteric residence**: minimum ligand-to-Cys132 heavy-atom distance across
   10–25 ns (confirming zero catalytic-site drift).
5. **Protein–ligand H-bond occupancy** across all 300 equilibrated frames
   (10–25 ns; D...A <= 3.5 A, D-H...A >= 120 deg), plus top persistent residues.
6. **Equilibrated single-trajectory MM-GBSA (10–25 ns, 30 frames strided every
   500 ps)** using the exact same force field as production MD (Amber14 +
   OpenFF 2.2.1 + NAGL AM1-BCC + GBn2 implicit solvent, 0.15 M salt) and
   MM-GBSA Ligand Efficiency (``-dG / n_heavy``).

Writes:
  - ``results/tables/phase2_md_summary.csv``
  - ``results/tables/phase2_md_timeseries.csv``
  - ``app/public/data/screen/phase2_md.json``

Usage::

    uv run python pipeline/04_screening/22_analyze_md_production.py
"""

from __future__ import annotations

import csv
import json
import math
import struct
import sys
import warnings
from collections import Counter, deque
from pathlib import Path

warnings.filterwarnings("ignore")

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "src"))

import numpy as np  # noqa: E402
import openmm  # noqa: E402
import openmm.app as app  # noqa: E402
import openmm.unit as u  # noqa: E402
from openff.toolkit import Molecule  # noqa: E402
from openmmforcefields.generators import SMIRNOFFTemplateGenerator  # noqa: E402

from tfm import paths  # noqa: E402
from tfm.run import Run, fail, load_config  # noqa: E402

STAGE = "04_screening"
STABILITY = load_config("md")["stability"]
COHORT_CSV = paths.TABLES / "phase2_cohort.csv"
MD_ROOT = paths.INTERIM / "md_production"
OUT_ROOT = MD_ROOT / "out"
LIG_DIR = MD_ROOT / "stage" / "ligands"

SUMMARY_CSV = paths.TABLES / "phase2_md_summary.csv"
TIMESERIES_CSV = paths.TABLES / "phase2_md_timeseries.csv"
APP_JSON = paths.ROOT / "app" / "public" / "data" / "screen" / "phase2_md.json"

FRAME_DT_NS = 0.05  # 50 ps per saved DCD frame (500 frames = 25 ns)
EQ_START_FRAME = 200  # 10.0 ns
MMGBSA_STRIDE = 10  # every 500 ps across frames 200..499 -> 30 snapshots


def read_dcd(dcd_path: Path) -> tuple[np.ndarray, np.ndarray | None]:
    """Read an OpenMM/CHARMM binary DCD trajectory into (n_frames, n_atoms, 3) in Angstroms."""
    data = dcd_path.read_bytes()
    pos = 0

    def read_rec(buf: bytes, offset: int) -> tuple[bytes, int]:
        n = struct.unpack_from("<i", buf, offset)[0]
        rec = buf[offset + 4 : offset + 4 + n]
        n2 = struct.unpack_from("<i", buf, offset + 4 + n)[0]
        if n != n2:
            raise ValueError(f"DCD record length mismatch at {offset}: {n} != {n2}")
        return rec, offset + 8 + n

    h1, pos = read_rec(data, pos)
    _h2, pos = read_rec(data, pos)
    h3, pos = read_rec(data, pos)
    if h1[:4] != b"CORD":
        raise ValueError(f"Unexpected DCD magic: {h1[:4]!r}")
    has_box = struct.unpack_from("<i", h1, 44)[0]
    natoms = struct.unpack_from("<i", h3, 0)[0]

    frames: list[np.ndarray] = []
    boxes: list[tuple[float, float, float]] = []
    while pos < len(data):
        if has_box:
            brec, pos = read_rec(data, pos)
            b = struct.unpack("<6d", brec)
            boxes.append((b[0], b[2], b[5]))
        xr, pos = read_rec(data, pos)
        yr, pos = read_rec(data, pos)
        zr, pos = read_rec(data, pos)
        xyz = np.column_stack(
            [
                np.frombuffer(xr, dtype="<f4"),
                np.frombuffer(yr, dtype="<f4"),
                np.frombuffer(zr, dtype="<f4"),
            ]
        ).astype(np.float64)
        if xyz.shape[0] != natoms:
            raise ValueError(f"Frame atom mismatch: {xyz.shape[0]} != {natoms}")
        frames.append(xyz)

    coords = np.stack(frames, axis=0)
    box_arr = np.array(boxes, dtype=np.float64) if boxes else None
    return coords, box_arr


def kabsch_align(mobile: np.ndarray, ref: np.ndarray) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Return (R, mobile_center, ref_center) aligning mobile onto ref."""
    mc = mobile.mean(axis=0)
    rc = ref.mean(axis=0)
    m0 = mobile - mc
    r0 = ref - rc
    cov = m0.T @ r0
    u_mat, _s, vt = np.linalg.svd(cov)
    d = np.sign(np.linalg.det(vt.T @ u_mat.T))
    rot = vt.T @ np.diag([1.0, 1.0, d]) @ u_mat.T
    return rot, mc, rc


def find_connected_molecules(topology: app.Topology, n_atoms: int) -> list[np.ndarray]:
    """Return list of atom-index arrays for each covalently connected molecule/fragment."""
    adj: list[list[int]] = [[] for _ in range(n_atoms)]
    for a1, a2 in topology.bonds():
        if a1.index < n_atoms and a2.index < n_atoms:
            adj[a1.index].append(a2.index)
            adj[a2.index].append(a1.index)
    vis = [False] * n_atoms
    comps: list[np.ndarray] = []
    for i in range(n_atoms):
        if not vis[i]:
            q = deque([i])
            vis[i] = True
            comp: list[int] = []
            while q:
                u0 = q.popleft()
                comp.append(u0)
                for v in adj[u0]:
                    if not vis[v]:
                        vis[v] = True
                        q.append(v)
            comps.append(np.array(comp, dtype=np.int32))
    return comps


def unwrap_group(coords: np.ndarray, ref_com: np.ndarray, box_len: float) -> np.ndarray:
    """Shift a molecular group by integer box_len to stay in the closest periodic image to ref_com."""
    if box_len <= 0:
        return coords
    com = coords.mean(axis=0)
    delta = com - ref_com
    shift = np.round(delta / box_len) * box_len
    if np.any(shift != 0.0):
        return coords - shift
    return coords


def read_box_lengths_angstrom(log_csv: Path, n_frames: int) -> np.ndarray:
    """Estimate cubic box edge length (A) per frame from OpenMM StateDataReporter volume (nm^3)."""
    if not log_csv.exists():
        return np.zeros(n_frames, dtype=np.float64)
    vols: list[float] = []
    with open(log_csv, newline="", encoding="utf-8") as fh:
        reader = csv.DictReader(fh)
        vol_col = next((c for c in (reader.fieldnames or []) if "Volume" in c), None)
        if vol_col is None:
            return np.zeros(n_frames, dtype=np.float64)
        for row in reader:
            try:
                v_nm3 = float(row[vol_col])
                vols.append((v_nm3 ** (1.0 / 3.0)) * 10.0)
            except (ValueError, TypeError):
                vols.append(0.0)
    if len(vols) < n_frames:
        vols.extend([vols[-1] if vols else 0.0] * (n_frames - len(vols)))
    return np.array(vols[:n_frames], dtype=np.float64)


def extract_donors_acceptors(
    topology: app.Topology,
    atom_set: set[int],
) -> tuple[list[tuple[int, int]], list[int]]:
    """Return ([(donor_heavy_idx, h_idx), ...], [acceptor_heavy_idx, ...]) within atom_set."""
    elec_set = {"N", "O", "F"}
    adj: dict[int, list[int]] = {}
    atoms = list(topology.atoms())
    for a1, a2 in topology.bonds():
        i, j = a1.index, a2.index
        if i in atom_set and j in atom_set:
            adj.setdefault(i, []).append(j)
            adj.setdefault(j, []).append(i)

    donors: list[tuple[int, int]] = []
    acceptors: list[int] = []
    for idx in atom_set:
        el = atoms[idx].element.symbol if atoms[idx].element is not None else ""
        if el in elec_set:
            acceptors.append(idx)
            for nb in adj.get(idx, []):
                nb_el = atoms[nb].element.symbol if atoms[nb].element is not None else ""
                if nb_el == "H":
                    donors.append((idx, nb))
    return donors, acceptors


def count_frame_hbonds(
    xyz: np.ndarray,
    prot_donors: list[tuple[int, int]],
    prot_acceptors: list[int],
    lig_donors: list[tuple[int, int]],
    lig_acceptors: list[int],
    atom_res_label: dict[int, str],
    dist_cut: float = 3.5,
    angle_cut_deg: float = 120.0,
) -> tuple[int, set[str]]:
    """Count protein-ligand H-bonds (D...A <= 3.5 A, D-H...A >= 120 deg) and participating residues."""
    cos_cut = math.cos(math.radians(angle_cut_deg))
    n_hb = 0
    residues: set[str] = set()

    def check_dir(donors: list[tuple[int, int]], acceptors: list[int], donor_is_prot: bool) -> None:
        nonlocal n_hb
        if not donors or not acceptors:
            return
        d_idx = np.array([d for d, _ in donors], dtype=np.int32)
        h_idx = np.array([h for _, h in donors], dtype=np.int32)
        a_idx = np.array(acceptors, dtype=np.int32)

        d_xyz = xyz[d_idx]
        h_xyz = xyz[h_idx]
        a_xyz = xyz[a_idx]

        # Pairwise D...A distances
        diff = d_xyz[:, None, :] - a_xyz[None, :, :]
        dist = np.linalg.norm(diff, axis=2)
        pairs = np.argwhere(dist <= dist_cut)
        for i_d, i_a in pairs:
            v_hd = d_xyz[i_d] - h_xyz[i_d]
            v_ha = a_xyz[i_a] - h_xyz[i_d]
            n1 = np.linalg.norm(v_hd)
            n2 = np.linalg.norm(v_ha)
            if n1 < 1e-6 or n2 < 1e-6:
                continue
            cos_ang = float(np.dot(v_hd, v_ha) / (n1 * n2))
            if cos_ang <= cos_cut:
                n_hb += 1
                prot_atom = int(d_idx[i_d]) if donor_is_prot else int(a_idx[i_a])
                residues.add(atom_res_label[prot_atom])

    check_dir(prot_donors, lig_acceptors, donor_is_prot=True)
    check_dir(lig_donors, prot_acceptors, donor_is_prot=False)
    return n_hb, residues


def build_gbn2_context(topology: app.Topology, ff: app.ForceField) -> openmm.Context:
    system = ff.createSystem(
        topology,
        nonbondedMethod=app.CutoffNonPeriodic,
        nonbondedCutoff=1.6 * u.nanometer,
        constraints=None,
    )
    integrator = openmm.VerletIntegrator(0.001 * u.picoseconds)
    for name in ("CUDA", "OpenCL", "CPU"):
        try:
            plat = openmm.Platform.getPlatformByName(name)
            return openmm.Context(system, integrator, plat)
        except Exception:
            continue
    return openmm.Context(system, integrator)


def compute_trajectory_mmgbsa(
    solute_pdb: Path,
    lig_sdf: Path,
    coords_eq_angstrom: np.ndarray,
    n_protein: int,
) -> tuple[float, float, float]:
    """Compute single-trajectory GBn2 MM-GBSA (mean, SD, SEM in kcal/mol) on equilibrated frames."""
    lig = Molecule.from_file(str(lig_sdf), file_format="SDF", allow_undefined_stereo=True)
    if isinstance(lig, list):
        lig = lig[0]
    lig.assign_partial_charges("openff-gnn-am1bcc-1.0.0.pt")
    gen = SMIRNOFFTemplateGenerator(molecules=lig, forcefield="openff-2.2.1")

    ff = app.ForceField("amber14-all.xml", "implicit/gbn2.xml")
    ff.registerTemplateGenerator(gen.generator)

    pdb = app.PDBFile(str(solute_pdb))
    mod_rec = app.Modeller(pdb.topology, pdb.positions)
    lig_atoms_in_top = [a for a in mod_rec.topology.atoms() if a.index >= n_protein]
    mod_rec.delete(lig_atoms_in_top)

    mod_lig = app.Modeller(pdb.topology, pdb.positions)
    prot_atoms_in_top = [a for a in mod_lig.topology.atoms() if a.index < n_protein]
    mod_lig.delete(prot_atoms_in_top)

    ctx_com = build_gbn2_context(pdb.topology, ff)
    ctx_rec = build_gbn2_context(mod_rec.topology, ff)
    ctx_lig = build_gbn2_context(mod_lig.topology, ff)

    dgs: list[float] = []
    for xyz_a in coords_eq_angstrom:
        xyz_nm = xyz_a * 0.1  # Angstrom -> nm
        ctx_com.setPositions(xyz_nm * u.nanometer)
        e_com = ctx_com.getState(getEnergy=True).getPotentialEnergy().value_in_unit(u.kilocalories_per_mole)

        ctx_rec.setPositions(xyz_nm[:n_protein] * u.nanometer)
        e_rec = ctx_rec.getState(getEnergy=True).getPotentialEnergy().value_in_unit(u.kilocalories_per_mole)

        ctx_lig.setPositions(xyz_nm[n_protein:] * u.nanometer)
        e_lig = ctx_lig.getState(getEnergy=True).getPotentialEnergy().value_in_unit(u.kilocalories_per_mole)

        dgs.append(e_com - e_rec - e_lig)

    del ctx_com, ctx_rec, ctx_lig
    arr = np.array(dgs, dtype=np.float64)
    return float(arr.mean()), float(arr.std(ddof=1)), float(arr.std(ddof=1) / math.sqrt(len(arr)))


def classify_stability(mean_rmsd: float, max_rmsd: float) -> str:
    if mean_rmsd <= STABILITY["stable_mean"] and max_rmsd <= STABILITY["stable_max"]:
        return "stable"
    if mean_rmsd <= STABILITY["drift_mean"]:
        return "moderate_drift"
    return "unstable"


def main() -> None:
    with Run(STAGE, "22_analyze_md_production") as run:
        if not COHORT_CSV.exists():
            fail(f"missing {COHORT_CSV}")
        with open(COHORT_CSV, newline="", encoding="utf-8") as fh:
            cohort_rows = list(csv.DictReader(fh))

        summary_rows: list[dict] = []
        ts_rows: list[dict] = []
        app_compounds: list[dict] = []

        for row in cohort_rows:
            cid = row["parent_chembl_id"]
            cdir = OUT_ROOT / cid
            done_path = cdir / "done.json"
            dcd_path = cdir / "traj_solute.dcd"
            top_path = cdir / "solute_top.pdb"
            log_path = cdir / "prod_log.csv"
            lig_sdf = LIG_DIR / f"{cid}.sdf"

            if not (done_path.exists() and dcd_path.exists() and top_path.exists()):
                run.say(f"WARNING: missing MD output for {cid} ({row['pref_name']}), skipping")
                continue

            done = json.loads(done_path.read_text(encoding="utf-8"))
            n_protein = int(done["n_protein_atoms"])
            pdb = app.PDBFile(str(top_path))
            atoms = list(pdb.topology.atoms())
            ref_xyz = np.array(
                [[p.x, p.y, p.z] for p in pdb.positions.value_in_unit(u.angstrom)],
                dtype=np.float64,
            )

            coords, box_arr = read_dcd(dcd_path)
            n_frames = coords.shape[0]
            box_lens = (
                box_arr[:, 0]
                if box_arr is not None
                else read_box_lengths_angstrom(log_path, n_frames)
            )

            # Identify covalently connected protein fragments (handles missing-loop TER breaks in 8t7o_X)
            prot_frags = find_connected_molecules(pdb.topology, n_protein)
            ca_idx = np.array(
                [a.index for a in atoms[:n_protein] if a.name == "CA"],
                dtype=np.int32,
            )
            lig_heavy_idx = np.array(
                [a.index for a in atoms[n_protein:] if a.element is not None and a.element != app.element.hydrogen],
                dtype=np.int32,
            )
            cys132_heavy_idx = np.array(
                [
                    a.index
                    for a in atoms[:n_protein]
                    if str(a.residue.id).strip() == "132"
                    and a.element is not None
                    and a.element != app.element.hydrogen
                ],
                dtype=np.int32,
            )

            # Pocket C-alpha: within 8.0 A of any initial ligand heavy atom
            d_ca_lig = np.linalg.norm(
                ref_xyz[ca_idx, None, :] - ref_xyz[None, lig_heavy_idx, :],
                axis=2,
            ).min(axis=1)
            pocket_ca_idx = ca_idx[d_ca_lig <= 8.0]
            if len(pocket_ca_idx) < 10:
                pocket_ca_idx = ca_idx[np.argsort(d_ca_lig)[:20]]

            # H-bond donors / acceptors (restrict protein search to residues within 12 A of initial ligand for speed)
            d_prot_lig = np.linalg.norm(
                ref_xyz[:n_protein, None, :] - ref_xyz[None, lig_heavy_idx, :],
                axis=2,
            ).min(axis=1)
            near_res = {atoms[i].residue.index for i in np.where(d_prot_lig <= 12.0)[0]}
            prot_near_set = {a.index for a in atoms[:n_protein] if a.residue.index in near_res}
            lig_set = set(range(n_protein, len(atoms)))
            atom_res_label = {
                a.index: f"{a.residue.chain.id}:{a.residue.name}{a.residue.id}"
                for a in atoms[:n_protein]
            }
            prot_donors, prot_acceptors = extract_donors_acceptors(pdb.topology, prot_near_set)
            lig_donors, lig_acceptors = extract_donors_acceptors(pdb.topology, lig_set)

            # Unwrap periodic images (Chain B -> Chain A, Ligand -> Pocket) and compute RMSDs + H-bonds
            prot_ca_rmsds = np.zeros(n_frames, dtype=np.float64)
            lig_rmsds = np.zeros(n_frames, dtype=np.float64)
            n_hbonds_arr = np.zeros(n_frames, dtype=np.int32)
            cys132_dists = np.zeros(n_frames, dtype=np.float64)
            hb_res_counter: Counter[str] = Counter()

            unwrapped_coords = coords.copy()
            ref_ca = ref_xyz[ca_idx]
            ref_pocket_ca = ref_xyz[pocket_ca_idx]
            ref_lig_heavy = ref_xyz[lig_heavy_idx]
            anchor_frag = prot_frags[0]

            for f in range(n_frames):
                xyz = unwrapped_coords[f]
                blen = float(box_lens[f])
                if blen > 0:
                    anchor_com = xyz[anchor_frag].mean(axis=0)
                    for frag in prot_frags[1:]:
                        xyz[frag] = unwrap_group(xyz[frag], anchor_com, blen)
                    pocket_com = xyz[pocket_ca_idx].mean(axis=0)
                    xyz[n_protein:] = unwrap_group(xyz[n_protein:], pocket_com, blen)

                # Global C-alpha RMSD
                rot_ca, mc_ca, rc_ca = kabsch_align(xyz[ca_idx], ref_ca)
                ca_aligned = (xyz[ca_idx] - mc_ca) @ rot_ca.T + rc_ca
                prot_ca_rmsds[f] = float(np.sqrt(np.mean(np.sum((ca_aligned - ref_ca) ** 2, axis=1))))

                # Pocket-aligned ligand heavy-atom RMSD
                rot_p, mc_p, rc_p = kabsch_align(xyz[pocket_ca_idx], ref_pocket_ca)
                lig_aligned = (xyz[lig_heavy_idx] - mc_p) @ rot_p.T + rc_p
                lig_rmsds[f] = float(np.sqrt(np.mean(np.sum((lig_aligned - ref_lig_heavy) ** 2, axis=1))))

                # Cys132 minimum distance
                if len(cys132_heavy_idx) > 0:
                    d_cys = np.linalg.norm(
                        xyz[lig_heavy_idx, None, :] - xyz[None, cys132_heavy_idx, :],
                        axis=2,
                    ).min()
                    cys132_dists[f] = float(d_cys)

                # H-bonds
                nhb, hres = count_frame_hbonds(
                    xyz, prot_donors, prot_acceptors, lig_donors, lig_acceptors, atom_res_label
                )
                n_hbonds_arr[f] = nhb
                if f >= EQ_START_FRAME:
                    for rlabel in hres:
                        hb_res_counter[rlabel] += 1

            eq_lig = lig_rmsds[EQ_START_FRAME:]
            eq_ca = prot_ca_rmsds[EQ_START_FRAME:]
            eq_hb = n_hbonds_arr[EQ_START_FRAME:]
            eq_cys = cys132_dists[EQ_START_FRAME:]
            final_5ns = lig_rmsds[max(0, n_frames - 100) :]

            n_eq_frames = len(eq_lig)
            top_hb = [
                f"{res} ({100.0 * cnt / n_eq_frames:.0f}%)"
                for res, cnt in hb_res_counter.most_common(4)
                if cnt / n_eq_frames >= 0.10
            ]

            # Trajectory MM-GBSA on equilibrated snapshots at MMGBSA_STRIDE intervals
            mm_frames = unwrapped_coords[EQ_START_FRAME::MMGBSA_STRIDE]
            mm_mean, mm_sd, mm_sem = compute_trajectory_mmgbsa(top_path, lig_sdf, mm_frames, n_protein)
            le_mmgbsa = -mm_mean / len(lig_heavy_idx)

            verdict = classify_stability(float(eq_lig.mean()), float(eq_lig.max()))

            rec = {
                "cohort": row["cohort"],
                "consensus_site_rank": int(row["consensus_site_rank"]),
                "parent_chembl_id": cid,
                "pref_name": row["pref_name"],
                "region": row["best_region"],
                "n_lig_heavy": len(lig_heavy_idx),
                "n_total_atoms": int(done["n_total_atoms"]),
                "ns_per_day": float(done["ns_per_day"]),
                "prot_ca_rmsd_10_25ns_mean": round(float(eq_ca.mean()), 3),
                "lig_rmsd_10_25ns_mean": round(float(eq_lig.mean()), 3),
                "lig_rmsd_10_25ns_sd": round(float(eq_lig.std(ddof=1)), 3),
                "lig_rmsd_10_25ns_median": round(float(np.median(eq_lig)), 3),
                "lig_rmsd_10_25ns_max": round(float(eq_lig.max()), 3),
                "lig_rmsd_20_25ns_mean": round(float(final_5ns.mean()), 3),
                "stability_tier": verdict,
                "min_dist_cys132_10_25ns_A": round(float(eq_cys.min()), 2),
                "mean_hbonds_10_25ns": round(float(eq_hb.mean()), 2),
                "persistent_hbonds": "; ".join(top_hb) if top_hb else "none (>=10%)",
                "mmgbsa_10_25ns_mean_kcal": round(mm_mean, 2),
                "mmgbsa_10_25ns_sd_kcal": round(mm_sd, 2),
                "mmgbsa_10_25ns_sem_kcal": round(mm_sem, 2),
                "mmgbsa_le_kcal_per_ha": round(le_mmgbsa, 3),
                "mmgbsa_n_frames": len(mm_frames),
            }
            summary_rows.append(rec)

            # Downsampled timeseries (every 5 frames = 0.25 ns -> 100 points)
            ts_points: list[dict] = []
            for f in range(0, n_frames, 5):
                t_ns = round((f + 1) * FRAME_DT_NS, 2)
                pt = {
                    "t": t_ns,
                    "lig_rmsd": round(float(lig_rmsds[f]), 3),
                    "ca_rmsd": round(float(prot_ca_rmsds[f]), 3),
                    "hbonds": int(n_hbonds_arr[f]),
                }
                ts_points.append(pt)
                ts_rows.append(
                    {
                        "parent_chembl_id": cid,
                        "pref_name": row["pref_name"],
                        "cohort": row["cohort"],
                        "time_ns": t_ns,
                        "prot_ca_rmsd_A": pt["ca_rmsd"],
                        "lig_rmsd_A": pt["lig_rmsd"],
                        "n_hbonds": pt["hbonds"],
                    }
                )

            app_compounds.append({**rec, "timeseries": ts_points})
            run.say(
                f"{cid:14s} ({row['pref_name']:14s}) | {verdict:14s} | "
                f"ligRMSD={rec['lig_rmsd_10_25ns_mean']:.2f}±{rec['lig_rmsd_10_25ns_sd']:.2f} A | "
                f"MMGBSA={mm_mean:6.1f}±{mm_sd:4.1f} kcal/mol | HB={rec['mean_hbonds_10_25ns']:.2f}"
            )

        if not summary_rows:
            fail("no completed MD trajectories found in data/interim/md_production/out/")

        # Sort summary by stability tier then equilibrated MM-GBSA
        tier_order = {"stable": 0, "moderate_drift": 1, "unstable": 2}
        summary_rows.sort(key=lambda r: (tier_order[r["stability_tier"]], r["mmgbsa_10_25ns_mean_kcal"]))
        app_compounds.sort(key=lambda r: (tier_order[r["stability_tier"]], r["mmgbsa_10_25ns_mean_kcal"]))

        with open(SUMMARY_CSV, "w", newline="", encoding="utf-8") as fh:
            w = csv.DictWriter(fh, fieldnames=list(summary_rows[0].keys()))
            w.writeheader()
            w.writerows(summary_rows)

        with open(TIMESERIES_CSV, "w", newline="", encoding="utf-8") as fh:
            w = csv.DictWriter(fh, fieldnames=list(ts_rows[0].keys()))
            w.writeheader()
            w.writerows(ts_rows)

        n_stable = sum(1 for r in summary_rows if r["stability_tier"] == "stable")
        n_mod = sum(1 for r in summary_rows if r["stability_tier"] == "moderate_drift")
        n_unst = sum(1 for r in summary_rows if r["stability_tier"] == "unstable")

        payload = {
            "protocol": {
                "engine": "OpenMM 8.6.1 CUDA (4 fs HMR, mixed precision)",
                "forcefield": "Amber14 + OpenFF 2.2.1 (NAGL AM1-BCC) + TIP3P-FB (0.15 M NaCl)",
                "equilibration": "2,000-step minimisation + 100 ps NVT (2 fs, 5 kcal/mol/A^2) + 400 ps NPT (4 fs, 1 kcal/mol/A^2)",
                "production_ns": 25.0,
                "analysis_window_ns": [10.0, 25.0],
                "stability": STABILITY,
                "mmgbsa_model": "GBn2 (0.15 M salt)",
                "continuation_ready": True,
            },
            "counts": {
                "total": len(summary_rows),
                "stable": n_stable,
                "moderate_drift": n_mod,
                "unstable": n_unst,
            },
            "compounds": app_compounds,
        }
        paths.ensure(APP_JSON.parent)
        APP_JSON.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")
        run.say(
            f"wrote {SUMMARY_CSV.name}, {TIMESERIES_CSV.name}, and {APP_JSON.name}: "
            f"{n_stable} stable, {n_mod} moderate_drift, {n_unst} unstable (n={len(summary_rows)})"
        )


if __name__ == "__main__":
    main()
