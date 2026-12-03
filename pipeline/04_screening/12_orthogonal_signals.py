"""Stage 04, step 12: orthogonal 3D interaction fingerprints, 3D shape, PAINS, and deliverability.

Evaluates every compound in the top-100 shortlist (``results/tables/report_three_axes.csv``)
on three orthogonal axes that do not depend on GNINA's CNNscore:

  1. **Directional 3D Protein-Ligand Interaction Fingerprint (PLIF):**
     Computed directly on the winning docked pose and its prepared region
     receptor (heavy-atom H-bond <= 3.5 A, pi-pi ring-centroid stacking <= 5.5 A,
     salt bridge <= 4.5 A, halogen bond <= 3.7 A, hydrophobic contact <= 4.0 A),
     compared by Tanimoto similarity against the three native crystal complexes
     (6IO0 A501, 6U4J A503, 8T7O A502).
  2. **RDKit 3D Shape Tanimoto:**
     Open3DALIGN (``rdMolAlign.GetO3A``) overlay of each docked conformer onto
     the bioactive crystal conformations of olutasidenib (6U4J A503), ivosidenib
     (8T7O A502), and compound A (6IO0 A501), scored by ``1 - ShapeTanimotoDist``.
  3. **Structural Alerts and Clinical Deliverability (GO2 eligibility, blind to GO3):**
     RDKit PAINS (A/B/C) and Brenk alerts, plus a strict deliverability tier
     (``systemic_approved``, ``topical_only``, ``withdrawn``, ``route_unrecorded``)
     that selects Phase-2 MD candidates independently of paediatric safety status.

Usage::

    uv run python pipeline/04_screening/12_orthogonal_signals.py
"""

from __future__ import annotations

import csv
import sys
from collections import defaultdict
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "src"))

import numpy as np  # noqa: E402
from rdkit import Chem, RDLogger  # noqa: E402
from rdkit.Chem import FilterCatalog, rdMolAlign, rdShapeHelpers  # noqa: E402

from tfm import paths  # noqa: E402
from tfm.run import Run, fail  # noqa: E402

RDLogger.DisableLog("rdApp.*")

STAGE = "04_screening"
THREE_AXES = paths.TABLES / "report_three_axes.csv"
SITE_RULE = paths.TABLES / "screen_site_rule.csv"
POSES_DIR = paths.INTERIM / "docking" / "screen" / "poses"
RECEPTORS_DIR = paths.INTERIM / "docking" / "receptors"
VAL_DIR = paths.INTERIM / "docking" / "validation"
OUT_CSV = paths.TABLES / "screen_orthogonal_signals.csv"

AROMATIC_RES = {"TRP", "TYR", "PHE", "HIS"}
POS_RES = {"ARG": {"NE", "NH1", "NH2"}, "LYS": {"NZ"}}
NEG_RES = {"ASP": {"OD1", "OD2"}, "GLU": {"OE1", "OE2"}}
POLAR_ELEMENTS = {"N", "O", "F"}
HALOGEN_ELEMENTS = {"Cl", "Br", "I"}

# Reference crystal complexes (entry, region, crystal_sdf)
CRYSTAL_REFS = {
    "6io0": ("6io0", "A", VAL_DIR / "6io0_A501_crystal.sdf"),
    "6u4j": ("6u4j", "A", VAL_DIR / "6u4j_A503_crystal.sdf"),
    "8t7o": ("8t7o", "X", VAL_DIR / "8t7o_A502_crystal.sdf"),
}


def parse_receptor_pdb(pdb_path: Path) -> dict:
    """Parse protein heavy atoms and aromatic ring centroids from a PDB."""
    polar_xyz, polar_res = [], []
    carbon_xyz, carbon_res = [], []
    charged_pos_xyz, charged_pos_res = [], []
    charged_neg_xyz, charged_neg_res = [], []
    aro_atoms: dict[tuple[str, int, str], list[np.ndarray]] = defaultdict(list)

    for line in pdb_path.read_text(encoding="utf-8").splitlines():
        if not line.startswith("ATOM  "):
            continue
        aname = line[12:16].strip()
        resname = line[17:20].strip()
        chain = line[21].strip()
        resseq = int(line[22:26])
        elem = line[76:78].strip() or aname[0]
        if elem == "H" or aname.startswith("H"):
            continue
        xyz = np.array([float(line[30:38]), float(line[38:46]), float(line[46:54])])
        if elem in ("N", "O"):
            polar_xyz.append(xyz)
            polar_res.append((chain, resseq, resname, aname))
        elif elem == "C":
            carbon_xyz.append(xyz)
            carbon_res.append((chain, resseq, resname, aname))
        if resname in POS_RES and aname in POS_RES[resname]:
            charged_pos_xyz.append(xyz)
            charged_pos_res.append((chain, resseq, resname))
        if resname in NEG_RES and aname in NEG_RES[resname]:
            charged_neg_xyz.append(xyz)
            charged_neg_res.append((chain, resseq, resname))
        if resname in AROMATIC_RES and aname not in ("N", "CA", "C", "O", "CB"):
            aro_atoms[(chain, resseq, resname)].append(xyz)

    aro_centroids, aro_res = [], []
    for (chain, resseq, resname), pts in aro_atoms.items():
        if len(pts) >= 5:
            aro_centroids.append(np.mean(pts, axis=0))
            aro_res.append((chain, resseq, resname))

    return {
        "polar_xyz": np.array(polar_xyz) if polar_xyz else np.zeros((0, 3)),
        "polar_res": polar_res,
        "carbon_xyz": np.array(carbon_xyz) if carbon_xyz else np.zeros((0, 3)),
        "carbon_res": carbon_res,
        "pos_xyz": np.array(charged_pos_xyz) if charged_pos_xyz else np.zeros((0, 3)),
        "pos_res": charged_pos_res,
        "neg_xyz": np.array(charged_neg_xyz) if charged_neg_xyz else np.zeros((0, 3)),
        "neg_res": charged_neg_res,
        "aro_xyz": np.array(aro_centroids) if aro_centroids else np.zeros((0, 3)),
        "aro_res": aro_res,
    }


def compute_plif(mol: Chem.Mol, rec: dict) -> tuple[set[tuple[int, str]], dict]:
    """Compute residue-level directional PLIF (chain-agnostic resseq for symmetric dimer)."""
    conf = mol.GetConformer()
    fp: set[tuple[int, str]] = set()
    hb_residues: set[int] = set()
    pi_residues: set[int] = set()
    sb_residues: set[int] = set()
    xb_residues: set[int] = set()

    lig_polar, lig_carbon, lig_hal, lig_pos, lig_neg = [], [], [], [], []
    for a in mol.GetAtoms():
        z = a.GetAtomicNum()
        if z == 1:
            continue
        p = np.array(list(conf.GetAtomPosition(a.GetIdx())))
        sym = a.GetSymbol()
        chg = a.GetFormalCharge()
        if sym in POLAR_ELEMENTS:
            lig_polar.append(p)
        elif sym == "C":
            lig_carbon.append(p)
        elif sym in HALOGEN_ELEMENTS:
            lig_hal.append(p)
        if chg > 0:
            lig_pos.append(p)
        elif chg < 0:
            lig_neg.append(p)

    # 1. H-bond (polar heavy-atom <= 3.5 A)
    if lig_polar and len(rec["polar_xyz"]):
        lp = np.array(lig_polar)
        d = np.linalg.norm(lp[:, None, :] - rec["polar_xyz"][None, :, :], axis=-1)
        idx = np.where(d <= 3.5)[1]
        for j in idx:
            resseq = rec["polar_res"][j][1]
            fp.add((resseq, "HB"))
            hb_residues.add(resseq)

    # 2. Pi-pi stacking (aromatic ring centroids <= 5.5 A)
    ri = mol.GetRingInfo()
    lig_aro_centers = []
    for ring in ri.AtomRings():
        if all(mol.GetAtomWithIdx(i).GetIsAromatic() for i in ring):
            pts = np.array([list(conf.GetAtomPosition(i)) for i in ring])
            lig_aro_centers.append(pts.mean(axis=0))
    if lig_aro_centers and len(rec["aro_xyz"]):
        la = np.array(lig_aro_centers)
        d = np.linalg.norm(la[:, None, :] - rec["aro_xyz"][None, :, :], axis=-1)
        idx = np.where(d <= 5.5)[1]
        for j in idx:
            resseq = rec["aro_res"][j][1]
            fp.add((resseq, "PI"))
            pi_residues.add(resseq)

    # 3. Salt bridges (<= 4.5 A)
    if lig_neg and len(rec["pos_xyz"]):
        ln = np.array(lig_neg)
        d = np.linalg.norm(ln[:, None, :] - rec["pos_xyz"][None, :, :], axis=-1)
        for j in np.where(d <= 4.5)[1]:
            resseq = rec["pos_res"][j][1]
            fp.add((resseq, "SB"))
            sb_residues.add(resseq)
    if lig_pos and len(rec["neg_xyz"]):
        lp = np.array(lig_pos)
        d = np.linalg.norm(lp[:, None, :] - rec["neg_xyz"][None, :, :], axis=-1)
        for j in np.where(d <= 4.5)[1]:
            resseq = rec["neg_res"][j][1]
            fp.add((resseq, "SB"))
            sb_residues.add(resseq)

    # 4. Halogen bond (<= 3.7 A to polar O/N)
    if lig_hal and len(rec["polar_xyz"]):
        lh = np.array(lig_hal)
        d = np.linalg.norm(lh[:, None, :] - rec["polar_xyz"][None, :, :], axis=-1)
        for j in np.where(d <= 3.7)[1]:
            resseq = rec["polar_res"][j][1]
            fp.add((resseq, "XB"))
            xb_residues.add(resseq)

    # 5. Hydrophobic contact (C-C <= 4.0 A)
    if lig_carbon and len(rec["carbon_xyz"]):
        lc = np.array(lig_carbon)
        d = np.linalg.norm(lc[:, None, :] - rec["carbon_xyz"][None, :, :], axis=-1)
        for j in np.where(d <= 4.0)[1]:
            resseq = rec["carbon_res"][j][1]
            fp.add((resseq, "HYD"))

    summary = {
        "n_hbonds": len(hb_residues),
        "n_pi_stack": len(pi_residues),
        "n_salt_bridges": len(sb_residues),
        "n_halogen_bonds": len(xb_residues),
        "hb_arg119": int(119 in hb_residues or 119 in sb_residues),
        "hb_ile128": int(128 in hb_residues),
        "hb_leu120": int(120 in hb_residues),
        "hb_q277_s280": int(277 in hb_residues or 280 in hb_residues),
        "pi_trp124": int(124 in pi_residues),
        "pi_trp267": int(267 in pi_residues),
    }
    return fp, summary


def tanimoto(a: set, b: set) -> float:
    if not a and not b:
        return 0.0
    return len(a & b) / len(a | b)


def shape_tanimoto(probe: Chem.Mol, ref: Chem.Mol) -> float:
    """Align probe onto ref with Open3DALIGN and return 3D Shape Tanimoto."""
    try:
        p = Chem.RemoveHs(Chem.Mol(probe))
        r = Chem.RemoveHs(Chem.Mol(ref))
        o3a = rdMolAlign.GetO3A(p, r)
        o3a.Align()
        return round(1.0 - rdShapeHelpers.ShapeTanimotoDist(p, r), 4)
    except Exception:
        return 0.0


def load_pose(sdf_path: Path, pose_rank: int) -> Chem.Mol | None:
    suppl = Chem.SDMolSupplier(str(sdf_path), removeHs=False, sanitize=True)
    idx = pose_rank - 1
    mol = suppl[idx] if (0 <= idx < len(suppl)) else (suppl[0] if len(suppl) > 0 else None)
    if mol is not None:
        return mol
    suppl_raw = Chem.SDMolSupplier(str(sdf_path), removeHs=False, sanitize=False)
    mol = suppl_raw[idx] if (0 <= idx < len(suppl_raw)) else (suppl_raw[0] if len(suppl_raw) > 0 else None)
    if mol is not None:
        mol.UpdatePropertyCache(strict=False)
        Chem.GetSymmSSSR(mol)
    return mol


def main() -> None:
    with Run(STAGE, "12_orthogonal_signals") as run:
        # Load prepared region receptors
        receptors: dict[str, dict] = {}
        for entry, reg in [("6io0", "A"), ("6u4j", "A"), ("8t7o", "X")]:
            tag = f"{entry}_{reg}"
            receptors[tag] = parse_receptor_pdb(RECEPTORS_DIR / f"{tag}.pdb")

        # Load crystal reference ligands and compute their native PLIFs in the deposited frame
        ref_mols: dict[str, Chem.Mol] = {}
        ref_plifs: dict[str, set] = {}
        for entry, (_, reg, sdf_path) in CRYSTAL_REFS.items():
            mol = load_pose(sdf_path, 1)
            if mol is None:
                fail(f"could not load crystal reference {sdf_path}")
            ref_mols[entry] = mol
            dep_rec = parse_receptor_pdb(paths.RAW / "pdb" / f"{entry}.pdb")
            fp, summ = compute_plif(mol, dep_rec)
            ref_plifs[entry] = fp
            run.say(
                f"crystal ref {entry}_{reg}: {len(fp)} PLIF bits "
                f"(HB={summ['n_hbonds']}, PI={summ['n_pi_stack']}, SB={summ['n_salt_bridges']})"
            )

        # Build PAINS and Brenk catalogs
        pains_params = FilterCatalog.FilterCatalogParams()
        pains_params.AddCatalog(FilterCatalog.FilterCatalogParams.FilterCatalogs.PAINS)
        pains_cat = FilterCatalog.FilterCatalog(pains_params)

        brenk_params = FilterCatalog.FilterCatalogParams()
        brenk_params.AddCatalog(FilterCatalog.FilterCatalogParams.FilterCatalogs.BRENK)
        brenk_cat = FilterCatalog.FilterCatalog(brenk_params)

        # Map parent_chembl_id -> winning valid_library_id and pose_rank from site_rule
        site_map: dict[str, dict] = {}
        with SITE_RULE.open(encoding="utf-8") as fh:
            for r in csv.DictReader(fh):
                sr = r.get("site_rank", "").strip()
                if sr and sr.isdigit() and int(sr) <= 100:
                    site_map[r["parent_chembl_id"]] = r

        out_rows = []
        tier_counts: dict[str, int] = defaultdict(int)
        md_eligible_count = 0

        with THREE_AXES.open(encoding="utf-8") as fh:
            for r in csv.DictReader(fh):
                cid = r["parent_chembl_id"]
                srow = site_map.get(cid)
                if not srow:
                    continue
                lid = srow["valid_library_id"]
                entry = srow["valid_entry"].lower()
                reg = srow["valid_region"]
                pose_rank = int(srow["valid_pose_rank"])
                tag = f"{entry}_{reg}"
                pose_sdf = POSES_DIR / f"{lid}_{tag}.sdf"
                mol = load_pose(pose_sdf, pose_rank)
                if mol is None:
                    fail(f"missing docked pose {pose_sdf}")

                fp, summ = compute_plif(mol, receptors[tag])
                plif_6io0 = round(tanimoto(fp, ref_plifs["6io0"]), 4)
                plif_6u4j = round(tanimoto(fp, ref_plifs["6u4j"]), 4)
                plif_8t7o = round(tanimoto(fp, ref_plifs["8t7o"]), 4)
                plif_max = max(plif_6io0, plif_6u4j, plif_8t7o)

                sh_aou = shape_tanimoto(mol, ref_mols["6io0"])
                sh_olu = shape_tanimoto(mol, ref_mols["6u4j"])
                sh_ivo = shape_tanimoto(mol, ref_mols["8t7o"])
                sh_max = max(sh_aou, sh_olu, sh_ivo)

                pains_matches = [m.GetDescription() for m in pains_cat.GetMatches(mol)]
                brenk_matches = [m.GetDescription() for m in brenk_cat.GetMatches(mol)]

                withdrawn = str(r.get("withdrawn_flag", "0")).strip() == "1"
                routes = (r.get("routes") or "").strip().lower()
                oral = str(r.get("oral", "0")).strip() == "1"
                if withdrawn:
                    tier = "withdrawn"
                elif routes == "topical":
                    tier = "topical_only"
                elif oral or "parenteral" in routes:
                    tier = "systemic_approved"
                else:
                    tier = "route_unrecorded"
                tier_counts[tier] += 1

                is_ctrl = (r.get("control_role") or "").strip() == "positive"
                md_elig = int((tier == "systemic_approved" and len(pains_matches) == 0) or is_ctrl)
                if md_elig:
                    md_eligible_count += 1

                out_rows.append({
                    "rank": int(r["rank"]),
                    "parent_chembl_id": cid,
                    "pref_name": r["pref_name"],
                    "control_role": r["control_role"],
                    "cnn_score": r["cnn_score"],
                    "vina_kcal": r["vina_kcal"],
                    "best_region": tag,
                    "site_verdict": r["site_verdict"],
                    "deliverability_tier": tier,
                    "pains_count": len(pains_matches),
                    "pains_alerts": "; ".join(pains_matches),
                    "brenk_count": len(brenk_matches),
                    "md_eligible": md_elig,
                    **summ,
                    "plif_tanimoto_6io0": plif_6io0,
                    "plif_tanimoto_6u4j": plif_6u4j,
                    "plif_tanimoto_8t7o": plif_8t7o,
                    "plif_tanimoto_max": plif_max,
                    "shape_tanimoto_aou": sh_aou,
                    "shape_tanimoto_olutasidenib": sh_olu,
                    "shape_tanimoto_ivosidenib": sh_ivo,
                    "shape_tanimoto_max": sh_max,
                    "regulatory_status": r["regulatory_status"],
                    "min_age_years": r["min_age_years"],
                })

        paths.ensure(OUT_CSV.parent)
        with OUT_CSV.open("w", newline="", encoding="utf-8") as fh:
            w = csv.DictWriter(fh, fieldnames=list(out_rows[0].keys()))
            w.writeheader()
            w.writerows(out_rows)

        run.say(f"wrote {OUT_CSV} ({len(out_rows)} compounds)")
        run.say(f"deliverability breakdown: {dict(tier_counts)}")
        run.say(f"PAINS > 0: {sum(1 for x in out_rows if x['pains_count'] > 0)}")
        run.say(f"Brenk > 0: {sum(1 for x in out_rows if x['brenk_count'] > 0)}")
        run.say(f"MD-eligible systemic approved (PAINS=0, blind to GO3): {md_eligible_count}")
        top_sys = [x for x in out_rows if x["md_eligible"] and not x["control_role"]][:15]
        run.say("top 15 MD-eligible systemic non-control candidates:")
        for x in top_sys:
            run.say(
                f"  #{x['rank']:2d} {x['pref_name']:20s} {x['best_region']} "
                f"CNN={float(x['cnn_score']):.4f} Vina={float(x['vina_kcal']):6.2f} "
                f"HB={x['n_hbonds']} PI={x['n_pi_stack']} "
                f"PLIF={x['plif_tanimoto_max']:.3f} Shape={x['shape_tanimoto_max']:.3f} "
                f"({x['site_verdict']})"
            )


if __name__ == "__main__":
    main()
