"""Stage 06, step 1: characterise target-tissue properties for the top 100 (SO2.4).

Chapter 3 §3.9. Computes physicochemical and structural descriptors bearing on
reaching intramedullary growth-plate cartilage for every shortlisted compound:

  - Molecular weight (MW), Crippen cLogP, TPSA, HBD, HBA, rotatable bonds
    (computed by RDKit on the neutral parent SMILES from
    ``library_reference_charge.csv``)
  - Net formal charge at cytosolic pH 7.1 (``reference_charge``) and in the
    winning docked pose (from the docked SDF record), plus zwitterion detection
  - Cartilage transport heuristic classification (from ``config/report.yaml``):
      neutral        priority class (proven by ivosidenib & olutasidenib; not
                     Donnan-excluded by negatively charged aggrecan GAGs)
      cationic       drawn into negatively charged matrix (+1); >= +2 flagged
                     for surface-trapping risk
      anionic        Donnan-excluded by sulfated GAGs; flagged if touching
                     Arg119 (the pocket-vs-tissue charge conflict)
      zwitterionic   net charge 0 carrying both cationic and anionic groups
  - Lipophilicity trade-off (cLogP): the pocket is 79% hydrophobic/aromatic
    while cartilage is 70-80% water; moderate cLogP (0 to 4) is distinguished
    from high lipophilicity (>4, matrix retention risk) and hydrophilic (<0)
  - Proximity to Cys269 SG in the docked pose (non-covalent docking caveat:
    Cys269 is the covalent-inhibitor site in this pocket)

These are mechanistic heuristics, NOT a pharmacokinetic model. Nothing here
filters out compounds or invents a combined score.

Usage::

    uv run python pipeline/06_report/01_tissue_properties.py
"""

from __future__ import annotations

import argparse
import csv
import sys
from collections import Counter
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "src"))

import numpy as np  # noqa: E402
from rdkit import Chem, RDLogger  # noqa: E402
from rdkit.Chem import Crippen, Descriptors, Lipinski, rdMolDescriptors  # noqa: E402

from tfm import paths  # noqa: E402
from tfm.run import Run, fail  # noqa: E402

RDLogger.DisableLog("rdApp.*")

STAGE = "06_report"
SITE_TABLE = paths.TABLES / "screen_site_rule.csv"
REF_TABLE = paths.TABLES / "library_reference_charge.csv"
CAND_TABLE = paths.TABLES / "safety_candidates.csv"
POSES = paths.INTERIM / "docking" / "screen" / "poses"
RECEPTORS = paths.INTERIM / "docking" / "receptors"
OUT_TABLE = paths.TABLES / "report_tissue_properties.csv"


def cys_sg_coords(pdb: Path, resseq: int) -> np.ndarray:
    """Coordinates of residue ``resseq`` SG heavy atoms (both chains) in a region PDB."""
    out = []
    with pdb.open(encoding="utf-8") as fh:
        for line in fh:
            if not line.startswith("ATOM"):
                continue
            if int(line[22:26]) != resseq:
                continue
            if line[12:16].strip() == "SG":
                out.append((float(line[30:38]), float(line[38:46]), float(line[46:54])))
    return np.asarray(out, dtype=float) if out else np.empty((0, 3), dtype=float)


def docked_pose_info(sdf: Path, rank: int) -> tuple[np.ndarray | None, int | None]:
    """Heavy-atom coordinates and formal net charge of the winning docked pose."""
    if not sdf.exists():
        return None, None
    suppl = Chem.SDMolSupplier(str(sdf), removeHs=False, sanitize=False)
    mols = [m for m in suppl if m is not None]
    if len(mols) < rank:
        return None, None
    mol = mols[rank - 1]
    conf = mol.GetConformer()
    xyz = []
    charge = 0
    for atom in mol.GetAtoms():
        charge += atom.GetFormalCharge()
        if atom.GetAtomicNum() > 1:
            p = conf.GetAtomPosition(atom.GetIdx())
            xyz.append((p.x, p.y, p.z))
    return (np.asarray(xyz, dtype=float) if xyz else None), charge


def charge_class(ref_charge: int, ionisable_groups: str, strong_cat: int) -> tuple[str, int]:
    """Cartilage transport charge class from pH 7.1 reference charge + ionisable groups."""
    has_pos = "+1" in ionisable_groups or "+2" in ionisable_groups or "perm+" in ionisable_groups
    has_neg = "-1" in ionisable_groups or "-2" in ionisable_groups or "perm-" in ionisable_groups
    is_zwit = int(ref_charge == 0 and has_pos and has_neg)
    if is_zwit:
        return "zwitterionic", 1
    if ref_charge == 0:
        return "neutral", 0
    if ref_charge < 0:
        return "anionic", 0
    if ref_charge >= strong_cat:
        return "strong_cationic", 0
    return "cationic", 0


def main() -> None:
    argparse.ArgumentParser(description=__doc__).parse_args()

    with Run(STAGE, "01_tissue_properties", config="report") as run:
        tp = run.config["tissue_properties"]
        clogp_min = float(tp["clogp_moderate_min"])
        clogp_max = float(tp["clogp_moderate_max"])
        strong_cat = int(tp["strong_cation_charge"])
        cys_res = int(tp["cys269_residue"])
        cys_cut = float(tp["cys269_proximity_A"])

        for p in (SITE_TABLE, REF_TABLE, CAND_TABLE):
            if not p.exists():
                fail(f"required table missing: {p}")

        site_rows = {
            r["parent_chembl_id"]: r
            for r in csv.DictReader(SITE_TABLE.open(encoding="utf-8"))
        }
        ref_rows = {
            r["parent_chembl_id"]: r
            for r in csv.DictReader(REF_TABLE.open(encoding="utf-8"))
        }
        cands = list(csv.DictReader(CAND_TABLE.open(encoding="utf-8")))
        cands.sort(key=lambda r: int(r["rank"]))

        cys_cache: dict[str, np.ndarray] = {}
        out_rows: list[dict] = []

        for c in cands:
            sub = c["parent_chembl_id"]
            srow = site_rows.get(sub)
            rrow = ref_rows.get(sub)
            if not srow or not rrow:
                fail(f"{sub} ({c['pref_name']}) missing from site_rule or reference_charge table")

            smi = rrow["reference_smiles"]
            mol = Chem.MolFromSmiles(smi)
            if mol is None:
                fail(f"RDKit could not parse reference SMILES for {c['pref_name']}: {smi}")

            mw = round(float(Descriptors.MolWt(mol)), 2)
            clogp = round(float(Crippen.MolLogP(mol)), 2)
            tpsa = round(float(rdMolDescriptors.CalcTPSA(mol)), 1)
            hbd = int(Lipinski.NumHDonors(mol))
            hba = int(Lipinski.NumHAcceptors(mol))
            rot = int(Lipinski.NumRotatableBonds(mol))
            heavy = int(mol.GetNumHeavyAtoms())

            ref_q = int(rrow["reference_charge"])
            ion_groups = rrow.get("ionisable_groups") or ""
            cclass, is_zwit = charge_class(ref_q, ion_groups, strong_cat)

            entry, region = srow["valid_entry"], srow["valid_region"]
            key = f"{entry}_{region}"
            if key not in cys_cache:
                cys_cache[key] = cys_sg_coords(RECEPTORS / f"{key}.pdb", cys_res)
            sdf = POSES / f"{srow['valid_library_id']}_{entry}_{region}.sdf"
            lig_xyz, dock_q = docked_pose_info(sdf, int(srow["valid_pose_rank"]))

            cys_dist = None
            if lig_xyz is not None and len(cys_cache[key]):
                d2 = ((cys_cache[key][:, None, :] - lig_xyz[None, :, :]) ** 2).sum(-1)
                cys_dist = round(float(np.sqrt(d2.min())), 2)
            near_cys = int(cys_dist is not None and cys_dist <= cys_cut)

            anchors = (srow.get("site_anchors") or "").split()
            touches_arg119 = int(any(a.endswith("119") for a in anchors))
            anion_arg119_conflict = int(cclass == "anionic" and touches_arg119 == 1)

            if clogp > clogp_max:
                clogp_band = "high"
            elif clogp < clogp_min:
                clogp_band = "hydrophilic"
            else:
                clogp_band = "moderate"

            oral_flag = int(c.get("oral") == "1")
            out_rows.append({
                "rank": int(c["rank"]),
                "parent_chembl_id": sub,
                "pref_name": c["pref_name"],
                "control_role": c.get("control_role", ""),
                "routes": c["routes"],
                "oral": oral_flag,
                "mw": mw,
                "heavy_atoms": heavy,
                "clogp": clogp,
                "clogp_band": clogp_band,
                "tpsa": tpsa,
                "hbd": hbd,
                "hba": hba,
                "rotatable_bonds": rot,
                "reference_charge_ph71": ref_q,
                "docked_charge": "" if dock_q is None else dock_q,
                "is_zwitterion": is_zwit,
                "cartilage_charge_class": cclass,
                "ionisable_groups": ion_groups,
                "touches_arg119": touches_arg119,
                "anion_arg119_conflict": anion_arg119_conflict,
                "cys269_min_dist_A": "" if cys_dist is None else cys_dist,
                "near_cys269": near_cys,
            })

        paths.ensure(OUT_TABLE.parent)
        with OUT_TABLE.open("w", newline="", encoding="utf-8") as fh:
            w = csv.DictWriter(fh, fieldnames=list(out_rows[0].keys()))
            w.writeheader()
            w.writerows(out_rows)

        run.say(f"\nSO2.4 target-tissue heuristics across {len(out_rows)} shortlisted compounds")
        run.say("-" * 72)
        for cls_name, n in Counter(r["cartilage_charge_class"] for r in out_rows).most_common():
            run.count(f"charge class: {cls_name}", n)
        for band, n in Counter(r["clogp_band"] for r in out_rows).most_common():
            run.count(f"cLogP band ({clogp_min}..{clogp_max}): {band}", n)
        run.count("oral route recorded in ChEMBL", sum(r["oral"] for r in out_rows))
        run.count("anionic compounds touching Arg119 (charge conflict)", sum(r["anion_arg119_conflict"] for r in out_rows))
        run.count(f"docked pose within {cys_cut} A of Cys{cys_res} SG", sum(r["near_cys269"] for r in out_rows))

        run.say("\nControls (reference baseline for SO2.4):")
        for r in out_rows:
            if r["control_role"]:
                run.say(
                    f"  #{r['rank']:>2} {r['pref_name']:<14} MW {r['mw']:>6.1f}  "
                    f"cLogP {r['clogp']:>5.2f} ({r['clogp_band']:<11})  "
                    f"TPSA {r['tpsa']:>5.1f}  q={r['reference_charge_ph71']:+d} ({r['cartilage_charge_class']:<8})  "
                    f"Cys269={r['cys269_min_dist_A']} A"
                )
        run.say(f"\nwritten  {OUT_TABLE}")


if __name__ == "__main__":
    main()
