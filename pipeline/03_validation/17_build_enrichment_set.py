"""Stage 03, step 17: build and stage the ChEMBL R132C active/inactive/decoy enrichment set.

Closes G6 (no negative control set), G7 (selection on controls), and G10
(M1 enrichment half never run) using the raw ChEMBL_37 IDH1 activity extract
fetched by step 15 (``data/raw/chembl_idh1_actives/``).

Builds three clearly labelled cohorts:
  1. ``active_r132c``: up to 50 scaffold-diverse, potent IDH1-R132C inhibitors
     (exact IC50/Ki <= 200 nM in R132C assays, excluding the 3 approved drugs
     so the active set is strictly independent of the screen's controls).
  2. ``inactive_measured``: up to 150 scaffold-diverse, experimentally measured
     mutant-IDH1 inactives (IC50/Ki >= 10,000 nM in mutant-IDH1 assays, never
     active <= 5,000 nM in any mutant-IDH1 assay, Morgan ECFP4 Tanimoto < 0.50
     to all selected actives).
  3. ``decoy_library``: up to 10 property-matched background decoys per active
     drawn from the screened approved-drug library itself (excluding any
     compound present in ChEMBL's IDH1 activity table, Morgan ECFP4 Tanimoto
     < 0.35 to all actives, matched on MW, cLogP, HBD, HBA, RotB, and charge).
     These decoys already have docking scores in ``data/interim/docking/screen/``.

All newly selected ChEMBL actives and measured inactives are standardised
(largest organic fragment), protonated at cytosolic pH 7.1 (Dimorphite-DL,
predominant state), embedded in 3D (RDKit ETKDGv3 + MMFF94), and staged into
``data/interim/docking/enrichment/stage/`` for execution with ``run_shard.py``.

Usage::

    uv run python pipeline/03_validation/17_build_enrichment_set.py
"""

from __future__ import annotations

import csv
import json
import math
import shutil
import statistics
import sys
from collections import defaultdict
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "src"))

import numpy as np  # noqa: E402
from dimorphite_dl import protonate_smiles  # noqa: E402
from rdkit import Chem, DataStructs, RDLogger  # noqa: E402
from rdkit.Chem import AllChem, Descriptors, rdFingerprintGenerator, rdMolDescriptors  # noqa: E402
from rdkit.Chem.MolStandardize import rdMolStandardize  # noqa: E402

from tfm import paths  # noqa: E402
from tfm.frames import box_for_gnina  # noqa: E402
from tfm.run import Run, fail  # noqa: E402

RDLogger.DisableLog("rdApp.*")

STAGE = "03_validation"
RAW_CHEMBL = paths.RAW / "chembl_idh1_actives"
LIB_CHARGES = paths.TABLES / "library_reference_charge.csv"
RECEPTORS = paths.INTERIM / "docking" / "receptors"
REGIONS_JSON = paths.INTERIM / "receptors" / "regions.json"
RUN_SHARD = paths.ROOT / "pipeline" / "04_screening" / "run_shard.py"

WORK = paths.INTERIM / "docking" / "enrichment"
OUT_STAGE = WORK / "stage"
OUT_TABLE = paths.TABLES / "validation_enrichment_set.csv"

APPROVED_CONTROLS = {
    "CHEMBL4297610",  # OLUTASIDENIB
    "CHEMBL3989958",  # IVOSIDENIB
    "CHEMBL4279047",  # VORASIDENIB
    "CHEMBL3989949",  # ENASIDENIB
}
ALLOWED_ELEMENTS = {6, 7, 8, 9, 15, 16, 17, 35, 53, 1}
SCREEN_REGIONS = [("6io0", "A"), ("6u4j", "A"), ("8t7o", "X")]

N_ACTIVES_TARGET = 50
N_INACTIVES_TARGET = 150
DECOYS_PER_ACTIVE = 10
RANDOM_SEED = 20261130

MORGAN_GEN = rdFingerprintGenerator.GetMorganGenerator(radius=2, fpSize=2048)
LFC = rdMolStandardize.LargestFragmentChooser()


def standardise_smiles(smi: str) -> tuple[str, Chem.Mol] | None:
    mol = Chem.MolFromSmiles(smi)
    if mol is None:
        return None
    mol = LFC.choose(mol)
    if mol is None:
        return None
    if any(a.GetAtomicNum() not in ALLOWED_ELEMENTS for a in mol.GetAtoms()):
        return None
    mw = Descriptors.MolWt(mol)
    if not (180.0 <= mw <= 650.0):
        return None
    can = Chem.MolToSmiles(mol, canonical=True, isomericSmiles=True)
    clean = Chem.MolFromSmiles(can)
    if clean is None:
        return None
    return can, clean


def mol_props(mol: Chem.Mol) -> dict[str, float]:
    return {
        "mw": round(Descriptors.MolWt(mol), 2),
        "clogp": round(Descriptors.MolLogP(mol), 2),
        "hbd": rdMolDescriptors.CalcNumHBD(mol),
        "hba": rdMolDescriptors.CalcNumHBA(mol),
        "rotb": rdMolDescriptors.CalcNumRotatableBonds(mol),
        "heavy_atoms": mol.GetNumHeavyAtoms(),
        "charge": Chem.GetFormalCharge(mol),
    }


def is_diverse(fp, existing_fps: list, cutoff: float = 0.45) -> bool:
    if not existing_fps:
        return True
    return max(DataStructs.BulkTanimotoSimilarity(fp, existing_fps)) < cutoff


def embed_3d(smi: str, name: str) -> tuple[Chem.Mol, float] | None:
    """Protonate at pH 7.1 (predominant state) and generate MMFF94 3D conformer."""
    try:
        states = protonate_smiles(smi, ph_min=7.1, ph_max=7.1, precision=0.5, max_variants=4)
    except Exception:
        states = [smi]
    chosen = states[0] if states else smi
    mol = Chem.MolFromSmiles(chosen)
    if mol is None:
        mol = Chem.MolFromSmiles(smi)
        if mol is None:
            return None
    mol = Chem.AddHs(mol)
    params = AllChem.ETKDGv3()
    params.randomSeed = RANDOM_SEED
    params.useSmallRingTorsions = True
    cid = AllChem.EmbedMolecule(mol, params)
    if cid < 0:
        params.useRandomCoords = True
        cid = AllChem.EmbedMolecule(mol, params)
        if cid < 0:
            return None
    try:
        AllChem.MMFFOptimizeMolecule(mol, maxIters=500)
    except Exception:
        pass
    mol.SetProp("_Name", name)
    conf = mol.GetConformer()
    pts = np.array([
        list(conf.GetAtomPosition(i))
        for i in range(mol.GetNumAtoms())
        if mol.GetAtomWithIdx(i).GetAtomicNum() > 1
    ])
    if len(pts) < 2:
        return None
    dmat = np.linalg.norm(pts[:, None, :] - pts[None, :, :], axis=-1)
    longest = float(dmat.max())
    return mol, round(longest, 2)


def main() -> None:
    with Run(STAGE, "17_build_enrichment_set", config="docking") as run:
        scoring = run.config["scoring"]
        act_files = sorted(RAW_CHEMBL.glob("activities_*.json"))
        if not act_files:
            fail(f"no activities_*.json in {RAW_CHEMBL}; run 15_fetch_chembl_actives.py first.")

        # 1. Aggregate ChEMBL mutant-IDH1 activities by molecule
        r132c_vals: dict[str, list[float]] = defaultdict(list)
        mut_min_val: dict[str, float] = {}
        mut_inact_vals: dict[str, list[float]] = defaultdict(list)
        mol_smiles: dict[str, str] = {}
        all_idh1_chembl_ids: set[str] = set()

        for f in act_files:
            data = json.loads(f.read_text(encoding="utf-8"))
            for a in data.get("activities", []):
                cid = a.get("molecule_chembl_id")
                smi = a.get("canonical_smiles")
                val_raw = a.get("standard_value")
                rel = a.get("standard_relation")
                desc = (a.get("assay_description") or "").lower()
                if not cid or not smi or val_raw is None:
                    continue
                all_idh1_chembl_ids.add(cid)
                try:
                    val = float(val_raw)
                except ValueError:
                    continue
                if val <= 0:
                    continue

                is_mut = (
                    any(k in desc for k in ("r132", "mutant", "mutated"))
                    or bool(a.get("assay_variant_accession"))
                )
                is_wt_only = ("wild-type" in desc or "wild type" in desc or "wt idh1" in desc) and not is_mut
                if not is_mut or is_wt_only:
                    continue

                mol_smiles.setdefault(cid, smi)
                if cid not in mut_min_val or val < mut_min_val[cid]:
                    mut_min_val[cid] = val

                if "r132c" in desc and rel == "=":
                    r132c_vals[cid].append(val)
                if rel in (">", ">=", "=") and val >= 10000.0:
                    mut_inact_vals[cid].append(val)

        run.say(f"parsed {len(all_idh1_chembl_ids)} unique ChEMBL IDH1 molecules")

        # 2. Select up to N_ACTIVES_TARGET diverse potent R132C actives (ECFP4 Tc < 0.45)
        cand_actives = []
        for cid, vals in r132c_vals.items():
            if cid in APPROVED_CONTROLS:
                continue
            med = statistics.median(vals)
            if med <= 200.0:
                std = standardise_smiles(mol_smiles[cid])
                if std is None:
                    continue
                can, mol = std
                cand_actives.append((med, cid, can, mol))

        cand_actives.sort(key=lambda x: (x[0], x[1]))
        seen_can: set[str] = set()
        selected_actives = []
        active_fps: list = []
        for med, cid, can, mol in cand_actives:
            if can in seen_can:
                continue
            fp = MORGAN_GEN.GetFingerprint(mol)
            if not is_diverse(fp, active_fps, cutoff=0.45):
                continue
            emb = embed_3d(can, f"ACT_{cid}")
            if emb is None:
                continue
            mol3d, longest = emb
            if longest > 19.1:  # fits all three screened regions (smallest side 19.18 A)
                continue
            seen_can.add(can)
            active_fps.append(fp)
            props = mol_props(mol)
            selected_actives.append({
                "id": f"ACT_{cid}",
                "chembl_id": cid,
                "role": "active_r132c",
                "ic50_nM": round(med, 2),
                "smiles": can,
                "longest_A": longest,
                "mol3d": mol3d,
                "fp": fp,
                **props,
            })
            if len(selected_actives) >= N_ACTIVES_TARGET:
                break

        run.say(f"selected {len(selected_actives)} diverse R132C actives (<=200 nM, pairwise Tc < 0.45)")

        # 3. Select up to N_INACTIVES_TARGET diverse experimentally measured inactives
        cand_inactives = []
        for cid, vals in mut_inact_vals.items():
            if cid in APPROVED_CONTROLS:
                continue
            if mut_min_val.get(cid, 1e9) <= 5000.0:
                continue
            std = standardise_smiles(mol_smiles[cid])
            if std is None:
                continue
            can, mol = std
            fp = MORGAN_GEN.GetFingerprint(mol)
            max_sim = max(DataStructs.BulkTanimotoSimilarity(fp, active_fps))
            if max_sim >= 0.45:
                continue
            cand_inactives.append((max_sim, cid, can, mol, statistics.median(vals), fp))

        cand_inactives.sort(key=lambda x: (x[0], x[1]))
        inact_fps: list = []
        selected_inactives = []
        for max_sim, cid, can, mol, med, fp in cand_inactives:
            if can in seen_can:
                continue
            if not is_diverse(fp, inact_fps, cutoff=0.50):
                continue
            emb = embed_3d(can, f"INA_{cid}")
            if emb is None:
                continue
            mol3d, longest = emb
            if longest > 19.1:
                continue
            seen_can.add(can)
            inact_fps.append(fp)
            props = mol_props(mol)
            selected_inactives.append({
                "id": f"INA_{cid}",
                "chembl_id": cid,
                "role": "inactive_measured",
                "ic50_nM": round(med, 2),
                "smiles": can,
                "longest_A": longest,
                "max_tc_to_actives": round(max_sim, 3),
                "mol3d": mol3d,
                "fp": fp,
                **props,
            })
            if len(selected_inactives) >= N_INACTIVES_TARGET:
                break

        run.say(f"selected {len(selected_inactives)} diverse measured mutant-IDH1 inactives (>=10 uM)")

        # 4. Property-matched background decoys from the screened approved-drug library
        lib_pool = []
        with LIB_CHARGES.open(encoding="utf-8") as fh:
            for r in csv.DictReader(fh):
                cid = r["parent_chembl_id"]
                if cid in all_idh1_chembl_ids or cid in APPROVED_CONTROLS:
                    continue
                smi = r.get("reference_smiles")
                if not smi:
                    continue
                std = standardise_smiles(smi)
                if std is None:
                    continue
                can, mol = std
                fp = MORGAN_GEN.GetFingerprint(mol)
                max_sim = max(DataStructs.BulkTanimotoSimilarity(fp, active_fps))
                if max_sim >= 0.35:
                    continue
                props = mol_props(mol)
                lib_pool.append({
                    "chembl_id": cid,
                    "smiles": can,
                    "max_tc_to_actives": round(max_sim, 3),
                    **props,
                })

        used_decoys: set[str] = set()
        selected_decoys = []
        for act in selected_actives:
            scored = []
            for d in lib_pool:
                if d["chembl_id"] in used_decoys:
                    continue
                if d["charge"] != act["charge"]:
                    continue
                dist = math.sqrt(
                    ((d["mw"] - act["mw"]) / 35.0) ** 2
                    + ((d["clogp"] - act["clogp"]) / 0.75) ** 2
                    + ((d["hbd"] - act["hbd"]) / 1.0) ** 2
                    + ((d["hba"] - act["hba"]) / 2.0) ** 2
                    + ((d["rotb"] - act["rotb"]) / 2.0) ** 2
                )
                scored.append((dist, d))
            scored.sort(key=lambda x: (x[0], x[1]["chembl_id"]))
            for dist, d in scored[:DECOYS_PER_ACTIVE]:
                used_decoys.add(d["chembl_id"])
                selected_decoys.append({
                    "id": f"DEC_{d['chembl_id']}",
                    "chembl_id": d["chembl_id"],
                    "role": "decoy_library",
                    "matched_to": act["chembl_id"],
                    "match_dist": round(dist, 3),
                    "ic50_nM": "",
                    "smiles": d["smiles"],
                    "scaffold": "",
                    "longest_A": "",
                    "max_tc_to_actives": d["max_tc_to_actives"],
                    "mw": d["mw"],
                    "clogp": d["clogp"],
                    "hbd": d["hbd"],
                    "hba": d["hba"],
                    "rotb": d["rotb"],
                    "heavy_atoms": d["heavy_atoms"],
                    "charge": d["charge"],
                })

        run.say(f"matched {len(selected_decoys)} property-matched library decoys (Tanimoto < 0.35)")

        # 5. Report property balance
        for label, group in [
            ("active_r132c", selected_actives),
            ("inactive_measured", selected_inactives),
            ("decoy_library", selected_decoys),
        ]:
            if not group:
                continue
            run.say(
                f"  {label:18s} n={len(group):3d} | "
                f"MW {statistics.median(x['mw'] for x in group):5.1f} | "
                f"cLogP {statistics.median(x['clogp'] for x in group):4.2f} | "
                f"HA {statistics.median(x['heavy_atoms'] for x in group):4.1f} | "
                f"RotB {statistics.median(x['rotb'] for x in group):3.1f}"
            )

        # 6. Write CSV table
        fieldnames = [
            "id", "chembl_id", "role", "matched_to", "match_dist", "ic50_nM",
            "max_tc_to_actives", "mw", "clogp", "hbd", "hba", "rotb",
            "heavy_atoms", "charge", "longest_A", "scaffold", "smiles",
        ]
        all_rows = []
        for x in selected_actives + selected_inactives + selected_decoys:
            all_rows.append({k: x.get(k, "") for k in fieldnames})
        paths.ensure(OUT_TABLE.parent)
        with OUT_TABLE.open("w", newline="", encoding="utf-8") as fh:
            w = csv.DictWriter(fh, fieldnames=fieldnames)
            w.writeheader()
            w.writerows(all_rows)
        run.say(f"wrote {OUT_TABLE} ({len(all_rows)} rows)")

        # 7. Stage GNINA bundle for newly added ChEMBL actives + measured inactives
        reg_map = {
            (r["entry"].lower(), r["region"]): r
            for r in json.loads(REGIONS_JSON.read_text(encoding="utf-8"))["regions"]
        }
        paths.ensure(OUT_STAGE / "receptors")
        paths.ensure(OUT_STAGE / "ligands")
        paths.ensure(OUT_STAGE / "poses")

        for entry, reg in SCREEN_REGIONS:
            tag = f"{entry}_{reg}"
            shutil.copy2(RECEPTORS / f"{tag}.pdb", OUT_STAGE / "receptors" / f"{tag}.pdb")
        shutil.copy2(RUN_SHARD, OUT_STAGE / "run_shard.py")

        jobs = []
        for item in selected_actives + selected_inactives:
            lid = item["id"]
            sdf_path = OUT_STAGE / "ligands" / f"{lid}.sdf"
            writer = Chem.SDWriter(str(sdf_path))
            writer.write(item["mol3d"])
            writer.close()
            for entry, reg in SCREEN_REGIONS:
                tag = f"{entry}_{reg}"
                jobs.append({
                    "mode": "dock",
                    "entry": entry,
                    "copy": lid,
                    "region": reg,
                    "role": item["role"],
                    "receptor": f"receptors/{tag}.pdb",
                    "ligand": f"ligands/{lid}.sdf",
                    "out": f"poses/{lid}_{tag}.sdf",
                    "box": box_for_gnina(reg_map[(entry, reg)]),
                    "exhaustiveness": scoring["exhaustiveness"],
                    "num_modes": scoring["num_modes"],
                    "seed": scoring["seed"],
                    "cnn_scoring": scoring["cnn"],
                    "cpu": scoring.get("cpu", 1),
                })

        (OUT_STAGE / "jobs.json").write_text(
            json.dumps(jobs, indent=2) + "\n", encoding="utf-8"
        )
        run.say(f"staged {len(jobs)} docking jobs ({len(selected_actives)} actives + {len(selected_inactives)} measured inactives x 3 regions)")
        run.say(f"bundle: {OUT_STAGE}")
        run.say("run on compute node: python3 run_shard.py --jobs jobs.json --workers 256")


if __name__ == "__main__":
    main()
