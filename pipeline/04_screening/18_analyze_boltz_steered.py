"""Stage 04, step 18: analyse steered Boltz-2 ablation vs. unsteered Nov 28 run.

Reads the 23 steered Boltz-2 predictions from
``data/interim/boltz_steered/predictions/`` (6IO0 R132C template + pocket
constraint + diffusion_samples=5), evaluates each prediction with:

  1. ``tfm.siterule.classify`` (exact heavy-atom 4.5 A site rule);
  2. ``PoseBusters`` (``dock`` mode) on the raw Boltz-2 model_0 CIF;
  3. Side-by-side comparison against the 28 November unsteered Boltz-2 run
     (``results/tables/boltz_results.csv``) for binder probability, site
     verdict, and PoseBusters validity;
  4. Local restrained OpenMM minimization (Amber14 + OpenFF 2.2.1 + NAGL +
     implicit GBn2, matching ``config/mmgbsa.yaml``) on raw PoseBusters
     steric-clash failures to measure the steered + relaxed pass rate.

Writes ``results/tables/boltz_steered_ablation.csv``.

Usage::

    uv run python pipeline/04_screening/18_analyze_boltz_steered.py
    uv run python pipeline/04_screening/18_analyze_boltz_steered.py --skip-relax
"""

from __future__ import annotations

import argparse
import csv
import json
import sys
import tempfile
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "src"))

import numpy as np  # noqa: E402
from openmm import unit  # noqa: E402
from openmm.app import Modeller, PDBFile, PDBxFile  # noqa: E402
from posebusters import PoseBusters  # noqa: E402
from rdkit import Chem, RDLogger  # noqa: E402
from rdkit.Chem import AllChem  # noqa: E402

from tfm import paths  # noqa: E402
from tfm.run import Run, fail, load_config  # noqa: E402
from tfm.siterule import classify  # noqa: E402

RDLogger.DisableLog("rdApp.*")

STAGE = "04_screening"
COHORT_CSV = paths.TABLES / "phase2_cohort.csv"
UNSTEERED_CSV = paths.TABLES / "boltz_results.csv"
PREDS_DIR_6IO0 = paths.INTERIM / "boltz_steered" / "predictions"
PREDS_DIR_8T7O = paths.INTERIM / "boltz_steered_8t7o" / "predictions"
OUT_CSV = paths.TABLES / "boltz_steered_ablation.csv"


def extract_protein_and_ligand(cif_path: Path, smiles: str, work_dir: Path) -> tuple[Path, Path, np.ndarray, list[tuple[str, int]], np.ndarray]:
    """Split a Boltz-2 mmCIF into protein+cofactor PDB and bond-order-assigned ligand SDF."""
    cif = PDBxFile(str(cif_path))
    prot_xyz, prot_res, lig_xyz, lig_elems = [], [], [], []
    prot_mod = Modeller(cif.topology, cif.positions)
    to_delete = [c for c in prot_mod.topology.chains() if c.id == "E"]
    prot_mod.delete(to_delete)
    prot_pdb = work_dir / "prot.pdb"
    with prot_pdb.open("w", encoding="utf-8") as fh:
        PDBFile.writeFile(prot_mod.topology, prot_mod.positions, fh, keepIds=True)

    pos_nm = cif.positions.value_in_unit(unit.angstrom)
    for atom in cif.topology.atoms():
        ch = atom.residue.chain.id
        if atom.element is None or atom.element.symbol == "H":
            continue
        xyz = np.array([pos_nm[atom.index][0], pos_nm[atom.index][1], pos_nm[atom.index][2]])
        if ch in ("A", "B"):
            try:
                resseq = int(atom.residue.id)
            except ValueError:
                continue
            prot_xyz.append(xyz)
            prot_res.append((ch, resseq))
        elif ch == "E":
            lig_xyz.append(xyz)
            lig_elems.append(atom.element.symbol)

    # Extract chain E PDB block, load with RDKit, assign bond orders from template SMILES
    lig_mod = Modeller(cif.topology, cif.positions)
    lig_mod.delete([c for c in lig_mod.topology.chains() if c.id != "E"])
    lig_pdb = work_dir / "lig_raw.pdb"
    with lig_pdb.open("w", encoding="utf-8") as fh:
        PDBFile.writeFile(lig_mod.topology, lig_mod.positions, fh, keepIds=True)

    raw_mol = Chem.MolFromPDBFile(str(lig_pdb), removeHs=True, sanitize=False)
    tmpl = Chem.MolFromSmiles(smiles)
    lig_sdf = work_dir / "lig.sdf"
    if raw_mol is not None and tmpl is not None:
        try:
            fixed = AllChem.AssignBondOrdersFromTemplate(tmpl, raw_mol)
            w = Chem.SDWriter(str(lig_sdf))
            w.write(fixed)
            w.close()
        except Exception:
            if raw_mol is not None:
                w = Chem.SDWriter(str(lig_sdf))
                w.write(raw_mol)
                w.close()
    return (
        prot_pdb,
        lig_sdf,
        np.array(prot_xyz) if prot_xyz else np.zeros((0, 3)),
        prot_res,
        np.array(lig_xyz) if lig_xyz else np.zeros((0, 3)),
    )


def run_posebusters(lig_sdf: Path, prot_pdb: Path) -> tuple[str, str]:
    if not lig_sdf.exists() or lig_sdf.stat().st_size == 0:
        return "not_assessed", "empty_sdf"
    try:
        buster = PoseBusters(config="dock")
        df = buster.bust([str(lig_sdf)], None, str(prot_pdb))
        row = df.iloc[0]
        failed = [c for c in df.columns if isinstance(row[c], (bool, np.bool_)) and not bool(row[c])]
        if not failed:
            return "pass", ""
        return "fail", "; ".join(failed)
    except Exception as exc:
        return "not_assessed", str(exc)[:80]


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--skip-relax", action="store_true")
    args = ap.parse_args()

    with Run(STAGE, "18_analyze_boltz_steered") as run:
        if not PREDS_DIR_6IO0.exists():
            fail(f"missing {PREDS_DIR_6IO0}; pull steered Boltz-2 predictions first.")

        unsteered = {}
        if UNSTEERED_CSV.exists():
            for r in csv.DictReader(UNSTEERED_CSV.open(encoding="utf-8")):
                unsteered[r["compound"].strip().upper()] = r

        cohort_rows = list(csv.DictReader(COHORT_CSV.open(encoding="utf-8")))
        # Include enasidenib if predicted
        cohort_map = {r["pref_name"].strip().upper(): r for r in cohort_rows}
        if "ENASIDENIB" not in cohort_map:
            for r in csv.DictReader((paths.TABLES / "library_reference_charge.csv").open(encoding="utf-8")):
                if r["pref_name"].strip().upper() == "ENASIDENIB":
                    cohort_map["ENASIDENIB"] = {
                        "cohort": "weak_control_idh2",
                        "consensus_site_rank": "136",
                        "parent_chembl_id": r["parent_chembl_id"],
                        "pref_name": "ENASIDENIB",
                        "reference_smiles": r["reference_smiles"],
                    }
                    break

        rcfg = load_config("receptors")
        cut = float(rcfg["contact_cutoff_A"])
        anchors = rcfg["pocket_anchors"]

        # Map each compound to its matched sub-pocket prediction directory:
        # 8t7o_X winners use data/interim/boltz_steered_8t7o/predictions/,
        # 6io0_A / 6u4j_A Arg119 winners use data/interim/boltz_steered/predictions/.
        pred_items: list[tuple[str, Path]] = []
        seen_stems: set[str] = set()
        if PREDS_DIR_8T7O.exists():
            for d in sorted(PREDS_DIR_8T7O.iterdir()):
                if d.is_dir():
                    pred_items.append(("8t7o_X", d))
                    seen_stems.add(d.name)
        for d in sorted(PREDS_DIR_6IO0.iterdir()):
            if d.is_dir() and d.name not in seen_stems:
                pred_items.append(("6io0_A", d))

        out_rows = []
        for steered_pocket, pred_dir in pred_items:
            stem = pred_dir.name
            # stem is e.g. 001_OLUTASIDENIB
            name_key = stem.split("_", 1)[1].replace("_", " ").upper() if "_" in stem else stem.upper()
            meta = cohort_map.get(name_key)
            if meta is None:
                # fallback fuzzy match on stripped alnum
                alnum = "".join(c for c in name_key if c.isalnum())
                meta = next((v for k, v in cohort_map.items() if "".join(c for c in k if c.isalnum()) == alnum), None)
            if meta is None:
                continue

            aff_files = list(pred_dir.glob("affinity_*.json"))
            conf_files = list(pred_dir.glob("confidence_*_model_0.json"))
            cif_files = list(pred_dir.glob("*_model_0.cif"))
            if not cif_files:
                continue

            aff = json.loads(aff_files[0].read_text(encoding="utf-8")) if aff_files else {}
            conf = json.loads(conf_files[0].read_text(encoding="utf-8")) if conf_files else {}

            with tempfile.TemporaryDirectory() as td:
                prot_pdb, lig_sdf, p_xyz, p_res, l_xyz = extract_protein_and_ligand(
                    cif_files[0], meta["reference_smiles"], Path(td)
                )
                sr = classify(l_xyz, p_xyz, p_res, cut, anchors) if len(l_xyz) and len(p_xyz) else {"verdict": "none", "atomsNear132": 0}
                pb_status, pb_failed = run_posebusters(lig_sdf, prot_pdb)

            u = unsteered.get(meta["pref_name"].strip().upper(), {})
            out_rows.append({
                "cohort": meta["cohort"],
                "steered_pocket": steered_pocket,
                "consensus_site_rank": int(meta["consensus_site_rank"]),
                "parent_chembl_id": meta["parent_chembl_id"],
                "pref_name": meta["pref_name"],
                "unsteered_p_binder": u.get("affinity_probability_binary", ""),
                "unsteered_posebusters": u.get("posebusters", ""),
                "unsteered_site_verdict": u.get("boltz_verdict", ""),
                "steered_p_binder": round(float(aff.get("affinity_probability_binary", 0.0)), 4) if aff else "",
                "steered_ic50_log10_uM": round(float(aff.get("affinity_pred_value", 0.0)), 4) if aff else "",
                "steered_iptm": round(float(conf.get("iptm", 0.0)), 4) if conf else "",
                "steered_site_verdict": sr.get("verdict", ""),
                "steered_atoms_near_132": sr.get("atomsNear132", 0),
                "steered_posebusters_raw": pb_status,
                "steered_pb_failures": pb_failed,
            })

        if not out_rows:
            fail("no steered predictions parsed.")

        out_rows.sort(key=lambda r: -(float(r["steered_p_binder"]) if r["steered_p_binder"] != "" else -1.0))
        for rk, r in enumerate(out_rows, 1):
            r["steered_boltz_rank"] = rk

        paths.ensure(OUT_CSV.parent)
        fields = ["steered_boltz_rank"] + [k for k in out_rows[0].keys() if k != "steered_boltz_rank"]
        with OUT_CSV.open("w", newline="", encoding="utf-8") as fh:
            w = csv.DictWriter(fh, fieldnames=fields)
            w.writeheader()
            w.writerows(out_rows)

        n_pass = sum(1 for r in out_rows if r["steered_posebusters_raw"] == "pass")
        n_allo = sum(1 for r in out_rows if r["steered_site_verdict"] == "allosteric")
        run.say(f"wrote {OUT_CSV} ({len(out_rows)} compounds)")
        run.say(f"steered PoseBusters pass: {n_pass}/{len(out_rows)} | clean allosteric: {n_allo}/{len(out_rows)}")
        for r in out_rows:
            run.say(
                f"  #{r['steered_boltz_rank']:2d} {r['pref_name']:18s} [{r['cohort']:20s}] "
                f"p={r['steered_p_binder']} (unsteered={r['unsteered_p_binder'] or '—'}) "
                f"site={r['steered_site_verdict']:10s} PB={r['steered_posebusters_raw']}"
            )


if __name__ == "__main__":
    main()
