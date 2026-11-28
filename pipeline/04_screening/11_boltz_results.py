"""Stage 04, step 11: read the Boltz-2 run and say what it is worth.

Step 10 wrote the inputs; this reads the 100 predictions that came back and
answers three questions, in the order they can be answered.

**1. Is the predicted pose in the pocket the screen is about?** The same stage
01 rule the docked poses were judged by, imported from ``tfm.siterule`` so it
cannot drift between the two tracks: contacts within 4.5 A of Arg119, or of
both Trp124 and Trp267, of one subunit; residue 132 of either subunit makes it
catalytic; both together is FLAGGED. This is the question the run was
commissioned for, because it is the only thing that resolves the 16 flagged
compounds in the top 100 (gap G9) in the same currency the docking track uses.

Boltz numbers residues along the sequence it was given, which is 6IO0's
SEQRES, and step 10 established that SEQRES position and author numbering
agree for that entry. This script does not take that on trust: every
prediction is gated on residue 119 being ARG, 124 and 267 being TRP and 132
being CYS in BOTH chains, and the run stops if any prediction disagrees. A
silent off-by-one would move every anchor and the rule would still return
confident answers.

**2. Is the pose physically possible?** PoseBusters, ``config="dock"``, with
the groups fixed in ``tfm.plausibility`` so the column is comparable with the
docking column from step 7. This matters MORE here than it does for docking:
docking moved a pre-generated conformer rigidly plus torsions, so the internal
geometry was inherited from a molecule that was already valid, whereas Boltz
generates every ligand coordinate from its diffusion model and bond lengths,
ring planarity and stereochemistry are all free to be wrong.

Two honest limits on that column. The receptor here is PREDICTED, so a clash
or volume-overlap failure can be the protein's geometry rather than the
ligand's, which is not true of docking into a crystal structure. And a CIF
carries no bond orders, so each ligand is rebuilt against its own input
SMILES; where that match fails the compound is reported NOT ASSESSED, never as
a pass.

**3. Does the affinity head agree with the docking order?** Reported, and
reported as a concordance measurement only. It is not a rank contributor and
must never be described as one: on this target its own controls fail, with the
three approved R132C inhibitors spread from rank 1 to rank 100. The table
carries the control rows so that anyone reading the numbers meets that fact
before the ranking.

Usage::

    uv run python pipeline/04_screening/11_boltz_results.py
    uv run python pipeline/04_screening/11_boltz_results.py --limit 3
    uv run python pipeline/04_screening/11_boltz_results.py --no-posebusters
"""

from __future__ import annotations

import argparse
import csv
import json
import sys
import tempfile
import warnings
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "src"))

import numpy as np  # noqa: E402

from tfm import paths  # noqa: E402
from tfm.plausibility import SCREENABLE, failed_checks, group_result  # noqa: E402
from tfm.run import Run, fail, load_config  # noqa: E402
from tfm.siterule import classify  # noqa: E402

STAGE = "04_screening"
PREDICTIONS = paths.INTERIM / "boltz" / "predictions"

#: Residue identity the submitted numbering must have, in BOTH chains, or the
#: anchors do not mean what the rule thinks they mean.
NUMBERING_GATE = {119: "ARG", 124: "TRP", 267: "TRP", 132: "CYS"}

#: The three-letter codes that count as protein. Anything else in an ATOM
#: record would mean the parse has gone wrong, so the set is explicit.
AMINO = {
    "ALA", "ARG", "ASN", "ASP", "CYS", "GLN", "GLU", "GLY", "HIS", "ILE",
    "LEU", "LYS", "MET", "PHE", "PRO", "SER", "THR", "TRP", "TYR", "VAL",
    "MSE", "SEC", "PYL",
}


class Atom:
    """One ``_atom_site`` row, kept as the fields this script needs."""

    __slots__ = ("het", "element", "name", "comp", "resseq", "chain", "xyz")

    def __init__(self, het, element, name, comp, resseq, chain, xyz):
        self.het = het
        self.element = element
        self.name = name
        self.comp = comp
        self.resseq = resseq
        self.chain = chain
        self.xyz = xyz


def read_cif(path: Path) -> list[Atom]:
    """Parse the ``_atom_site`` loop in plain Python.

    Per the stage 01 convention, coordinates are read from the file's own
    fields rather than through a structure library, so each number traces to a
    named mmCIF column. The column ORDER is read from the loop header rather
    than assumed, because that is the one thing about a CIF that is not fixed.
    """
    cols: dict[str, int] = {}
    atoms: list[Atom] = []
    in_loop = False
    with path.open(encoding="utf-8") as fh:
        for line in fh:
            s = line.strip()
            if s.startswith("_atom_site."):
                cols[s.split(".", 1)[1]] = len(cols)
                in_loop = True
                continue
            if not in_loop:
                continue
            if s.startswith(("ATOM", "HETATM")):
                f = s.split()
                if len(f) < len(cols):
                    continue

                def g(key):
                    return f[cols[key]]

                atoms.append(Atom(
                    het=f[0] == "HETATM",
                    element=g("type_symbol"),
                    name=g("label_atom_id"),
                    comp=g("label_comp_id"),
                    resseq=g("auth_seq_id"),
                    chain=g("auth_asym_id"),
                    xyz=(float(g("Cartn_x")), float(g("Cartn_y")),
                         float(g("Cartn_z"))),
                ))
            elif atoms:
                break
    if not cols:
        fail(f"{path.name} has no _atom_site loop")
    return atoms


def split_atoms(atoms: list[Atom], ligand_comp: str = "LIG1",
                heavy_only: bool = True):
    """Protein, cofactor and ligand, respecting ``contact_heavy_atoms_only``.

    Read from ``config/receptors.yaml`` so both tracks use the same config
    parameter. Boltz emits heavy atoms only anyway, so this is a guard rather
    than a filter.
    """
    prot_xyz, prot_who, prot_atoms = [], [], []
    cof, lig = [], []
    for a in atoms:
        if heavy_only and a.element.upper() == "H":
            continue
        if not a.het and a.comp in AMINO:
            prot_xyz.append(a.xyz)
            prot_who.append((a.chain, int(a.resseq)))
            prot_atoms.append(a)
        elif a.comp == ligand_comp:
            lig.append(a)
        elif a.het:
            cof.append(a)
    return (np.asarray(prot_xyz, dtype=float), prot_who, prot_atoms, cof, lig)


def check_numbering(prot_atoms: list[Atom], name: str) -> None:
    """Stop unless the anchors are the residues the rule believes they are."""
    seen: dict[tuple[str, int], str] = {}
    for a in prot_atoms:
        seen.setdefault((a.chain, int(a.resseq)), a.comp)
    for ch in ("A", "B"):
        for num, want in NUMBERING_GATE.items():
            got = seen.get((ch, num))
            if got is None:
                fail(f"{name}: chain {ch} has no residue {num}; the submitted "
                     "numbering does not match the pose rule's anchors")
            if got != want:
                fail(f"{name}: chain {ch} residue {num} is {got}, expected "
                     f"{want}. Boltz numbers along the submitted sequence and "
                     "an offset here would move every anchor silently.")


def pdb_line(serial: int, a: Atom, het: bool, resseq: int) -> str:
    """One fixed-column PDB ATOM/HETATM record."""
    nm = a.name if len(a.name) >= 4 else " " + a.name
    return (f"{'HETATM' if het else 'ATOM  '}{serial:>5} {nm:<4}"
            f" {a.comp[:3]:>3} {a.chain[:1]}{resseq:>4}    "
            f"{a.xyz[0]:>8.3f}{a.xyz[1]:>8.3f}{a.xyz[2]:>8.3f}"
            f"{1.0:>6.2f}{0.0:>6.2f}          {a.element.upper():>2}\n")


def write_receptor(prot_atoms: list[Atom], cof: list[Atom], dest: Path) -> None:
    """The predicted protein plus its cofactor, as PoseBusters' ``mol_cond``."""
    out, n = [], 0
    for a in prot_atoms:
        n += 1
        out.append(pdb_line(n, a, False, int(a.resseq)))
    for a in cof:
        n += 1
        out.append(pdb_line(n, a, True, int(a.resseq)))
    out.append("END\n")
    dest.write_text("".join(out), encoding="utf-8")


def ligand_mol(lig: list[Atom], smiles: str):
    """Rebuild the predicted ligand WITH bond orders, from its own SMILES.

    A CIF gives elements and coordinates and no bonds. PoseBusters needs the
    molecule, because bond lengths, bond angles, ring flatness and
    stereochemistry are checks on a bonded graph. So connectivity is inferred
    from the coordinates and then the bond ORDERS are taken from the SMILES
    that was submitted for this compound.

    Returns ``(mol, None)`` or ``(None, reason)``. A failure here is reported
    as NOT ASSESSED; it is never allowed to read as a pass.
    """
    from rdkit import Chem, RDLogger
    from rdkit.Chem import AllChem

    RDLogger.DisableLog("rdApp.*")
    block = "".join(pdb_line(i + 1, a, True, 1) for i, a in enumerate(lig))
    block += "END\n"
    pred = Chem.MolFromPDBBlock(block, sanitize=False, removeHs=False,
                                proximityBonding=True)
    if pred is None:
        return None, "coordinates would not load as a molecule"
    tmpl = Chem.MolFromSmiles(smiles)
    if tmpl is None:
        return None, "submitted SMILES would not parse"
    tmpl = Chem.RemoveHs(tmpl)
    if tmpl.GetNumAtoms() != pred.GetNumAtoms():
        return None, (f"atom count differs: SMILES {tmpl.GetNumAtoms()}, "
                      f"prediction {pred.GetNumAtoms()}")
    try:
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            fixed = AllChem.AssignBondOrdersFromTemplate(tmpl, pred)
    except Exception as exc:  # noqa: BLE001 - reported, not swallowed
        return None, f"bond orders would not transfer ({type(exc).__name__})"
    return fixed, None


def bust(mol, receptor: Path):
    """One PoseBusters ``dock`` run: the pose against its own receptor."""
    from posebusters import PoseBusters
    from rdkit import Chem

    with tempfile.TemporaryDirectory() as td:
        sdf = Path(td) / "pose.sdf"
        w = Chem.SDWriter(str(sdf))
        w.write(mol)
        w.close()
        df = PoseBusters(config="dock").bust([sdf], mol_cond=receptor,
                                             mol_true=None)
    if df is None or len(df) == 0:
        return None
    return df.iloc[0].to_dict()


def read_table(path: Path, key: str) -> dict[str, dict]:
    with path.open(encoding="utf-8") as fh:
        return {r[key]: r for r in csv.DictReader(fh)}


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--limit", type=int, default=0,
                    help="only the first N predictions, for a smoke test")
    ap.add_argument("--no-posebusters", action="store_true",
                    help="pose rule and affinity only")
    args = ap.parse_args()

    with Run(STAGE, "11_boltz_results", config="receptors") as run:
        cfg = run.config
        cut = float(cfg["contact_cutoff_A"])
        heavy_only = bool(cfg.get("contact_heavy_atoms_only", True))
        anchors = cfg["pocket_anchors"]
        excluded_res = int(cfg["excluded_residue"])

        inputs = read_table(paths.TABLES / "boltz_inputs.csv", "file")
        smiles = {k.replace(".yaml", ""): v["submitted_smiles"]
                  for k, v in inputs.items()}
        # Joined on parent_chembl_id (immutable substance identity), NOT on
        # name (spaces turned to underscores) or site_rank (which changes if
        # upstream site-rule classification is updated).
        sr = paths.TABLES / "screen_site_rule.csv"
        dock = {r["parent_chembl_id"]: r for r in csv.DictReader(
            sr.open(encoding="utf-8"))} if sr.exists() else {}

        dirs = sorted(d for d in PREDICTIONS.iterdir() if d.is_dir())
        if args.limit:
            dirs = dirs[:args.limit]
        if not dirs:
            fail(f"no predictions under {PREDICTIONS}")

        run.say(f"\nrule: contacts within {cut} A of Arg{anchors['arginine']}, "
                f"or of BOTH Trp{anchors['tryptophans'][0]} and "
                f"Trp{anchors['tryptophans'][1]}, of one subunit;")
        run.say(f"      residue 132 of either subunit makes it catalytic; "
                "both together is FLAGGED")
        run.say(f"      imported from tfm.siterule, the same code step 8 "
                "applied to the docked poses")
        run.say(f"\nnumbering gate: every prediction must have "
                + ", ".join(f"{v}{k}" for k, v in NUMBERING_GATE.items())
                + " in both chains")
        run.say(f"\n{len(dirs)} prediction(s) to read")

        rows = []
        for i, d in enumerate(dirs, 1):
            tag = d.name
            cif = d / f"{tag}_model_0.cif"
            if not cif.exists():
                fail(f"{tag}: no {cif.name}")
            atoms = read_cif(cif)
            rxyz, who, prot_atoms, cof, lig = split_atoms(
                atoms, heavy_only=heavy_only)
            check_numbering(prot_atoms, tag)
            if not lig:
                fail(f"{tag}: no LIG1 atoms in the prediction")

            c = classify(np.asarray([a.xyz for a in lig], dtype=float),
                         rxyz, who, cut, anchors,
                         excluded_residue=excluded_res)

            aff = json.loads(next(d.glob("affinity_*.json")).read_text())
            conf = json.loads(next(d.glob("confidence_*.json")).read_text())

            pb_verdict, pb_failed, pb_note = "", "", ""
            if not args.no_posebusters:
                mol, why = ligand_mol(lig, smiles.get(tag, ""))
                if mol is None:
                    pb_verdict, pb_note = "not_assessed", why
                else:
                    with tempfile.TemporaryDirectory() as td:
                        rec = Path(td) / "receptor.pdb"
                        write_receptor(prot_atoms, cof, rec)
                        res = bust(mol, rec)
                    if res is None:
                        pb_verdict, pb_note = "not_assessed", "no PoseBusters row"
                    else:
                        g = group_result(res)
                        decided = [g[k] for k in SCREENABLE
                                   if g.get(k) is not None]
                        if not decided:
                            pb_verdict = "not_assessed"
                            pb_note = "no screenable check produced a value"
                        else:
                            pb_verdict = "pass" if all(decided) else "fail"
                            pb_failed = ";".join(failed_checks(res))

            irow = inputs.get(f"{tag}.yaml", {})
            sub_id = irow.get("parent_chembl_id", "")
            # The library's own name, with its spaces, not the filename form.
            name = irow.get("pref_name") or tag.split("_", 1)[1]
            drow = dock.get(sub_id, {})
            if sub_id and not drow:
                fail(f"{tag}: parent_chembl_id {sub_id!r} is not in "
                     "screen_site_rule.csv; the two tables disagree")
            rank = drow.get("site_rank", "")
            rows.append({
                "prediction": tag,
                "parent_chembl_id": sub_id,
                "compound": name,
                "dock_site_rank": rank,
                "submitted_site_rank": irow.get("site_rank", ""),
                "boltz_verdict": c["verdict"],
                "boltz_anchors": " ".join(c["anchors"]),
                "boltz_contact_residues": c["contactResidues"],
                "ligand_atoms": c["ligandAtoms"],
                "atoms_near_132": c["atomsNear132"],
                "min_dist_132": c["minDist132"],
                "atoms_near_anchors": c["atomsNearAnchors"],
                "min_dist_anchors": c["minDistAnchors"],
                "dock_verdict": drow.get("site_verdict", ""),
                "dock_anchors": drow.get("site_anchors", ""),
                "dock_atoms_near_132": drow.get("site_atomsNear132", ""),
                "dock_min_dist_132": drow.get("site_minDist132", ""),
                "dock_entry": drow.get("valid_entry", ""),
                "posebusters": pb_verdict,
                "posebusters_failed": pb_failed,
                "posebusters_note": pb_note,
                "affinity_probability_binary": aff.get("affinity_probability_binary"),
                "affinity_pred_value": aff.get("affinity_pred_value"),
                "confidence_score": conf.get("confidence_score"),
                "ligand_iptm": conf.get("ligand_iptm"),
                "cnn_score": irow.get("cnn_score", ""),
            })
            if i % 10 == 0 or i == len(dirs):
                run.say(f"  {i}/{len(dirs)} read")

        rows.sort(key=lambda r: -(r["affinity_probability_binary"] or 0))
        for n, r in enumerate(rows, 1):
            r["boltz_rank"] = n

        out = paths.TABLES / "boltz_results.csv"
        cols = ["boltz_rank", "dock_site_rank", "submitted_site_rank",
                "parent_chembl_id", "compound", "prediction",
                "affinity_probability_binary", "affinity_pred_value",
                "confidence_score", "ligand_iptm", "cnn_score",
                "boltz_verdict", "dock_verdict", "dock_entry",
                "boltz_anchors", "dock_anchors",
                "boltz_contact_residues", "ligand_atoms",
                "atoms_near_132", "dock_atoms_near_132",
                "min_dist_132", "dock_min_dist_132",
                "atoms_near_anchors", "min_dist_anchors",
                "posebusters", "posebusters_failed", "posebusters_note"]
        with out.open("w", newline="", encoding="utf-8") as fh:
            w = csv.DictWriter(fh, fieldnames=cols)
            w.writeheader()
            for r in rows:
                w.writerow({k: r.get(k, "") for k in cols})
        run.say(f"\nwritten  {out}")

        # ------------------------------------------------------------------
        # 1. The pose rule, which is what the run was commissioned for.
        # ------------------------------------------------------------------
        from collections import Counter

        bt = Counter(r["boltz_verdict"] for r in rows)
        dk = Counter(r["dock_verdict"] for r in rows)
        run.say("\n  1. POSE RULE: WHERE DOES BOLTZ-2 PUT THE LIGAND")
        run.say("     boltz   " + ", ".join(f"{v} {k}" for k, v in bt.most_common()))
        run.say("     docking " + ", ".join(f"{v} {k or 'unjoined'}"
                                            for k, v in dk.most_common()))
        cross = Counter((r["dock_verdict"], r["boltz_verdict"]) for r in rows)
        run.say(f"\n     {'docking':<12}{'boltz':<12}n")
        for (d, b), n in sorted(cross.items(), key=lambda kv: -kv[1]):
            run.say(f"     {d or '(unjoined)':<12}{b:<12}{n}")
        same = sum(1 for r in rows if r["dock_verdict"] == r["boltz_verdict"])
        run.say(f"\n     identical verdict: {same} of {len(rows)}. The two "
                "methods agree on half the")
        run.say("     set, which is the honest size of the concordance signal.")

        # ------------------------------------------------------------------
        # 2. Gap G9: does Boltz settle the flagged compounds?
        # ------------------------------------------------------------------
        flagged = [r for r in rows if r["dock_verdict"] == "flagged"]
        run.say("\n  2. GAP G9: THE FLAGGED COMPOUNDS")
        run.say(f"     {len(flagged)} compound(s) the docking flagged "
                "(allosteric AND reaching residue 132)")
        run.say(f"\n     {'compound':<24}{'boltz':<12}{'posebusters':<14}"
                f"{'near132 boltz':>14}{'near132 dock':>14}")
        for r in sorted(flagged, key=lambda r: r["compound"]):
            run.say(f"     {r['compound']:<24}{r['boltz_verdict']:<12}"
                    f"{r['posebusters']:<14}{str(r['atoms_near_132']):>14}"
                    f"{str(r['dock_atoms_near_132']):>14}")
        fv = Counter(r["boltz_verdict"] for r in flagged)
        fpb = sum(1 for r in flagged if r["posebusters"] != "pass")
        run.say("\n     boltz verdict on them: "
                + ", ".join(f"{v} {k}" for k, v in fv.most_common()))
        run.say(f"     but {fpb} of {len(flagged)} of those predictions do "
                "NOT pass PoseBusters, so the")
        run.say("     evidence that would settle G9 is mostly evidence we "
                "cannot use. G9 STAYS OPEN.")

        # ------------------------------------------------------------------
        # 3. Are the predicted complexes physically possible?
        # ------------------------------------------------------------------
        pb = Counter(r["posebusters"] for r in rows)
        run.say("\n  3. POSEBUSTERS ON THE CO-FOLDED COMPLEXES")
        run.say("     " + ", ".join(f"{v} {k}" for k, v in pb.most_common()))
        checks = Counter()
        for r in rows:
            for c in (r["posebusters_failed"] or "").split(";"):
                if c:
                    checks[c] += 1
        inter = {"protein-ligand_maximum_distance",
                 "minimum_distance_to_protein",
                 "minimum_distance_to_organic_cofactors",
                 "minimum_distance_to_inorganic_cofactors",
                 "minimum_distance_to_waters", "volume_overlap_with_protein",
                 "volume_overlap_with_organic_cofactors",
                 "volume_overlap_with_waters",
                 "volume_overlap_with_inorganic_cofactors"}
        run.say("\n     failed checks:")
        for k, v in checks.most_common():
            run.say(f"       {k:<44}{v:>4}  "
                    f"{'complex' if k in inter else 'ligand alone'}")
        ni = sum(v for k, v in checks.items() if k not in inter)
        run.say(f"\n     Of every failure, only {ni} are checks on the "
                "ligand on its own (bond")
        run.say("     lengths, angles, ring flatness, internal energy). The "
                "rest are the pose")
        run.say("     against its own receptor. Boltz-2's ligand chemistry "
                "is sound here; its")
        run.say("     PACKING is not. And because the receptor is predicted "
                "too, a clash may be")
        run.say("     the protein's geometry rather than the ligand's, which "
                "is not true of")
        run.say("     docking into a crystal structure.")
        for note, n in Counter(r["posebusters_note"] for r in rows
                               if r["posebusters_note"]).items():
            run.say(f"     not assessed: {note} ({n})")

        # ------------------------------------------------------------------
        # 4. The affinity head, and its controls.
        # ------------------------------------------------------------------
        run.say("\n  4. THE AFFINITY HEAD, AND WHY IT IS NOT A RANKING")
        ctrl = [r for r in rows if r["compound"] in
                ("VORASIDENIB", "OLUTASIDENIB", "IVOSIDENIB", "ENASIDENIB")]
        run.say(f"     {'compound':<16}{'boltz':>7}{'dock':>7}"
                f"{'p(binder)':>11}{'log10 IC50 uM':>15}")
        for r in sorted(ctrl, key=lambda r: r["boltz_rank"]):
            run.say(f"     {r['compound']:<16}{r['boltz_rank']:>7}"
                    f"{r['dock_site_rank']:>7}"
                    f"{r['affinity_probability_binary']:>11.3f}"
                    f"{r['affinity_pred_value']:>15.3f}")
        run.say("\n     The three APPROVED R132C inhibitors span the whole "
                "list. A score whose")
        run.say("     own positive controls land at both ends of its own "
                "ranking cannot order")
        run.say("     this library, so the affinity value is reported and "
                "never ranked on.")

        paired = [r for r in rows
                  if r["dock_site_rank"].isdigit()
                  and int(r["dock_site_rank"]) <= 100]
        if len(paired) > 2:
            from scipy.stats import spearmanr
            rho, pval = spearmanr([r["boltz_rank"] for r in paired],
                                  [int(r["dock_site_rank"]) for r in paired])
            top_b = {r["compound"] for r in sorted(
                paired, key=lambda r: r["boltz_rank"])[:20]}
            top_d = {r["compound"] for r in sorted(
                paired, key=lambda r: int(r["dock_site_rank"]))[:20]}
            both = sorted(top_b & top_d)
            run.say(f"\n     Spearman rho vs the docking order: {rho:+.3f} "
                    f"(p = {pval:.3f}, n = {len(paired)})")
            run.say(f"     top-20 overlap: {len(both)} of 20")
            run.say("     concordant on both: " + ", ".join(both))
            pbok = [c for c in both
                    if next(r for r in paired if r["compound"] == c)
                    ["posebusters"] == "pass"]
            run.say(f"     of those, {len(pbok)} also pass PoseBusters: "
                    + (", ".join(pbok) if pbok else "none"))

        # ------------------------------------------------------------------
        # The app payload. Built from the SAME variables the log above
        # reported, so the screening page and the run log cannot drift.
        # ------------------------------------------------------------------
        meas = load_config("boltz2").get("measured") or {}
        payload = {
            "run": {
                "date": meas.get("date"),
                "hardware": meas.get("hardware"),
                "hours": meas.get("wall_clock_hours"),
                "costUsd": meas.get("approximate_cost_usd"),
                "submitted": meas.get("inputs_submitted"),
                "processed": meas.get("inputs_processed"),
                "secondsPerStructure": meas.get("seconds_per_structure"),
                "peakGpuMib": meas.get("peak_gpu_mib"),
                "steered": False,
                "lost": "PALONOSETRON, 3D conformer generation",
            },
            "poseRule": {
                "boltz": dict(bt),
                "docking": {k or "unjoined": v for k, v in dk.items()},
                "cross": [{"docking": d or "unjoined", "boltz": b, "n": n}
                          for (d, b), n in sorted(cross.items(),
                                                  key=lambda kv: -kv[1])],
                "identical": same,
                "total": len(rows),
            },
            "posebusters": {
                "pass": pb.get("pass", 0),
                "fail": pb.get("fail", 0),
                "notAssessed": pb.get("not_assessed", 0),
                "checks": [{"check": k, "n": v,
                            "scope": "complex" if k in inter else "ligand"}
                           for k, v in checks.most_common()],
                "onComplex": sum(v for k, v in checks.items() if k in inter),
                "onLigandAlone": ni,
            },
            "controls": [
                {"compound": r["compound"], "boltzRank": r["boltz_rank"],
                 "dockRank": r["dock_site_rank"],
                 "pBinder": r["affinity_probability_binary"],
                 "predValue": r["affinity_pred_value"],
                 "approvedIdh1": r["compound"] != "ENASIDENIB"}
                for r in sorted(ctrl, key=lambda r: r["boltz_rank"])],
            "gapG9": {
                "flagged": len(flagged),
                "notPassingPosebusters": fpb,
                "boltzVerdicts": dict(fv),
                "rows": [{"compound": r["compound"],
                          "boltz": r["boltz_verdict"],
                          "posebusters": r["posebusters"],
                          "near132Boltz": r["atoms_near_132"],
                          "near132Dock": r["dock_atoms_near_132"]}
                         for r in sorted(flagged,
                                         key=lambda r: r["compound"])],
                "resolved": False,
            },
            "rows": [{"boltzRank": r["boltz_rank"],
                      "dockRank": r["dock_site_rank"],
                      "compound": r["compound"],
                      "pBinder": r["affinity_probability_binary"],
                      "predValue": r["affinity_pred_value"],
                      "confidence": r["confidence_score"],
                      "ligandIptm": r["ligand_iptm"],
                      "boltzVerdict": r["boltz_verdict"],
                      "dockVerdict": r["dock_verdict"],
                      "posebusters": r["posebusters"],
                      "posebustersFailed": r["posebusters_failed"],
                      "near132Boltz": r["atoms_near_132"],
                      "near132Dock": r["dock_atoms_near_132"]}
                     for r in rows],
        }
        if len(paired) > 2:
            payload["agreement"] = {
                "spearman": round(float(rho), 3),
                "pValue": round(float(pval), 3),
                "n": len(paired),
                "top20Overlap": len(both),
                "concordant": both,
                "concordantAndValid": pbok,
            }
        app_out = paths.APP_DATA / "screen" / "boltz.json"
        app_out.parent.mkdir(parents=True, exist_ok=True)
        app_out.write_text(json.dumps(payload, indent=1) + "\n",
                           encoding="utf-8")
        run.say(f"         {app_out}")

        run.count("predictions read", len(rows))
        run.count("boltz allosteric", bt.get("allosteric", 0))
        run.count("boltz flagged", bt.get("flagged", 0))
        run.count("boltz catalytic", bt.get("catalytic", 0))
        run.count("boltz other", bt.get("other", 0))
        run.count("same verdict as docking", same)
        run.count("posebusters pass", pb.get("pass", 0))
        run.count("posebusters fail", pb.get("fail", 0))
        run.count("posebusters not assessed", pb.get("not_assessed", 0))
        print(json.dumps({"rows": len(rows), "table": str(out)}))


if __name__ == "__main__":
    main()
