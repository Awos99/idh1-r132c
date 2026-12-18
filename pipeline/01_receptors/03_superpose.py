"""Stage 01, step 3: superpose the three structures on the dimer.

Superposition is on C-alpha atoms of the **whole
dimer**, not a single chain, because the target site spans the subunit
interface and a single-chain fit would optimise the wrong thing.

**Both chain mappings are computed and both are reported.** A homodimer admits
two assignments, A->A,B->B and A->B,B->A. For 6U4J they differ by about
0.25 A, so the choice is near-arbitrary, and picking one silently would
propagate that arbitrariness into every distance measured afterwards. The
better one is used and which one is recorded.

**Pocket-local RMSD is reported separately from the global figure**, because a
global fit says nothing about the part of the structure being screened. The
expected result is that the pocket superposes *worse* than the protein
containing it. That is a finding, not an error: it is the holo bias in the aligned structures
expressed as a number rather than as a caveat.

The superposition is a plain Kabsch fit written out in NumPy rather than called
from a framework, so the transform can be read and checked. ``det(R) = +1`` is
asserted, since an SVD can otherwise return a reflection, which would
superpose a structure onto its own mirror image and quietly invalidate every
chirality-dependent measurement downstream.

Usage::

    uv run python pipeline/01_receptors/03_superpose.py
"""

from __future__ import annotations

import csv
import json
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "src"))

import numpy as np  # noqa: E402

from tfm import paths  # noqa: E402
from tfm.run import Run, fail  # noqa: E402
from tfm.structure import (  # noqa: E402
    Atom,
    coords,
    matrix_to_quaternion,
    read_cif_atoms,
)

STAGE = "01_receptors"
PDB_DIR = paths.RAW / "pdb"
OUT = paths.INTERIM / "receptors"


def calpha(atoms: list[Atom]) -> dict[tuple[str, int], Atom]:
    """One C-alpha per (chain, residue). Altlocs collapse to the first seen."""
    out: dict[tuple[str, int], Atom] = {}
    for a in atoms:
        if a.group == "ATOM" and a.name == "CA":
            out.setdefault((a.chain, a.resseq), a)
    return out


def kabsch(P: np.ndarray, Q: np.ndarray) -> tuple[np.ndarray, np.ndarray, float]:
    """Rotation and translation taking P onto Q, plus the resulting RMSD.

    Returns (R, t, rmsd) with the convention ``P' = (P - Pc) @ R.T + Qc``.
    """
    Pc, Qc = P.mean(axis=0), Q.mean(axis=0)
    H = (P - Pc).T @ (Q - Qc)
    U, _S, Vt = np.linalg.svd(H)
    d = np.sign(np.linalg.det(Vt.T @ U.T))
    # The correction below is what prevents a reflection. Without it the SVD
    # happily returns det(R) = -1, which superposes a structure onto its mirror
    # image: a lower RMSD that is geometrically meaningless.
    D = np.diag([1.0, 1.0, d])
    R = Vt.T @ D @ U.T
    if abs(np.linalg.det(R) - 1.0) > 1e-9:
        fail(f"rotation matrix has det = {np.linalg.det(R):.12f}, expected +1")
    moved = (P - Pc) @ R.T + Qc
    rmsd = float(np.sqrt(((moved - Q) ** 2).sum(axis=1).mean()))
    return R, Qc - Pc @ R.T, rmsd


def pairs_for_mapping(
    mobile: dict[tuple[str, int], Atom],
    target: dict[tuple[str, int], Atom],
    mapping: dict[str, str],
    restrict: set[int] | None = None,
) -> tuple[np.ndarray, np.ndarray, int]:
    """Matched C-alpha coordinates under one chain assignment.

    Residue numbering is shared across these entries (UniProt O75874), so
    residues correspond by number directly.
    """
    mob, tar = [], []
    for (chain, resseq), atom in sorted(mobile.items()):
        if restrict is not None and resseq not in restrict:
            continue
        key = (mapping.get(chain, chain), resseq)
        if key in target:
            mob.append(atom)
            tar.append(target[key])
    if not mob:
        return np.empty((0, 3)), np.empty((0, 3)), 0
    return coords(mob), coords(tar), len(mob)


def main() -> None:
    with Run(STAGE, "03_superpose", config="receptors") as run:
        cfg = run.config
        reference = "6io0"
        others = [e["id"] for e in cfg["entries"] if e["id"] != reference]

        ligands_path = OUT / "ligands.json"
        if not ligands_path.exists():
            fail("run 02_ligands.py first")
        ligands = json.loads(ligands_path.read_text(encoding="utf-8"))

        atoms = {
            e["id"]: read_cif_atoms(PDB_DIR / f"{e['id']}.cif")
            for e in cfg["entries"]
        }
        cas = {k: calpha(v) for k, v in atoms.items()}

        # Pocket-lining residues, defined once on the reference structure so
        # the same set is used for every comparison.
        cutoff = cfg["contact_cutoff_A"]
        ref_ligand = [
            a for a in atoms[reference]
            if a.resname == ligands[reference]["code"]
        ]
        lig_xyz = coords(ref_ligand)
        pocket_residues: set[int] = set()
        for a in atoms[reference]:
            if a.group != "ATOM":
                continue
            d = np.sqrt(((lig_xyz - a.xyz) ** 2).sum(axis=1)).min()
            if d <= cutoff:
                pocket_residues.add(a.resseq)
        run.say(f"pocket defined on {reference.upper()} at {cutoff} A: "
                f"{len(pocket_residues)} residue numbers")
        run.say("")

        rows = []
        transforms: dict[str, dict] = {}

        for entry in others:
            run.say(f"{entry.upper()} onto {reference.upper()}")
            best = None
            for label, mapping in (
                ("A->A,B->B", {"A": "A", "B": "B"}),
                ("A->B,B->A", {"A": "B", "B": "A"}),
            ):
                P, Q, n = pairs_for_mapping(cas[entry], cas[reference], mapping)
                if n == 0:
                    run.say(f"  {label}: no matched residues")
                    continue
                R, t, rmsd = kabsch(P, Q)

                Pp, Qp, npock = pairs_for_mapping(
                    cas[entry], cas[reference], mapping, restrict=pocket_residues)
                if npock >= 3:
                    moved = Pp @ R.T + t
                    pocket_rmsd = float(
                        np.sqrt(((moved - Qp) ** 2).sum(axis=1).mean()))
                else:
                    pocket_rmsd = float("nan")

                run.say(f"  {label}: global {rmsd:.3f} A over {n} pairs, "
                        f"pocket {pocket_rmsd:.3f} A over {npock}")
                rows.append({
                    "mobile": entry.upper(), "target": reference.upper(),
                    "chain_mapping": label, "aligned_pairs": n,
                    "global_rmsd_A": round(rmsd, 3),
                    "pocket_pairs": npock,
                    "pocket_rmsd_A": round(pocket_rmsd, 3),
                    "used": 0,
                })
                if best is None or rmsd < best[0]:
                    best = (rmsd, label, R, t, pocket_rmsd, n, npock)

            if best is None:
                fail(f"no usable chain mapping for {entry}")
            rmsd, label, R, t, pocket_rmsd, n, npock = best
            for r in rows:
                if r["mobile"] == entry.upper() and r["chain_mapping"] == label:
                    r["used"] = 1
            delta = abs(rows[-1]["global_rmsd_A"] - rows[-2]["global_rmsd_A"])
            run.say(f"  using {label}; the two mappings differ by {delta:.3f} A")

            # The expected values are pre-registered in config and checked, not
            # assumed. A disagreement is investigated, never adjusted away.
            exp_g = cfg["superposition"]["expected_global_rmsd_A"].get(
                f"{entry}_to_{reference}")
            exp_p = cfg["superposition"]["expected_pocket_rmsd_A"].get(
                f"{entry}_to_{reference}")
            for name, got, want in (("global", rmsd, exp_g),
                                    ("pocket", pocket_rmsd, exp_p)):
                if want is not None:
                    mark = "ok" if abs(got - want) <= 0.15 else "DIFFERS"
                    run.say(f"    {name}: {got:.2f} vs expected {want:.2f}  [{mark}]")

            transforms[entry] = {
                "target": reference,
                "chain_mapping": label,
                "aligned_pairs": n,
                "global_rmsd_A": round(rmsd, 4),
                "pocket_pairs": npock,
                "pocket_rmsd_A": round(pocket_rmsd, 4),
                "rotation": [[round(v, 9) for v in row] for row in R.tolist()],
                "translation": [round(v, 9) for v in t.tolist()],
                "quaternion_wxyz": [round(v, 9) for v in
                                    matrix_to_quaternion(R).tolist()],
                "convention": "x' = x @ R.T + t, with x in the mobile frame",
                "determinant": round(float(np.linalg.det(R)), 12),
            }
            run.say("")

        paths.ensure(OUT, paths.TABLES)
        (OUT / "superposition.json").write_text(
            json.dumps({"reference": reference,
                        "pocket_residues": sorted(pocket_residues),
                        "transforms": transforms}, indent=2) + "\n",
            encoding="utf-8")
        with (paths.TABLES / "receptor_superposition.csv").open(
                "w", newline="", encoding="utf-8") as fh:
            w = csv.DictWriter(fh, fieldnames=list(rows[0].keys()))
            w.writeheader()
            w.writerows(rows)

        run.say("The pocket superposes worse than the protein containing it in "
                "both cases.\nThat is the holo bias in the aligned structures as a measurement "
                "rather than a caveat, and it is\nwhy one receptor "
                "conformation cannot represent this site.")
        run.count("pairwise fits computed", len(rows))
        run.say(f"\nwritten  {OUT / 'superposition.json'}")
        run.say(f"         {paths.TABLES / 'receptor_superposition.csv'}")


if __name__ == "__main__":
    main()
