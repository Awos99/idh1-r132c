"""Stage 01, step 6: build all twelve search regions.

Four regions per structure, so that rankings from different structures are
comparable: **A** and **B** are the two symmetry-equivalent allosteric
sub-pockets, **X** is the axis position where ivosidenib sits in neither of
them, and **M** is a merged region covering all three, built as a comparison
object rather than as a search region.

Not every structure has a ligand at every position, so some centres are
**native**, read off that structure's own coordinates, and some are
**transplanted** by superposition from a structure that does have one. Which is
which is recorded per region, because a transplanted centre carries the
superposition error and a reader has to be able to tell.

| | A | B | X |
|---|---|---|---|
| 6IO0 | native | native | transplanted from 8T7O |
| 6U4J | native | native | transplanted from 8T7O |
| 8T7O | transplanted from 6IO0 | transplanted from 6IO0 | native |

The box rule, the tie-break order and the M size rule are all fixed in
``config/receptors.yaml`` before any result exists, and are not adjusted after
seeing a number. Run ``04_selftest_boxes.py`` first: it is the gate, and this
script refuses to run until the two known boxes have been reproduced.

Usage::

    uv run python pipeline/01_receptors/06_regions.py
"""

from __future__ import annotations

import argparse
import csv
import json
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "src"))

import numpy as np  # noqa: E402

from tfm import paths  # noqa: E402
from tfm.boxes import (  # noqa: E402
    analytic_half_side,
    corners,
    degenerate_family,
    inside_strict,
)
from tfm.run import Run, fail  # noqa: E402
from tfm.structure import (  # noqa: E402
    coords,
    group_by_residue,
    matrix_to_quaternion,
    read_cif_atoms,
)

STAGE = "01_receptors"
INTERIM = paths.INTERIM / "receptors"


def apply_forward(x: np.ndarray, T: dict) -> np.ndarray:
    """Map a point from the mobile frame into the reference frame."""
    R = np.array(T["rotation"])
    t = np.array(T["translation"])
    return x @ R.T + t


def apply_inverse(x: np.ndarray, T: dict) -> np.ndarray:
    """Map a point from the reference frame back into the mobile frame."""
    R = np.array(T["rotation"])
    t = np.array(T["translation"])
    return (x - t) @ R


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--family-step", type=float, default=0.1)
    args = parser.parse_args()

    with Run(STAGE, "06_regions", config="receptors") as run:
        cfg = run.config
        if not (paths.TABLES / "receptor_selftest_boxes.csv").exists():
            fail("the self-test has not been run. 04_selftest_boxes.py is the "
                 "gate and must pass before these boxes are built.")

        ligands = json.loads((INTERIM / "ligands.json").read_text(encoding="utf-8"))
        superpose = json.loads((INTERIM / "superposition.json").read_text(
            encoding="utf-8"))
        transforms = superpose["transforms"]          # entry -> onto 6io0

        entries = [e["id"] for e in cfg["entries"]]
        atoms = {e: read_cif_atoms(paths.RAW / "pdb" / f"{e}.cif") for e in entries}

        copies: dict[str, dict[str, list]] = {}
        for e in entries:
            groups = group_by_residue(
                [a for a in atoms[e] if a.resname == ligands[e]["code"]])
            copies[e] = {f"{k[0]}{k[1]}": v for k, v in sorted(groups.items())}

        # ---- region centres ------------------------------------------------
        def to_frame(point: np.ndarray, src: str, dst: str) -> np.ndarray:
            """Move a point from entry ``src``'s frame into entry ``dst``'s."""
            if src == dst:
                return point
            if src != "6io0":
                point = apply_forward(point, transforms[src])   # into 6io0
            if dst != "6io0":
                point = apply_inverse(point, transforms[dst])   # out of 6io0
            return point

        x_native_entry = "8t7o"
        x_centre_native = coords(
            copies[x_native_entry][sorted(copies[x_native_entry])[0]]).mean(axis=0)

        centres: dict[tuple[str, str], dict] = {}
        for e in entries:
            labels = sorted(copies[e])
            if len(labels) == 2:
                for label, copy_label in zip(("A", "B"), labels):
                    centres[(e, label)] = {
                        "centre": coords(copies[e][copy_label]).mean(axis=0),
                        "provenance": "native",
                        "source": f"{e}:{copy_label}",
                        "rmsd_carried": 0.0,
                        "chain_mapping": "",
                    }
            if e == x_native_entry:
                centres[(e, "X")] = {
                    "centre": x_centre_native, "provenance": "native",
                    "source": f"{e}:{sorted(copies[e])[0]}",
                    "rmsd_carried": 0.0, "chain_mapping": "",
                }
            else:
                # Direct pairwise CA RMSD when transplanting X via 6IO0 into a
                # third structure (e.g. 8T7O -> 6IO0 -> 6U4J), so rmsd_carried
                # reflects the full two-structure divergence rather than only
                # the first hop.
                if e == "6io0":
                    rmsd_c = transforms[x_native_entry]["global_rmsd_A"]
                    cmap_c = transforms[x_native_entry]["chain_mapping"]
                else:
                    cas_src = {(a.chain, a.resseq): a.xyz for a in atoms[x_native_entry]
                               if a.group == "ATOM" and a.name == "CA" and a.altloc in ("", "A")}
                    cas_dst = {(a.chain, a.resseq): a.xyz for a in atoms[e]
                               if a.group == "ATOM" and a.name == "CA" and a.altloc in ("", "A")}
                    shared_k = sorted(set(cas_src) & set(cas_dst))
                    P = np.array([cas_src[k] for k in shared_k])
                    Q = np.array([cas_dst[k] for k in shared_k])
                    Pc, Qc = P.mean(0), Q.mean(0)
                    U, _S, Vt = np.linalg.svd((P - Pc).T @ (Q - Qc))
                    d = np.sign(np.linalg.det(Vt.T @ U.T))
                    Rm = Vt.T @ np.diag([1.0, 1.0, d]) @ U.T
                    rmsd_c = round(float(np.sqrt((((P - Pc) @ Rm.T + Qc - Q) ** 2).sum(1).mean())), 4)
                    cmap_c = f"{transforms[x_native_entry]['chain_mapping']} via 6io0"
                centres[(e, "X")] = {
                    "centre": to_frame(x_centre_native, x_native_entry, e),
                    "provenance": "transplanted",
                    "source": f"{x_native_entry}:{sorted(copies[x_native_entry])[0]}",
                    "rmsd_carried": rmsd_c,
                    "chain_mapping": cmap_c,
                }

        # 8T7O has one ligand copy, so its A and B come from 6IO0.
        for label, copy_label in zip(("A", "B"), sorted(copies["6io0"])):
            if ("8t7o", label) not in centres:
                centres[("8t7o", label)] = {
                    "centre": to_frame(
                        coords(copies["6io0"][copy_label]).mean(axis=0), "6io0", "8t7o"),
                    "provenance": "transplanted",
                    "source": f"6io0:{copy_label}",
                    "rmsd_carried": transforms["8t7o"]["global_rmsd_A"],
                    "chain_mapping": transforms["8t7o"]["chain_mapping"],
                }

        # ---- library geometry, for placeability ------------------------------
        # Reported, not used to size anything. M is the union of A, B and X and
        # carries no library term; this p95 is the reference for how much of
        # the library each region can hold, which is a separate question.
        geom = paths.TABLES / "library_geometry.csv"
        p95 = None
        n_measured = 0
        if geom.exists():
            with geom.open("r", encoding="utf-8") as fh:
                dims = [float(r["longest_dimension_A"]) for r in csv.DictReader(fh)
                        if r.get("longest_dimension_A")]
            n_measured = len(dims)
            if n_measured >= 1000:
                p95 = float(np.percentile(dims, 95))
        if p95 is None:
            run.say(f"NOTE: the library geometry table holds {n_measured} records, "
                    "too few to take a p95 from.\n      All twelve regions are "
                    "still built; only the placeability reference is missing.")
        else:
            run.say(f"p95 longest dimension from the rebuilt library: {p95:.2f} A "
                    f"(from {n_measured:,} records)")
        run.say("")

        # ---- build every region ---------------------------------------------
        rows = []
        regions_out = []

        def build(entry: str, label: str, centre: np.ndarray, side: float | None,
                  meta: dict) -> dict:
            """Size, orient and audit one region."""
            ent_atoms = atoms[entry]
            res = [a for a in ent_atoms if a.resseq == cfg["excluded_residue"]
                   and a.chain in cfg["excluded_chains"] and a.group == "ATOM"]
            res_xyz = coords(res)
            own_label = meta.get("own_copy")
            own = copies[entry].get(own_label, []) if own_label else []
            other = [a for k, v in copies[entry].items() if k != own_label for a in v]
            waters = [a for a in ent_atoms if a.resname == "HOH"]
            nadph = [a for a in ent_atoms if a.resname in ("NDP", "NAP")]
            protein = [a for a in ent_atoms if a.group == "ATOM"]

            if side is None:
                half, idx = analytic_half_side(centre, res_xyz)
                limiting = res[idx]
                limit_label = (f"{limiting.resname.capitalize()}{limiting.resseq} "
                               f"{limiting.name} chain {limiting.chain}")
                limit_d = half
            else:
                # Three half-sides, so a region that is not an optimisation
                # need not be a cube. A scalar broadcasts, so the cube case
                # below is unchanged.
                half = np.broadcast_to(np.asarray(side, float) / 2, (3,))
                limiting, limit_label, limit_d = None, "fixed by the M size rule", 0.0

            other_xyz = coords(other) if other else np.empty((0, 3))
            water_xyz = coords(waters) if waters else np.empty((0, 3))

            if limiting is not None:
                family = degenerate_family(centre, limiting.xyz, args.family_step)
            else:
                family = [(0.0, np.eye(3))]

            best = None
            for spin, R in family:
                n_other = int(inside_strict(other_xyz, centre, R, half).sum()) \
                    if len(other_xyz) else 0
                n_water = int(inside_strict(water_xyz, centre, R, half).sum()) \
                    if len(water_xyz) else 0
                key = (n_other, n_water, spin)
                if best is None or key < best[0]:
                    best = (key, spin, R)
            (n_other, n_water, _), spin, R = best

            own_inside = int(inside_strict(coords(own), centre, R, half).sum()) if own else 0
            headroom = (float(np.min(np.asarray(half, float)
                                     - np.max(np.abs((coords(own) - centre) @ R.T),
                                              axis=0)))
                        if own else None)
            nadph_mask = inside_strict(coords(nadph), centre, R, half) if nadph else np.array([], bool)
            # Count unique (chain, resseq, icode, atom_name) so alternate
            # conformations (e.g. 6U4J chain A NADP altlocs A & B) do not
            # double-count atoms past the physical atom count.
            n_nadph = len({(nadph[i].chain, nadph[i].resseq, nadph[i].icode, nadph[i].name)
                           for i in np.flatnonzero(nadph_mask)}) if nadph else 0
            n_132 = int(inside_strict(res_xyz, centre, R, half).sum())
            prot_mask = inside_strict(coords(protein), centre, R, half)
            prot_atoms_unique = len({(protein[i].chain, protein[i].resseq, protein[i].icode, protein[i].name)
                                     for i in np.flatnonzero(prot_mask)})
            prot_res = {(protein[i].chain, protein[i].resseq)
                        for i in np.flatnonzero(prot_mask)}

            row = {
                "entry": entry.upper(), "region": label,
                "provenance": meta["provenance"], "source": meta["source"],
                "rmsd_carried_A": round(meta["rmsd_carried"], 3),
                "chain_mapping": meta["chain_mapping"],
                "centre_x": round(float(centre[0]), 4),
                "centre_y": round(float(centre[1]), 4),
                "centre_z": round(float(centre[2]), 4),
                "side_A": round(float(np.max(2 * np.asarray(half, float))), 4),
                "sides_xyz_A": ";".join(
                    f"{v:.4f}" for v in np.broadcast_to(2 * np.asarray(half, float), (3,))),
                "spin_deg": round(spin, 1),
                "quaternion_wxyz": ";".join(f"{v:+.6f}" for v in matrix_to_quaternion(R)),
                "limiting_atom": limit_label,
                "limiting_distance_A": round(limit_d, 4),
                "own_ligand_inside": own_inside,
                "headroom_A": round(headroom, 3) if headroom is not None else "",
                "other_copy_atoms": n_other,
                "nadph_atoms": n_nadph,
                "waters": n_water,
                "residue_132_inside": n_132,
                "protein_atoms": prot_atoms_unique,
                "protein_residues": len(prot_res),
            }
            rows.append(row)
            regions_out.append({
                **{k: row[k] for k in ("entry", "region", "provenance", "source")},
                "centre": [row["centre_x"], row["centre_y"], row["centre_z"]],
                "side": row["side_A"],
                "sides": [round(float(v), 4) for v in
                          np.broadcast_to(2 * np.asarray(half, float), (3,))],
                "spin": row["spin_deg"],
                "quaternion": [float(v) for v in row["quaternion_wxyz"].split(";")],
                "corners": [[round(v, 4) for v in c]
                            for c in corners(centre, R, half)],
                "limitingAtom": limit_label,
                "limitingDistance": row["limiting_distance_A"],
                "rmsdCarried": row["rmsd_carried_A"],
                "contents": {
                    "ownLigand": own_inside,
                    "headroom": row["headroom_A"],
                    "otherCopy": n_other, "nadph": n_nadph, "waters": n_water,
                    "residue132": n_132, "proteinAtoms": prot_atoms_unique,
                    "proteinResidues": len(prot_res),
                },
            })
            return row

        for entry in entries:
            run.say(f"=== {entry.upper()} ===")
            labels = sorted(copies[entry])
            own_for = {}
            if len(labels) == 2:
                own_for = {"A": labels[0], "B": labels[1]}
            elif entry == x_native_entry:
                own_for = {"X": labels[0]}

            for label in ("A", "B", "X"):
                meta = dict(centres[(entry, label)])
                meta["own_copy"] = own_for.get(label)
                r = build(entry, label, meta["centre"], None, meta)
                run.say(f"  {label}  side {r['side_A']:7.3f} A  spin {r['spin_deg']:5.1f}  "
                        f"{r['provenance']:<13s} res132 inside {r['residue_132_inside']}  "
                        f"NADPH {r['nadph_atoms']:>2}  waters {r['waters']:>3}")

            # M is the union of A, B and X, and nothing else: the smallest
            # axis-aligned BOX containing all 24 of their corners, which is
            # rectangular rather than cubic. A, B and X must be cubes, because
            # their rule maximises over rotations and only the cube makes
            # "largest box excluding this atom" a well-posed problem with one
            # free number. M is not an optimisation but a union, so nothing
            # forces its three sides to agree, and rounding the short axis up
            # to the long one would enclose volume no sub-pocket asked for.
            # gnina and Vina take size_x, size_y and size_z independently.
            #
            # It carries no library term. A, B and X are each already sized
            # so that a compound can rotate inside them; adding the library
            # p95 again here would size M to rotate a compound anywhere in the
            # merged volume, which is a larger object than the merged volume
            # and reaches well past the three sub-pockets it is meant to cover.
            #
            # The centre is the midpoint of that bounding box, not the centroid
            # of the three centres: the centroid need not sit in the middle of
            # the union, and a box hung on it can fail to contain the boxes it
            # is defined as containing. Containment is asserted below.
            pts = np.array([c for lab in ("A", "B", "X")
                            for c in next(x["corners"] for x in regions_out
                                          if x["entry"] == entry.upper()
                                          and x["region"] == lab)])
            lo, hi = pts.min(axis=0), pts.max(axis=0)
            side_m = hi - lo
            centre_m = (lo + hi) / 2
            if np.any(np.abs(pts - centre_m) > side_m / 2 + 1e-9):
                fail(f"{entry}: region M does not contain A, B and X. "
                     "The merged region is defined as their union, so this "
                     "is an implementation error, not a result.")
            r = build(entry, "M", centre_m, side_m,
                      {"provenance": "merged", "source": "union of A, B, X",
                       "rmsd_carried": 0.0, "chain_mapping": "", "own_copy": None})
            run.say(f"  M  longest {r['side_A']:7.3f} A  "
                    f"(union of A, B, X: "
                    f"{side_m[0]:.2f} x {side_m[1]:.2f} x {side_m[2]:.2f})  "
                    f"res132 inside {r['residue_132_inside']}  "
                    f"NADPH {r['nadph_atoms']:>3}  waters {r['waters']:>3}")
            run.say("")

        paths.ensure(paths.TABLES, INTERIM)
        with (paths.TABLES / "receptor_regions.csv").open(
                "w", newline="", encoding="utf-8") as fh:
            w = csv.DictWriter(fh, fieldnames=list(rows[0].keys()))
            w.writeheader()
            w.writerows(rows)
        (INTERIM / "regions.json").write_text(
            json.dumps({"p95_longest_dimension_A": p95,
                        "regions": regions_out}, indent=2) + "\n", encoding="utf-8")

        run.count("regions built", len(rows))
        run.count("regions enclosing residue 132",
                  sum(1 for r in rows if r["residue_132_inside"] > 0))
        run.say(f"\nwritten  {paths.TABLES / 'receptor_regions.csv'}")
        run.say(f"         {INTERIM / 'regions.json'}")


if __name__ == "__main__":
    main()
