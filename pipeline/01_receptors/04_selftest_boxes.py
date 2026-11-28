"""Stage 01, step 4: reproduce the two known 6IO0 boxes, or stop.

Chapter 3 §3.3.2, and step 8 of the region brief. The A501 and B506 boxes were
computed independently in earlier work and their values are pre-registered in
``config/receptors.yaml``. This script rebuilds them from the deposited
coordinates and compares.

**This is a gate, not a report.** If it fails, none of the ten remaining boxes
get built, because the same code would build them wrong.

What is checked: centre, side, the limiting atom and its distance, residue 132
strictly outside in both chains, the ligand's own atoms inside with their
headroom, and the counts of the other ligand copy, NADPH and waters. The side
is also confirmed against two independent quasi-random searches over SO(3),
which must agree with the analytic value.

Usage::

    uv run python pipeline/01_receptors/04_selftest_boxes.py
    uv run python pipeline/01_receptors/04_selftest_boxes.py --samples 50000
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
    degenerate_family,
    inside_strict,
    search_best_half_side,
)
from tfm.run import Run, fail  # noqa: E402
from tfm.structure import (  # noqa: E402
    coords,
    group_by_residue,
    matrix_to_quaternion,
    read_cif_atoms,
)

STAGE = "01_receptors"
ENTRY = "6io0"


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--samples", type=int, default=None,
                        help="override the SO(3) sample count (slow at full size)")
    args = parser.parse_args()

    with Run(STAGE, "04_selftest_boxes", config="receptors") as run:
        cfg = run.config
        expect_all = cfg["selftest"][ENTRY]
        verif = cfg["regions"]["verification"]
        samples = args.samples or verif["samples"]
        tol = verif["tolerance_A"]

        atoms = read_cif_atoms(paths.RAW / "pdb" / f"{ENTRY}.cif")
        ligand_code = json.loads(
            (paths.INTERIM / "receptors" / "ligands.json").read_text()
        )[ENTRY]["code"]

        ligand_copies = {
            f"{k[0]}{k[1]}": v
            for k, v in group_by_residue(
                [a for a in atoms if a.resname == ligand_code]).items()
        }
        res132 = [a for a in atoms
                  if a.resseq == cfg["excluded_residue"]
                  and a.chain in cfg["excluded_chains"]
                  and a.group == "ATOM"]
        nadph = [a for a in atoms if a.resname in ("NDP", "NAP")]
        waters = [a for a in atoms if a.resname == "HOH"]
        protein = [a for a in atoms if a.group == "ATOM"]

        run.say(f"{ENTRY.upper()}: ligand {ligand_code}, copies "
                f"{sorted(ligand_copies)}; residue {cfg['excluded_residue']} "
                f"has {len(res132)} heavy atoms across "
                f"{sorted({a.chain for a in res132})}")
        run.say("")

        res132_xyz = coords(res132)
        failures: list[str] = []
        rows = []

        for label in sorted(ligand_copies):
            expect = expect_all[label]
            own = ligand_copies[label]
            centre = coords(own).mean(axis=0)
            half, idx = analytic_half_side(centre, res132_xyz)
            limiting = res132[idx]
            side = 2 * half

            run.say(f"--- {label} ---")

            def check(name: str, got, want, tolerance):
                ok = abs(got - want) <= tolerance
                run.say(f"  {name:<34s} {got:>12.4f}  expected {want:>10.4f}  "
                        f"[{'ok' if ok else 'FAIL'}]")
                if not ok:
                    failures.append(f"{label} {name}: {got} vs {want}")

            for axis, want in zip("xyz", expect["centre"]):
                check(f"centre {axis}", float(centre["xyz".index(axis)]), want, 0.002)
            check("side (A)", side, expect["side_A"], 0.002)
            check("limiting atom distance (A)", half,
                  expect["limiting_distance_A"], 0.002)

            got_atom = f"{limiting.resname.capitalize()}{limiting.resseq} " \
                       f"{limiting.name} chain {limiting.chain}"
            want_atom = expect["limiting_atom"]
            same = (limiting.name in want_atom
                    and f"chain {limiting.chain}" in want_atom)
            run.say(f"  {'limiting atom':<34s} {got_atom:>12s}  "
                    f"expected {want_atom}  [{'ok' if same else 'FAIL'}]")
            if not same:
                failures.append(f"{label} limiting atom: {got_atom} vs {want_atom}")

            # Confirm the analytic ceiling with two independent searches.
            found = {}
            for seq in verif["sequences"]:
                found[seq] = search_best_half_side(
                    centre, res132_xyz, samples, seq, verif["seed"])
                delta = half - found[seq]
                ok = abs(delta) <= max(tol, 0.01)
                run.say(f"  {'SO(3) search: ' + seq:<34s} {2 * found[seq]:>12.4f}  "
                        f"analytic {side:>10.4f}  [{'ok' if ok else 'FAIL'}]")
                if found[seq] > half + 1e-9:
                    failures.append(
                        f"{label}: {seq} search exceeded the analytic ceiling")
                elif not ok:
                    failures.append(
                        f"{label}: {seq} search fell short of analytic ceiling by {delta:.4f} A")

            # Resolve the degenerate family on the stated criterion.
            other = [a for k, v in ligand_copies.items() if k != label for a in v]
            other_xyz = coords(other)
            water_xyz = coords(waters)
            best = None
            for spin, R in degenerate_family(centre, limiting.xyz,
                                             cfg["regions"]["family_resolution_deg"]
                                             if "family_resolution_deg" in cfg["regions"]
                                             else 0.1):
                n_other = int(inside_strict(other_xyz, centre, R, half).sum())
                n_water = int(inside_strict(water_xyz, centre, R, half).sum())
                key = (n_other, n_water, spin)
                if best is None or key < best[0]:
                    best = (key, spin, R)
            (n_other, n_water, _), spin, R = best
            tied = sum(1 for _s, Rr in degenerate_family(centre, limiting.xyz, 0.1)
                       if int(inside_strict(other_xyz, centre, Rr, half).sum()) == n_other
                       and int(inside_strict(water_xyz, centre, Rr, half).sum()) == n_water)

            own_inside = int(inside_strict(coords(own), centre, R, half).sum())
            headroom = half - float(np.max(np.abs((coords(own) - centre) @ R.T)))
            n_nadph = int(inside_strict(coords(nadph), centre, R, half).sum())
            n_132 = int(inside_strict(res132_xyz, centre, R, half).sum())
            prot_mask = inside_strict(coords(protein), centre, R, half)
            prot_res = {(protein[i].chain, protein[i].resseq)
                        for i in np.flatnonzero(prot_mask)}

            check("own ligand atoms inside", own_inside, expect["own_ligand_inside"], 0)
            check("headroom (A)", headroom, expect["headroom_A"], 0.02)
            check("other copy atoms inside", n_other, expect["other_copy_atoms"], 0)
            check("NADPH atoms inside", n_nadph, expect["nadph_atoms"], 0)
            check("waters inside", n_water, expect["waters"], 0)
            check("residue 132 atoms inside", n_132, 0, 0)
            run.say(f"  {'spin chosen (deg)':<34s} {spin:>12.1f}  "
                    f"expected {expect['spin_deg']:>10.1f}")
            run.say(f"  {'tied family members':<34s} {tied:>12d}")
            run.say(f"  {'protein atoms / residues inside':<34s} "
                    f"{int(prot_mask.sum()):>12d}  / {len(prot_res)}")
            run.say("")

            rows.append({
                "entry": ENTRY.upper(), "region": label,
                "centre_x": round(float(centre[0]), 4),
                "centre_y": round(float(centre[1]), 4),
                "centre_z": round(float(centre[2]), 4),
                "side_A": round(side, 4),
                "spin_deg": round(spin, 1),
                "quaternion_wxyz": ";".join(
                    f"{v:+.6f}" for v in matrix_to_quaternion(R)),
                "limiting_atom": got_atom,
                "limiting_distance_A": round(half, 4),
                "own_ligand_inside": own_inside,
                "headroom_A": round(headroom, 3),
                "other_copy_atoms": n_other,
                "nadph_atoms": n_nadph,
                "waters": n_water,
                "residue_132_inside": n_132,
                "protein_atoms": int(prot_mask.sum()),
                "protein_residues": len(prot_res),
                "tied_family_members": tied,
            })

        paths.ensure(paths.TABLES)
        with (paths.TABLES / "receptor_selftest_boxes.csv").open(
                "w", newline="", encoding="utf-8") as fh:
            w = csv.DictWriter(fh, fieldnames=list(rows[0].keys()))
            w.writeheader()
            w.writerows(rows)

        if failures:
            for f in failures:
                run.say(f"  FAILED  {f}")
            fail("the self-test did not reproduce the known boxes. The ten "
                 "remaining boxes are NOT built: the same code would build "
                 "them wrong.")

        run.count("boxes reproduced", len(rows))
        run.say("\nBoth known boxes reproduced. The gate is open; the ten "
                "remaining regions can be built\nwith this code.")
        run.say(f"\nwritten  {paths.TABLES / 'receptor_selftest_boxes.csv'}")


if __name__ == "__main__":
    main()
