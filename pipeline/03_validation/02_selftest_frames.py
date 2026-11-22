"""Stage 03, step 2: prove the frame change is reversible, or stop.

Every pose gnina returns will be expressed in its region's rotated frame, and
every comparison that matters, the redock RMSD against the crystal ligand, the
4.5 A contact rule, anything drawn, happens in the deposited frame. So each
pose makes a round trip, and a round trip that is subtly wrong produces numbers
that are entirely plausible and entirely wrong.

**This is a gate, not a report.** Nothing is docked until it passes.

Four checks, each failing loudly:

1. **The rotation is a rotation.** ``R R^T = I`` and ``det(R) = +1`` for all
   twelve regions. A reflection would fit the mirror image of the protein and
   nothing downstream would notice.

2. **Forward then inverse is the identity**, to well below coordinate
   precision, on the real receptor coordinates rather than on random points.

3. **The deposited ligand lands inside its own region** once carried into that
   region's frame, with the same count the region pipeline reported in the
   deposited frame. This is the check that ties the two frames to the same
   physical arrangement: it uses the region pipeline's answer as the
   expectation and the frame machinery to reproduce it.

4. **Distances are preserved.** A rotation cannot change the distance between
   two atoms, so the full pairwise distance matrix of the ligand must survive
   the trip unchanged. This catches a scaling or shearing error that an
   orthogonality check on a rounded matrix could let through.

Usage::

    uv run python pipeline/03_validation/02_selftest_frames.py
"""

from __future__ import annotations

import json
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "src"))

import numpy as np  # noqa: E402

from tfm import paths  # noqa: E402
from tfm.boxes import inside_strict  # noqa: E402
from tfm.frames import from_region, to_region  # noqa: E402
from tfm.run import Run, fail  # noqa: E402
from tfm.structure import group_by_residue, quaternion_to_matrix, read_cif_atoms  # noqa: E402

STAGE = "03_validation"
REGIONS = paths.INTERIM / "receptors" / "regions.json"
RECEPTORS = paths.INTERIM / "docking" / "receptors"


def main() -> None:
    with Run(STAGE, "02_selftest_frames", config="docking") as run:
        if not REGIONS.exists():
            fail(f"no regions at {REGIONS}.")
        regions = json.loads(REGIONS.read_text(encoding="utf-8"))["regions"]
        ligands = json.loads(
            (paths.INTERIM / "receptors" / "ligands.json").read_text(encoding="utf-8"))

        failures: list[str] = []
        rng = np.random.default_rng(0xC0FFEE)

        run.say("1. the rotation is a rotation")
        for reg in regions:
            R = quaternion_to_matrix(np.array(reg["quaternion"], float))
            orth = float(np.abs(R @ R.T - np.eye(3)).max())
            det = float(np.linalg.det(R))
            ok = orth < 1e-9 and abs(det - 1.0) < 1e-9
            if not ok:
                failures.append(f"{reg['entry']} {reg['region']}: "
                                f"orthogonality {orth:.2e}, det {det:.12f}")
            run.say(f"   {reg['entry']} {reg['region']:<2s}  "
                    f"orthogonality residual {orth:.2e}  det {det:.12f}  "
                    f"[{'ok' if ok else 'FAIL'}]")

        run.say("\n2. forward then inverse is the identity")
        atoms_by_entry = {}
        for entry in sorted({r["entry"].lower() for r in regions}):
            atoms_by_entry[entry] = read_cif_atoms(paths.RAW / "pdb" / f"{entry}.cif")
        worst_round = 0.0
        for reg in regions:
            entry = reg["entry"].lower()
            xyz = np.array([[a.x, a.y, a.z] for a in atoms_by_entry[entry]])
            there = to_region(xyz, reg)
            back = from_region(there, reg)
            err = float(np.abs(back - xyz).max())
            worst_round = max(worst_round, err)
            if err > 1e-9:
                failures.append(f"{entry} {reg['region']}: round trip {err:.3e} A")
        run.say(f"   worst over all 12 regions and every atom: "
                f"{worst_round:.3e} A  [{'ok' if worst_round <= 1e-9 else 'FAIL'}]")

        run.say("\n3. the deposited ligand lands inside its own region")
        # Expectation taken from the region pipeline's own output, in the
        # deposited frame, and reproduced here through the frame machinery.
        for reg in regions:
            if reg["region"] == "M":
                continue
            entry = reg["entry"].lower()
            code = ligands[entry]["code"]
            copies = group_by_residue(
                [a for a in atoms_by_entry[entry] if a.resname == code])
            expected = reg.get("contents", {}).get("ownLigand")
            # Skipped LOUDLY. X regions hold no copy of their own ligand (the
            # centre is transplanted from the structure where that drug binds),
            # so there is nothing to check, and a check that silently does
            # nothing is worse than no check at all.
            if not expected:
                run.say(f"   {entry} {reg['region']:<2s}  no own ligand copy "
                        "in this region, nothing to reproduce  [skipped]")
                continue
            best = 0
            for key, group in copies.items():
                g = np.array([[a.x, a.y, a.z] for a in group])
                local = to_region(g, reg)
                sides = np.array(reg.get("sides") or [reg["side"]] * 3, float)
                n = int(inside_strict(local, np.zeros(3), np.eye(3), sides / 2).sum())
                best = max(best, n)
            ok = best == expected
            if not ok:
                failures.append(f"{entry} {reg['region']}: ligand inside "
                                f"{best}, region pipeline said {expected}")
            run.say(f"   {entry} {reg['region']:<2s}  ligand atoms inside "
                    f"{best:>3d}  expected {expected:>3d}  "
                    f"[{'ok' if ok else 'FAIL'}]")

        run.say("\n4. distances are preserved")
        worst_dist = 0.0
        for reg in regions:
            entry = reg["entry"].lower()
            code = ligands[entry]["code"]
            group = next(iter(group_by_residue(
                [a for a in atoms_by_entry[entry] if a.resname == code]).values()))
            g = np.array([[a.x, a.y, a.z] for a in group])
            d0 = np.linalg.norm(g[:, None, :] - g[None, :, :], axis=-1)
            t = to_region(g, reg)
            d1 = np.linalg.norm(t[:, None, :] - t[None, :, :], axis=-1)
            worst_dist = max(worst_dist, float(np.abs(d1 - d0).max()))
        ok = worst_dist <= 1e-9
        if not ok:
            failures.append(f"distances changed by up to {worst_dist:.3e} A")
        run.say(f"   worst pairwise distance change: {worst_dist:.3e} A  "
                f"[{'ok' if ok else 'FAIL'}]")

        # A deliberately wrong transform must be caught. A gate that cannot
        # fail is not a gate, and this is the cheapest way to show it can.
        run.say("\n5. the gate catches a wrong transform")
        reg = regions[0]
        entry = reg["entry"].lower()
        xyz = np.array([[a.x, a.y, a.z] for a in atoms_by_entry[entry]])[:200]
        sabotaged = dict(reg)
        q = np.array(reg["quaternion"], float).copy()
        q[1] += 0.05                      # no longer the same rotation
        q /= np.linalg.norm(q)
        sabotaged["quaternion"] = q.tolist()
        bad = from_region(to_region(xyz, reg), sabotaged)
        caught = float(np.abs(bad - xyz).max()) > 1e-3
        run.say(f"   perturbed quaternion round trip differs by "
                f"{float(np.abs(bad - xyz).max()):.3f} A  "
                f"[{'ok, the check would catch it' if caught else 'FAIL'}]")
        if not caught:
            failures.append("a wrong transform survives the round trip check")

        if failures:
            run.say("")
            for f in failures:
                run.say(f"  FAILED  {f}")
            fail("the frame machinery is not trustworthy. Nothing is docked: "
                 "a pose returned in a region frame could not be brought back "
                 "to the deposited frame, and the error would look plausible.")

        run.count("regions checked", len(regions))
        run.say("\nThe frame change is reversible and rigid. Poses may be "
                "carried back for measurement.")


if __name__ == "__main__":
    main()
