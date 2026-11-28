"""Stage 03, step 1: prepare each receptor for docking, once per region.

Chapter 3 §3.4. Three things happen here, and each is a decision recorded in
``config/docking.yaml`` rather than a default taken silently:

**What is kept.** Waters and crystallisation additives are discarded; the
cofactor is kept. A conserved water is conserved for the ligand that was
crystallised with it, and the screen asks about compounds never seen in this
pocket, so keeping those waters would impose one ligand's hydration pattern on
every candidate. The cofactor is the opposite case: it is part of the working
enzyme and occupies real volume, and in 6IO0 it comes within 3.08 A of a box
surface, so it constrains the site even where it sits outside the region.

**Where the protein's charges come from.** PROPKA, through pdb2pqr, at the same
pH as the library. gnina types atoms; it does not titrate them. If the
ionisation is not assigned here it is not assigned at all, and the receptor
ends up at whatever protonation the deposited file implies, which for a
crystal structure is usually none at all because hydrogens are not resolved.

**Which frame it is written in.** gnina's search box is AXIS-ALIGNED: a centre
and three side lengths, nothing else. Nine of the twelve regions are rotated
cubes and cannot be expressed to gnina in the deposited frame. So the receptor
is written once per region, rotated into that region's own frame, where the box
becomes axis-aligned by construction. Taking the axis-aligned bounding box of a
rotated cube instead would enlarge it by up to sqrt(3), re-admitting residue
132 and discarding the rule that sized the box.

The transform is recorded per region so that poses can be brought back. A pose
measured in the region frame and compared against a crystal ligand in the
deposited frame would be wrong by the rotation, and would look plausible.

Usage::

    uv run python pipeline/03_validation/01_prepare_receptors.py
"""

from __future__ import annotations

import json
import shutil
import subprocess
import sys
import tempfile
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "src"))

import numpy as np  # noqa: E402

from tfm import paths  # noqa: E402
from tfm.boxes import inside_strict  # noqa: E402
from tfm.run import Run, fail, load_config  # noqa: E402
from tfm.structure import quaternion_to_matrix, read_cif_atoms  # noqa: E402

STAGE = "03_validation"
OUT = paths.INTERIM / "docking" / "receptors"
REGIONS = paths.INTERIM / "receptors" / "regions.json"

#: PDB ATOM/HETATM record, by column, 1-indexed as the specification gives
#: them. Written out rather than fstring-guessed: an off-by-one here produces
#: a file that parses to zero atoms, which surfaces much later as a confusing
#: error about bond orders.
PDB_FMT = (
    "{record:<6s}{serial:>5d} {name:^4s}{altloc:1s}{resname:>3s} "
    "{chain:1s}{resseq:>4d}{icode:1s}   "
    "{x:>8.3f}{y:>8.3f}{z:>8.3f}{occ:>6.2f}{bfac:>6.2f}          "
    "{element:>2s}\n"
)


def pdb_line(a, serial: int, xyz: np.ndarray) -> str:
    name = a.name if len(a.name) >= 4 else f" {a.name:<3s}"
    return PDB_FMT.format(
        record=a.group, serial=serial, name=name, altloc=" ",
        resname=a.resname, chain=a.chain, resseq=a.resseq, icode=" ",
        x=float(xyz[0]), y=float(xyz[1]), z=float(xyz[2]),
        occ=1.0, bfac=float(getattr(a, "bfactor", 0.0) or 0.0),
        element=(a.element or a.name[0])[:2],
    )


def write_pdb(path: Path, atoms: list, coords: np.ndarray) -> None:
    with path.open("w", encoding="utf-8") as fh:
        for i, (a, xyz) in enumerate(zip(atoms, coords), 1):
            fh.write(pdb_line(a, i, xyz))
        fh.write("END\n")


def protonate(src: Path, dst: Path, ph: float, run: Run) -> dict:
    """Assign the protein's ionisation with PROPKA, through pdb2pqr.

    Returns what was done, so the run can report it rather than assert it.
    pdb2pqr titrates standard residues only, so the cofactor is carried
    through unchanged: NADP's phosphates are fully deprotonated at any
    physiological pH, so there is nothing to predict.
    """
    with tempfile.TemporaryDirectory() as tmp:
        pqr = Path(tmp) / "out.pqr"
        out_pdb = Path(tmp) / "out.pdb"
        cmd = [
            "pdb2pqr", "--ff=AMBER", "--keep-chain",
            "--titration-state-method=propka", f"--with-ph={ph}",
            "--pdb-output", str(out_pdb), str(src), str(pqr),
        ]
        proc = subprocess.run(cmd, capture_output=True, text=True)
        if proc.returncode != 0 or not out_pdb.exists():
            fail("pdb2pqr failed on "
                 f"{src.name}:\n{proc.stderr[-2000:]}")
        shutil.copy(out_pdb, dst)

        # Count what it actually assigned, rather than trusting that it ran.
        text = dst.read_text(encoding="utf-8")
        n_h = sum(1 for ln in text.splitlines()
                  if ln.startswith(("ATOM", "HETATM"))
                  and ln[76:78].strip() == "H")
        return {"hydrogens_added": n_h, "stderr_tail": proc.stderr[-400:]}


def main() -> None:
    with Run(STAGE, "01_prepare_receptors", config="docking") as run:
        cfg = run.config
        rcfg = cfg["receptor"]
        ph = rcfg["protonation"]["ph"]

        if not REGIONS.exists():
            fail(f"no regions at {REGIONS}. Run 01_receptors/06_regions.py.")
        regions = json.loads(REGIONS.read_text(encoding="utf-8"))["regions"]

        # Read from the receptors config, so there is one definition of
        # which residue the boxes exclude.
        excluded_residue = load_config("receptors")["excluded_residue"]
        keep_cofactor = set(rcfg["cofactor"]["codes"]) if rcfg["cofactor"]["keep"] else set()
        drop_buffers = set(rcfg["buffers"]["codes"])

        if OUT.exists():
            shutil.rmtree(OUT)
        paths.ensure(OUT)

        run.say(f"protonation: {rcfg['protonation']['tool']} / "
                f"{rcfg['protonation']['method']} at pH {ph}")
        run.say(f"waters kept: {rcfg['waters']['keep']}   "
                f"cofactor kept: {rcfg['cofactor']['keep']}")
        run.say("")

        entries = sorted({r["entry"].lower() for r in regions})
        manifest = []

        for entry in entries:
            atoms = read_cif_atoms(paths.RAW / "pdb" / f"{entry}.cif")

            waters = [a for a in atoms if a.resname == "HOH"]
            buffers = [a for a in atoms if a.resname in drop_buffers]
            # Keep the highest-occupancy conformer per atom position so
            # disordered side chains and cofactors are not duplicated with
            # blank altloc and occupancy 1.00.
            def dedup_altlocs(atom_list: list) -> list:
                best: dict[tuple, object] = {}
                order: list[tuple] = []
                for a in atom_list:
                    key = (a.group, a.chain, a.resseq, a.icode, a.name)
                    if key not in best:
                        best[key] = a
                        order.append(key)
                    else:
                        prev = best[key]
                        if (a.occupancy, prev.altloc not in ("", ".", "A")) > (
                            prev.occupancy, a.altloc not in ("", ".", "A")
                        ):
                            best[key] = a
                return [best[k] for k in order]

            kept = dedup_altlocs([
                a for a in atoms
                if a.group == "ATOM" or (a.resname in keep_cofactor)
            ])
            dropped_ligand = [a for a in atoms
                              if a.group == "HETATM"
                              and a.resname not in keep_cofactor
                              and a.resname != "HOH"
                              and a.resname not in drop_buffers]

            run.say(f"=== {entry.upper()} ===")
            run.say(f"  protein atoms kept        {sum(1 for a in kept if a.group == 'ATOM'):>6d}")
            run.say(f"  cofactor atoms kept       {sum(1 for a in kept if a.group == 'HETATM'):>6d}")
            run.say(f"  waters discarded          {len(waters):>6d}")
            run.say(f"  buffer atoms discarded    {len(buffers):>6d}")
            run.say(f"  ligand atoms removed      {len(dropped_ligand):>6d}  "
                    f"(the thing to be found)")

            xyz = np.array([[a.x, a.y, a.z] for a in kept])

            # Deposited frame first, because pdb2pqr must see the protein as
            # deposited: rotating before protonation would be harmless but
            # would make the PROPKA output impossible to compare with the
            # literature, and protonating once is cheaper than nine times.
            raw = OUT / f"{entry}_deposited.pdb"
            write_pdb(raw, kept, xyz)
            prot = OUT / f"{entry}_protonated.pdb"
            info = protonate(raw, prot, ph, run)
            run.say(f"  hydrogens added           {info['hydrogens_added']:>6d}")

            # Read the protonated file back: pdb2pqr renumbers and inserts
            # atoms, so the hydrogen positions must come from ITS output, not
            # from a transform of the input.
            plines = [ln for ln in prot.read_text(encoding="utf-8").splitlines()
                      if ln.startswith(("ATOM", "HETATM"))]
            pxyz = np.array([[float(ln[30:38]), float(ln[38:46]),
                              float(ln[46:54])] for ln in plines])

            for reg in [r for r in regions if r["entry"].lower() == entry]:
                label = reg["region"]
                centre = np.array(reg["centre"], float)
                q = np.array(reg["quaternion"], float)
                R = quaternion_to_matrix(q)
                sides = np.array(reg.get("sides") or [reg["side"]] * 3, float)

                if label == "M" and not np.allclose(R, np.eye(3), atol=1e-9):
                    fail("M is expected to be axis-aligned, but its rotation "
                         "is not the identity. The config asserts this.")

                # a' = R (a - centre). In this frame the box is centred on the
                # origin and aligned with the axes, which is the only kind of
                # box gnina can be given.
                local = (pxyz - centre) @ R.T
                out_pdb = OUT / f"{entry}_{label}.pdb"
                with out_pdb.open("w", encoding="utf-8") as fh:
                    for ln, v in zip(plines, local):
                        fh.write(f"{ln[:30]}{v[0]:>8.3f}{v[1]:>8.3f}"
                                 f"{v[2]:>8.3f}{ln[54:]}\n")
                    fh.write("END\n")

                # The box, in the frame just written. Verified rather than
                # assumed: the same strict test the region was built with must
                # still hold here, now that the receptor has moved instead of
                # the box.
                inside = int(inside_strict(local, np.zeros(3), np.eye(3),
                                           sides / 2).sum())

                # Residue 132, re-checked in the frame actually written. The
                # tolerance is 1e-3 A, not the 1e-9 used when the boxes were
                # built: a PDB carries three decimal places, so the limiting
                # atom, which sits exactly on a face, lands inside or outside
                # by rounding when it is written out. That is file precision,
                # not geometry.
                res132 = [i for i, ln in enumerate(plines)
                          if ln[22:26].strip() == str(excluded_residue)
                          and ln.startswith("ATOM")]
                r_local = local[res132]
                r_elem = [(plines[i][76:78].strip()
                           or plines[i][12:16].strip()[0]) for i in res132]
                depth = (sides / 2) - np.abs(r_local)      # >0 means inside
                worst = depth.min(axis=1)
                heavy_in = [i for i, e in enumerate(r_elem)
                            if e != "H" and worst[i] > 1e-3]
                h_in = [i for i, e in enumerate(r_elem)
                        if e == "H" and worst[i] > 1e-3]

                if label != "M" and heavy_in:
                    fail(f"{entry} region {label}: {len(heavy_in)} HEAVY atom(s) "
                         f"of residue {excluded_residue} are inside the box "
                         "after the frame change. The rotation is wrong, or "
                         "the box is.")

                # Hydrogens are a different matter, and a real limitation
                # rather than an error. The box rule is defined on HEAVY
                # atoms, which is what Chapter 3 §3.3.2 specifies and what the
                # pre-registered self-test reproduces. A protonated receptor
                # carries hydrogens about 1 A beyond those heavy atoms, so
                # residue 132's hydrogens CAN protrude into a box its heavy
                # atoms are excluded from. Re-deriving the boxes on protonated
                # coordinates would invalidate every pre-registered value and
                # change a rule the chapter states; the guard against a pose
                # actually reaching residue 132 is the 4.5 A contact rule
                # applied afterwards, not the box. So this is measured and
                # reported, never silently accepted.
                h_depth = float(max([worst[i] for i in h_in], default=0.0))
                manifest.append({
                    "entry": entry, "region": label,
                    "receptor": out_pdb.name,
                    "centre_deposited": [round(float(v), 4) for v in centre],
                    "quaternion_wxyz": [round(float(v), 6) for v in q],
                    "box_centre": [0.0, 0.0, 0.0],
                    "box_size": [round(float(v), 4) for v in sides],
                    "atoms_in_box": inside,
                    "residue132_heavy_inside": len(heavy_in),
                    "residue132_hydrogens_inside": len(h_in),
                    "residue132_hydrogen_depth_A": round(h_depth, 3),
                })
                flag = ("" if label == "M"
                        else f"  res{excluded_residue} H inside {len(h_in)}"
                             + (f" (deepest {h_depth:.2f} A)" if h_in else ""))
                run.say(f"    region {label}  box {sides[0]:.2f} x {sides[1]:.2f} "
                        f"x {sides[2]:.2f} A  receptor atoms inside {inside}{flag}")
            run.say("")

        (OUT / "manifest.json").write_text(
            json.dumps({"ph": ph, "receptors": manifest}, indent=2) + "\n",
            encoding="utf-8")

        run.count("receptor files written", len(manifest))
        run.say(f"\nwritten  {OUT}/")
        run.say("\nEach region has its own receptor, rotated into that region's "
                "frame, where the box\nis axis-aligned and centred on the "
                "origin. Poses must be rotated back before they\nare measured "
                "against anything in the deposited frame.")


if __name__ == "__main__":
    main()
