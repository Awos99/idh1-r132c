"""Stage 01, step 5: export the receptors and search regions for the viewer.

Same contract as the library's export step: this stage writes its own view data
into ``app/public/data/receptors/`` and registers itself in the manifest, so
adding a stage to the viewer never means touching another stage's code.

Nothing here computes a result. It reshapes what stage 01 already produced,
plus the coordinates themselves, into what a browser can load.

The boxes are exported as their eight corners rather than as a centre and a
side, because they are **rotated**: a viewer that drew an axis-aligned box from
a centre and a side would show the wrong region, and would show it
convincingly.

Usage::

    uv run python pipeline/01_receptors/05_export_app.py
"""

from __future__ import annotations

import csv
import json
import shutil
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "src"))

import numpy as np  # noqa: E402

from tfm import paths  # noqa: E402
from tfm.boxes import corners, inside_strict  # noqa: E402
from tfm.run import Run, load_config, fail  # noqa: E402
from tfm.structure import group_by_residue, quaternion_to_matrix, read_cif_atoms  # noqa: E402

STAGE = "01_receptors"
SLUG = "receptors"
OUT = paths.APP_DATA / SLUG
INTERIM = paths.INTERIM / "receptors"


def read_csv(path: Path) -> list[dict]:
    if not path.exists():
        return []
    with path.open("r", encoding="utf-8") as fh:
        return list(csv.DictReader(fh))


def update_manifest(entry: dict) -> None:
    paths.ensure(paths.APP_DATA)
    p = paths.APP_DATA / "manifest.json"
    manifest = {"stages": []}
    if p.exists():
        try:
            manifest = json.loads(p.read_text(encoding="utf-8"))
        except json.JSONDecodeError:
            pass
    stages = [s for s in manifest.get("stages", []) if s.get("slug") != SLUG]
    stages.append(entry)
    stages.sort(key=lambda s: s.get("order", 99))
    p.write_text(json.dumps({"stages": stages}, indent=2) + "\n", encoding="utf-8")


def main() -> None:
    with Run(STAGE, "05_export_app", config="receptors") as run:
        cfg = run.config
        # Prefer the full region set; fall back to the self-test's two boxes
        # so the viewer still works before 06_regions.py has been run.
        boxes = read_csv(paths.TABLES / "receptor_regions.csv")
        if not boxes:
            boxes = read_csv(paths.TABLES / "receptor_selftest_boxes.csv")
        if not boxes:
            fail("no boxes yet. Run 04_selftest_boxes.py first.")

        ligands = json.loads((INTERIM / "ligands.json").read_text(encoding="utf-8"))
        superpose = json.loads((INTERIM / "superposition.json").read_text(encoding="utf-8")) \
            if (INTERIM / "superposition.json").exists() else {"transforms": {}}

        if OUT.exists():
            shutil.rmtree(OUT)
        paths.ensure(OUT / "structures")

        # Coordinates for display. The .pdb is the convenience copy; the
        # numbers in this project all come from the .cif, which is why the
        # viewer is for looking rather than for measuring.
        for entry in cfg["entries"]:
            src = paths.RAW / "pdb" / f"{entry['id']}.pdb"
            if src.exists():
                shutil.copy(src, OUT / "structures" / f"{entry['id']}.pdb")
        run.count("structures copied", len(list((OUT / "structures").glob("*.pdb"))))

        regions = []
        for b in boxes:
            centre = np.array([float(b["centre_x"]), float(b["centre_y"]),
                               float(b["centre_z"])])
            q = np.array([float(v) for v in b["quaternion_wxyz"].split(";")])
            R = quaternion_to_matrix(q)
            # Three half-sides. M is rectangular, so taking side_A (the
            # longest) for all three axes would draw a box larger than the
            # one that was built, and draw it convincingly.
            sides = np.array([float(v) for v in b["sides_xyz_A"].split(";")]) \
                if b.get("sides_xyz_A") else np.full(3, float(b["side_A"]))
            half = sides / 2
            regions.append({
                "entry": b["entry"].lower(),
                "region": b["region"],
                "centre": [round(float(v), 4) for v in centre],
                "side": round(float(b["side_A"]), 4),
                "sides": [round(float(v), 4) for v in sides],
                "cubic": bool(np.ptp(sides) < 1e-6),
                "spin": float(b["spin_deg"]),
                "quaternion": [round(float(v), 6) for v in q],
                "corners": [[round(v, 4) for v in c]
                            for c in corners(centre, R, half)],
                "provenance": b.get("provenance", "native"),
                "source": b.get("source", ""),
                "rmsdCarried": float(b.get("rmsd_carried_A") or 0),
                "limitingAtom": b["limiting_atom"],
                "limitingDistance": float(b["limiting_distance_A"]),
                "contents": {
                    "ownLigand": int(b["own_ligand_inside"]),
                    "headroom": float(b["headroom_A"]) if b["headroom_A"] else None,
                    "otherCopy": int(b["other_copy_atoms"]),
                    "nadph": int(b["nadph_atoms"]),
                    "waters": int(b["waters"]),
                    "residue132": int(b["residue_132_inside"]),
                    "proteinAtoms": int(b["protein_atoms"]),
                    "proteinResidues": int(b["protein_residues"]),
                },
            })

        # Names for the groups a viewer will meet. The drug's own name comes
        # from the entry (confirmed against HETNAM and the title, never
        # assumed from the code); the rest are the standard PDB chemical
        # component names. A three-letter code identifies a molecule without
        # telling anyone what it is.
        COMPONENT_NAMES = {
            "NAP": "NADP+ (nicotinamide adenine dinucleotide phosphate)",
            "NDP": "NADPH (reduced NADP+)",
            # Both are citrate. 6IO0 deposits it as CIT (citric acid) and
            # 6U4J as FLC (the anion). Same buffer component, different
            # protonation state in the chemical component dictionary, which
            # is why a discard list keyed on one code misses the other. FLC
            # is the one that was missing from the usual list.
            "CIT": "citrate (citric acid)",
            "FLC": "citrate anion",
            "GOL": "glycerol",
            "CL": "chloride ion",
            "SO4": "sulfate ion",
            "EDO": "ethylene glycol",
            "MG": "magnesium ion",
            "CA": "calcium ion",
            "ACT": "acetate ion",
        }

        def het_groups(entry_id: str, atoms: list, drug_code: str,
                       drug_name: str | None) -> list[dict]:
            """Every non-water heteroatom group, named and placed.

            For each one, how many of its atoms fall inside each region of
            this entry, computed with the same strict test the pipeline used.
            A viewer that only draws boxes can show a molecule apparently
            outside one and give no way to find out which molecule it is.
            """
            mine = [r for r in regions if r["entry"] == entry_id]
            frames = [(r["region"],
                       np.array(r["centre"], float),
                       quaternion_to_matrix(np.array(r["quaternion"], float)),
                       np.array(r["sides"], float) / 2)
                      for r in mine]
            out = []
            groups = group_by_residue([a for a in atoms
                                       if a.group == "HETATM"
                                       and a.resname != "HOH"])
            for (chain, resseq, icode), group in sorted(groups.items()):
                xyz = np.array([[a.x, a.y, a.z] for a in group])
                code = group[0].resname
                if code == drug_code:
                    role, name = "drug", (drug_name or code)
                elif code in ("NDP", "NAP"):
                    role, name = "cofactor", COMPONENT_NAMES.get(code, code)
                else:
                    role, name = "buffer", COMPONENT_NAMES.get(code, code)
                out.append({
                    "label": f"{code} {chain}{resseq}{icode.strip()}",
                    "name": name,
                    "resname": code,
                    "chain": chain, "resseq": resseq,
                    "role": role,
                    "atoms": len(group),
                    "centroid": [round(float(v), 3) for v in xyz.mean(axis=0)],
                    "inside": {
                        label: int(inside_strict(xyz, c, R, h).sum())
                        for label, c, R, h in frames
                    },
                })
            return out

        # Marker atoms the viewer highlights: residue 132 of each chain, and
        # the pocket anchors the pose rule uses.
        markers = {}
        for entry in cfg["entries"]:
            atoms = read_cif_atoms(paths.RAW / "pdb" / f"{entry['id']}.cif")
            res = cfg["excluded_residue"]
            markers[entry["id"]] = {
                "residue132": [
                    {"chain": a.chain, "name": a.name,
                     "xyz": [round(a.x, 3), round(a.y, 3), round(a.z, 3)]}
                    for a in atoms if a.resseq == res and a.group == "ATOM"
                ],
                "ligandCopies": [
                    {"label": f"{k[0]}{k[1]}", "atoms": len(v)}
                    for k, v in sorted(group_by_residue(
                        [a for a in atoms
                         if a.resname == ligands[entry["id"]]["code"]]).items())
                ],
                # Every non-water heteroatom group, named, so the viewer can
                # say what a molecule IS when it is clicked. Drawing the drug,
                # the cofactor and the buffer in one colour invites the
                # reasonable conclusion that a box has missed its ligand when
                # what is actually outside it is NADP.
                "hetGroups": het_groups(entry["id"], atoms,
                                        ligands[entry["id"]]["code"],
                                        ligands[entry["id"]].get("drug")),
            }

        payload = {
            "entries": [
                {
                    "id": e["id"],
                    "variant": e["variant"],
                    "resolution": e["resolution_A"],
                    "role": e["role"],
                    "ligand": ligands[e["id"]]["code"],
                    "drug": ligands[e["id"]].get("drug"),
                    "title": ligands[e["id"]].get("title"),
                    "revision": ligands[e["id"]].get("revision_date"),
                    "copies": ligands[e["id"]]["copies"],
                }
                for e in cfg["entries"]
            ],
            "superposition": superpose.get("transforms", {}),
            "superpositionRows": read_csv(paths.TABLES / "receptor_superposition.csv"),
            "regions": regions,
            "markers": markers,
            "excludedResidue": cfg["excluded_residue"],
            "contactCutoff": cfg["contact_cutoff_A"],
            # Which (entry, region) pairs the screen actually runs in, read
            # from the docking config rather than restated here. Twelve
            # regions are built and three are screened; the viewer marks which
            # is which, and must not be able to disagree with the file the
            # screen reads.
            "screenRegions": load_config("docking").get("screen", {})
                .get("regions", []),
        }
        (OUT / "receptors.json").write_text(
            json.dumps(payload, indent=2) + "\n", encoding="utf-8")

        update_manifest({
            "slug": SLUG, "order": 1, "title": "Search regions",
            "subtitle": "Receptor preparation and the search regions",
            "stage": STAGE, "chapter": "3.1, 3.3.2", "ready": True,
        })

        run.count("regions exported", len(regions))
        run.say(f"\nwritten  {OUT / 'receptors.json'}")
        run.say(f"         {OUT / 'structures'}/")


if __name__ == "__main__":
    main()
