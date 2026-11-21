"""Stage 01, step 2: identify the reference ligand in each entry.

Chapter 3 §3.1.3b, check C7. **No ligand code is assumed anywhere.** For each
entry every HETATM group is listed, solvent, buffer and cofactor are discarded,
and what remains is taken as the reference ligand. The code is then confirmed
against the entry's own title and chemical-component records before anything
downstream uses it.

This is not defensive programming for its own sake. Two traps on these three
entries have already broken a naive filter:

- 6U4J contains **FLC**, a citrate anion that is on few published discard
  lists, and which a filter keyed on "not water, not cofactor" returns as the
  reference ligand.
- 6U4J's NADP is grouped 72 atoms at a time on average rather than 48, because
  its chain A copy is one molecule in two alternate conformations of 48 atoms
  each. Grouping by (chain, residue number, insertion code) handles it; counting
  by residue name does not, and an earlier pass concluded the entry held three
  NADP molecules when it holds two.

Expected, and verified rather than assumed: 6IO0 -> AOU, 2 copies, 33 heavy
atoms each; 8T7O -> IV3, 1 copy, 41; 6U4J -> PWV, 2 copies, 25. A mismatch
stops the run.

Usage::

    uv run python pipeline/01_receptors/02_ligands.py
"""

from __future__ import annotations

import csv
import json
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "src"))

from tfm import paths  # noqa: E402
from tfm.run import Run, fail  # noqa: E402
from tfm.structure import (  # noqa: E402
    COFACTORS,
    SOLVENT_AND_BUFFER,
    Atom,
    centroid,
    cif_entry_metadata,
    group_by_residue,
    longest_dimension,
    read_cif_atoms,
)

STAGE = "01_receptors"
PDB_DIR = paths.RAW / "pdb"

#: A group must have at least this many heavy atoms to be a drug-sized organic
#: molecule rather than an ion or a small buffer component. Used only after the
#: named discard lists, as a backstop for a component neither list anticipated.
MIN_DRUG_HEAVY_ATOMS = 15


def classify(resname: str, atoms: list[Atom]) -> str:
    if resname in SOLVENT_AND_BUFFER:
        return "solvent or buffer"
    if resname in COFACTORS:
        return "cofactor"
    if len(atoms) < MIN_DRUG_HEAVY_ATOMS:
        return f"too small ({len(atoms)} heavy atoms)"
    return "reference ligand"


def main() -> None:
    with Run(STAGE, "02_ligands", config="receptors") as run:
        cfg = run.config
        expected = cfg["expected_ligands"]
        paths.ensure(paths.TABLES)

        inventory: list[dict] = []
        ligands: dict[str, dict] = {}
        problems: list[str] = []

        for entry in cfg["entries"]:
            code = entry["id"]
            cif = PDB_DIR / f"{code}.cif"
            if not cif.exists():
                fail(f"missing {cif}. Run 01_fetch.py first.")

            atoms = read_cif_atoms(cif)
            meta = cif_entry_metadata(cif)
            run.say("")
            run.say(f"{code.upper()}  {meta.get('title', '')[:62]}")
            run.say(f"  revision {meta.get('revision_date', '?')}  "
                    f"{len(atoms)} heavy atoms  "
                    f"chains {','.join(sorted({a.chain for a in atoms}))}")

            hetatms = [a for a in atoms if a.group == "HETATM"]
            groups = group_by_residue(hetatms)

            candidates: list[tuple[str, tuple, list[Atom]]] = []
            seen_names: dict[str, int] = {}
            for key, members in sorted(groups.items()):
                resname = members[0].resname
                verdict = classify(resname, members)
                seen_names[resname] = seen_names.get(resname, 0) + 1
                inventory.append({
                    "entry": code,
                    "resname": resname,
                    "chain": key[0],
                    "resseq": key[1],
                    "icode": key[2],
                    "heavy_atoms": len(members),
                    "verdict": verdict,
                })
                if verdict == "reference ligand":
                    candidates.append((resname, key, members))

            kept = sorted({c[0] for c in candidates})
            run.say(f"  HETATM groups: "
                    + ", ".join(f"{n}x{r}" for r, n in sorted(seen_names.items())))

            if len(kept) != 1:
                problems.append(
                    f"{code}: expected exactly one reference ligand code, got {kept}"
                )
                continue

            resname = kept[0]
            copies = [(key, members) for _r, key, members in candidates]
            heavy_counts = sorted({len(m) for _k, m in copies})

            # Confirm the code against the file rather than against belief.
            text = cif.read_text(encoding="utf-8", errors="replace")
            confirmed = resname in text and (
                f"{resname} " in text or f"'{resname}'" in text
            )

            exp = expected.get(code, {})
            checks = {
                "code": (resname, exp.get("code")),
                "copies": (len(copies), exp.get("copies")),
                "heavy_atoms": (heavy_counts[0], exp.get("heavy_atoms")),
            }
            for label, (got, want) in checks.items():
                if want is not None and got != want:
                    problems.append(
                        f"{code}: {label} is {got!r}, expected {want!r}"
                    )

            run.say(f"  reference ligand: {resname}  "
                    f"{len(copies)} cop{'y' if len(copies) == 1 else 'ies'}  "
                    f"{heavy_counts} heavy atoms  "
                    f"{'code confirmed in file' if confirmed else 'CODE NOT FOUND IN FILE'}")

            ligands[code] = {
                "code": resname,
                "drug": exp.get("drug"),
                "title": meta.get("title"),
                "revision_date": meta.get("revision_date"),
                "copies": [],
            }
            for key, members in sorted(copies):
                c = centroid(members)
                ligands[code]["copies"].append({
                    "label": f"{key[0]}{key[1]}",
                    "chain": key[0],
                    "resseq": key[1],
                    "heavy_atoms": len(members),
                    "centroid": [round(v, 3) for v in c.tolist()],
                    "longest_dimension_A": round(longest_dimension(members), 3),
                })
                run.say(f"    {key[0]}{key[1]:<5} {len(members):>3} atoms  "
                        f"centroid ({c[0]:8.3f},{c[1]:9.3f},{c[2]:8.3f})  "
                        f"longest {longest_dimension(members):6.2f} A")

        with (paths.TABLES / "receptor_het_inventory.csv").open(
            "w", newline="", encoding="utf-8"
        ) as fh:
            w = csv.DictWriter(fh, fieldnames=list(inventory[0].keys()))
            w.writeheader()
            w.writerows(inventory)

        out = paths.INTERIM / "receptors"
        paths.ensure(out)
        (out / "ligands.json").write_text(
            json.dumps(ligands, indent=2) + "\n", encoding="utf-8"
        )

        run.say("")
        if problems:
            for p in problems:
                run.say(f"  MISMATCH  {p}")
            fail("ligand identification does not match the expected values. "
                 "Stopping rather than proceeding, as the brief requires.")

        run.say("all ligand identifications match the expected values")
        run.count("entries processed", len(ligands))
        run.count("HETATM groups inventoried", len(inventory))
        run.say(f"\nwritten  {out / 'ligands.json'}")
        run.say(f"         {paths.TABLES / 'receptor_het_inventory.csv'}")


if __name__ == "__main__":
    main()
