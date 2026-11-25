"""Stage 03, step 9: is the pose physically possible, not just close?

RMSD answers one question only: *is this the crystal pose*. It cannot answer
*is this pose possible at all*. A pose can sit 0.5 A from the answer and still
carry a bond length no chemistry allows, or push a ligand atom through a
protein side chain. Those poses score well, because the scoring function is
not a geometry checker.

**This is why the step exists, and why it runs here rather than in the
screen.** The screen docks library compounds that have no crystal pose, so
RMSD is unavailable there by definition and plausibility is the only quality
signal left. Measuring plausibility where the answer IS known is what licenses
relying on it where the answer is not.

PoseBusters applies the checks a crystallographer would:

* **the ligand by itself**: sanitisable, connected, no radicals, bond lengths
  and angles within bounds, no internal clash, rings flat where they must be,
  conformer energy not absurd against an ensemble;
* **the ligand against the protein**: not floating away from the site, no
  steric clash, no volume overlap with protein, cofactor or waters;
* **the ligand against the crystal pose**: RMSD within the threshold, which is
  the one check a library compound cannot be given.

Two questions this is built to answer, both of which the RMSD table leaves
open:

1. **Are the poses we accepted physically sound?** A pass on RMSD plus a fail
   on geometry would mean the validation is weaker than it looks.
2. **Would a plausibility filter have caught what RMSD caught?** If the
   top-ranked pose that is wrong by RMSD is also physically invalid, then the
   screen has a cheap check that flags it without knowing the answer. If it is
   perfectly valid, it does not, and the screen's ranking is as blind as the
   RMSD table says.

Usage::

    uv run python pipeline/03_validation/09_posebusters.py
"""

from __future__ import annotations

import csv
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "src"))

import pandas as pd  # noqa: E402
from posebusters import PoseBusters  # noqa: E402
from rdkit import Chem, RDLogger  # noqa: E402

from tfm import paths  # noqa: E402
from tfm.run import Run, fail  # noqa: E402

STAGE = "03_validation"
WORK = paths.INTERIM / "docking" / "validation"
RECEPTORS = paths.INTERIM / "docking" / "receptors"

#: Tag in the pose filename -> label used in the table and the viewer. ``base``
#: is the run at the config's own settings, which carries no tag.
VARIANT_FILE = {
    "base": "{stem}_poses_deposited.sdf",
    "cnnnone": "{stem}_cnnnone_poses_deposited.sdf",
    "exh64": "{stem}_exh64_poses_deposited.sdf",
    "regionM": "{stem}_regionM_poses_deposited.sdf",
}

#: The checks, grouped the way the table reports them, using PoseBusters' own
#: column names. The grouping is not cosmetic: it separates **what the screen
#: can be given** from **what only a redocking test can be given**.
#:
#: ``chemistry``, ``geometry`` and ``protein`` need the pose and the receptor
#: and nothing else, so a library compound with no crystal structure can be
#: judged on them. ``identity`` compares the docked molecule with the
#: deposited one and RMSD measures the distance to it; both need the answer,
#: so neither is available in the screen. Only the first three go into the
#: headline verdict.
GROUPS = {
    "chemistry": ["mol_pred_loaded", "sanitization", "inchi_convertible",
                  "all_atoms_connected", "no_radicals"],
    "geometry": ["bond_lengths", "bond_angles", "internal_steric_clash",
                 "aromatic_ring_flatness", "non-aromatic_ring_non-flatness",
                 "double_bond_flatness", "internal_energy"],
    "protein": ["protein-ligand_maximum_distance",
                "minimum_distance_to_protein",
                "minimum_distance_to_organic_cofactors",
                "minimum_distance_to_inorganic_cofactors",
                "minimum_distance_to_waters",
                "volume_overlap_with_protein",
                "volume_overlap_with_organic_cofactors",
                "volume_overlap_with_inorganic_cofactors",
                "volume_overlap_with_waters"],
}

#: Checks that need the deposited ligand, reported but kept out of the verdict.
IDENTITY = ["molecular_formula", "molecular_bonds",
            "double_bond_stereochemistry", "tetrahedral_chirality"]

#: The groups a library compound could be judged on, and so the ones the
#: headline verdict is built from.
SCREENABLE = ("chemistry", "geometry", "protein")


def rmsd_column(res: dict) -> str | None:
    """PoseBusters names the RMSD check after the threshold it was given.

    The column comes back as ``rmsd_<=_2a`` with the number and the unit
    written into the name, so it is found rather than hard-coded: a changed
    threshold in the config must not silently stop matching.
    """
    for k in res:
        if k.startswith("rmsd_") and k != "rmsd_":
            return k
    return None


def split_poses(path: Path) -> list[Chem.Mol]:
    """Every pose in the file, in rank order, hydrogens kept."""
    return [m for m in Chem.SDMolSupplier(str(path), removeHs=False,
                                          sanitize=True) if m is not None]


def main() -> None:
    RDLogger.DisableLog("rdApp.*")

    with Run(STAGE, "09_posebusters", config="docking") as run:
        cfg = run.config.get("posebusters")
        if not cfg:
            fail("no posebusters block in config/docking.yaml")

        redock_rows = []
        with (paths.TABLES / "validation_redock.csv").open(encoding="utf-8") as fh:
            redock_rows = list(csv.DictReader(fh))
        if not redock_rows:
            fail("no validation_redock.csv. Run 03_redock.py first.")

        buster = PoseBusters(config=cfg["config"])
        # The threshold is set here rather than left at the package default,
        # so this table and the redocking table cannot disagree about what
        # "close enough" means.
        for module in buster.config["modules"]:
            if module["function"] == "rmsd":
                module["parameters"]["rmsd_threshold"] = cfg["rmsd_threshold_A"]

        rows: list[dict] = []
        for r in redock_rows:
            entry, copy = r["entry"].lower(), r["copy"]
            stem = f"{entry}_{copy}"
            cond = RECEPTORS / f"{entry}_deposited.pdb"
            true = WORK / f"{stem}_crystal.sdf"
            if not cond.exists() or not true.exists():
                run.say(f"  {stem}: no receptor or crystal pose, skipped")
                continue

            for variant in cfg["variants"]:
                pred = WORK / VARIANT_FILE[variant].format(stem=stem)
                if not pred.exists():
                    continue
                poses = split_poses(pred)
                if not poses:
                    run.say(f"  {stem} {variant}: no readable poses")
                    continue

                run.say(f"--- {entry.upper()} {copy} · {variant} "
                        f"({len(poses)} poses) ---")
                # PoseBusters wants files, so each pose goes out on its own.
                # Written beside the source rather than in a temp directory:
                # a failed check is worth being able to open afterwards.
                out_dir = WORK / "posebusters" / f"{stem}_{variant}"
                paths.ensure(out_dir)
                files = []
                for rank, mol in enumerate(poses, 1):
                    one = out_dir / f"rank{rank}.sdf"
                    w = Chem.SDWriter(str(one))
                    w.write(mol)
                    w.close()
                    files.append(one)

                # One call for the whole file. Called per pose instead, the
                # protein and its cofactors are parsed again for every one of
                # them, which dominates the runtime and changes no answer.
                df = buster.bust(files, mol_true=true, mol_cond=cond,
                                 full_report=True)
                for rank, (_idx, series) in enumerate(df.iterrows(), 1):
                    res = series.to_dict()
                    rcol = rmsd_column(res)
                    grouped = {}
                    for name, keys in {**GROUPS,
                                       "identity": IDENTITY}.items():
                        got = [bool(res[k]) for k in keys
                               if k in res and res[k] is not None
                               and not pd.isna(res[k])]
                        grouped[name] = all(got) if got else None

                    row = {
                        "entry": r["entry"], "copy": copy, "variant": variant,
                        "drug": r["drug"], "rank": rank,
                        "rmsd_A": (round(float(res["rmsd"]), 3)
                                   if "rmsd" in res and not pd.isna(res["rmsd"])
                                   else ""),
                        "chemistry_ok": grouped["chemistry"],
                        "geometry_ok": grouped["geometry"],
                        "protein_ok": grouped["protein"],
                        # The headline PoseBusters verdict: everything except
                        # the RMSD check, which is the part a library compound
                        # can never be given.
                        "pb_valid": all(grouped[g] for g in SCREENABLE
                                        if grouped.get(g) is not None),
                        "identity_ok": grouped.get("identity"),
                        "rmsd_within_threshold": (
                            bool(res[rcol])
                            if rcol and not pd.isna(res[rcol]) else ""),
                    }
                    # Every individual check, so a failure can be traced to
                    # the check that produced it rather than to a group.
                    for name, keys in {**GROUPS, "identity": IDENTITY}.items():
                        for k in keys:
                            if k in res:
                                row[k] = ("" if res[k] is None or pd.isna(res[k])
                                          else bool(res[k]))
                    rows.append(row)

                    flags = [k for g in SCREENABLE for k in GROUPS[g]
                             if k in res and res[k] is not None
                             and not pd.isna(res[k]) and not bool(res[k])]
                    mark = "valid" if row["pb_valid"] else "INVALID"
                    rmsd = f"{row['rmsd_A']:>6}" if row["rmsd_A"] != "" else "     -"
                    run.say(f"   rank {rank:>2}  rmsd {rmsd} A  {mark}"
                            + (f"   {', '.join(flags)}" if flags else ""))

        if not rows:
            fail("no poses checked.")

        paths.ensure(paths.TABLES)
        out = paths.TABLES / "validation_posebusters.csv"
        with out.open("w", newline="", encoding="utf-8") as fh:
            w = csv.DictWriter(fh, fieldnames=list(rows[0].keys()))
            w.writeheader()
            w.writerows(rows)

        base = [x for x in rows if x["variant"] == "base"]
        tops = [x for x in base if x["rank"] == 1]
        run.say("")
        run.count("poses checked", len(rows))
        run.count("physically valid", sum(1 for x in rows if x["pb_valid"]))
        run.count("top-ranked poses at the screen's settings", len(tops))
        run.count("of those, physically valid",
                  sum(1 for x in tops if x["pb_valid"]))

        # The question the step was built for: does plausibility catch what
        # RMSD caught? Answered from the table rather than asserted.
        run.say("")
        for x in tops:
            near = x["rmsd_within_threshold"] is True
            run.say(f"  {x['entry']} {x['copy']:<5s} {x['drug'][:28]:<28s} "
                    f"rmsd {'near-native' if near else 'WRONG      '}   "
                    f"physically {'valid' if x['pb_valid'] else 'INVALID'}")
        blind = [x for x in tops
                 if x["rmsd_within_threshold"] is not True and x["pb_valid"]]
        run.say("")
        if blind:
            run.say(f"{len(blind)} top-ranked pose(s) are wrong by RMSD and "
                    "physically valid. A plausibility\nfilter would NOT have "
                    "caught them: the screen's ranking is as blind as the\n"
                    "RMSD table says, and PoseBusters does not rescue it.")
        else:
            run.say("Every top-ranked pose that is wrong by RMSD is also "
                    "physically invalid, so a\nplausibility filter flags it "
                    "without needing to know the answer.")
        run.say(f"\nwritten  {out}")


if __name__ == "__main__":
    main()
