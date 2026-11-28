"""Which PoseBusters checks mean what, in one place.

Stage 03 asks whether the poses it can measure against a crystal structure are
physically sound. Stage 04 asks the same of poses that have no crystal
structure at all. They must group the checks identically or the two tables
cannot be compared, and a grouping copied into two scripts is a grouping that
will eventually differ in one of them.

**The split that matters.** ``chemistry``, ``geometry`` and ``protein`` need
the pose and the receptor and nothing else, so a library compound can be
judged on them. ``identity`` compares the docked molecule with a deposited
one, and RMSD measures the distance to it; both need the answer, so neither is
available in the screen. Only the first three enter the verdict.
"""

from __future__ import annotations

#: Checks grouped the way both tables report them, using PoseBusters' own
#: column names.
GROUPS: dict[str, list[str]] = {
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
                "volume_overlap_with_waters",
                "volume_overlap_with_inorganic_cofactors"],
}

#: Needs the deposited ligand. Reported where it exists, never in the verdict.
IDENTITY = ["molecular_formula", "molecular_bonds",
            "double_bond_stereochemistry", "tetrahedral_chirality"]

#: The groups a library compound can be judged on.
SCREENABLE = ("chemistry", "geometry", "protein")


def group_result(res: dict) -> dict[str, bool | None]:
    """Collapse one PoseBusters row into its groups.

    A group is ``None`` when none of its checks produced a value, which is
    different from failing: a check that could not run must not be counted as
    a pass, and must not be counted as a failure either.
    """
    import math
    out: dict[str, bool | None] = {}
    for name, keys in {**GROUPS, "identity": IDENTITY}.items():
        got = []
        for k in keys:
            if k not in res:
                continue
            v = res[k]
            if v is None or (isinstance(v, float) and math.isnan(v)):
                continue
            got.append(bool(v))
        out[name] = all(got) if got else None
    return out


def failed_checks(res: dict) -> list[str]:
    """Every screenable check this pose failed, named, for the report."""
    import math
    bad = []
    for g in SCREENABLE:
        for k in GROUPS[g]:
            if k not in res:
                continue
            v = res[k]
            if v is None or (isinstance(v, float) and math.isnan(v)):
                continue
            if not bool(v):
                bad.append(k)
    return bad


def verdict(res: dict) -> bool:
    """The headline: at least one screenable group produced a value and all passed."""
    g = group_result(res)
    vals = [g[k] for k in SCREENABLE if g.get(k) is not None]
    return bool(vals) and all(vals)
