"""The stage 01 pose rule, in one place.

Two stages ask the same question of a pose and must ask it identically. Step 8
asks it of the docked poses, and step 11 asks it of the Boltz-2 co-folded
complexes, where the point of asking is that the two tracks can be compared
only if the rule is the same rule. A rule copied into two scripts is a rule
that will eventually differ in one of them, which is why
``tfm.plausibility`` exists and why this module does too.

The rule itself was fixed in stage 01, before anything was docked, and is
stated in ``pipeline/01_receptors/README.md``:

    allosteric-A   contacts Arg119 of chain A,
                   OR contacts BOTH Trp124 and Trp267 of chain A
    allosteric-B   likewise for chain B
    catalytic      contacts residue 132 of either chain
    other          none of the above
    allosteric AND catalytic  ->  FLAGGED, never silently assigned

Residue numbers come from ``config/receptors.yaml``, not from this file, and
the contact cutoff with them.
"""

from __future__ import annotations

import numpy as np


def classify(lig: np.ndarray, rxyz: np.ndarray, who: list, cut: float,
             anchors: dict, excluded_residue: int = 132) -> dict:
    """Apply the stage 01 pose rule to one pose, including G2 dual-allosteric tie-break."""
    arg = int(anchors["arginine"])
    trps = [int(t) for t in anchors["tryptophans"]]
    ex = int(excluded_residue)
    # The FULL receptor-atom x ligand-atom matrix, kept rather than reduced
    # straight away, because the rule needs it twice: once per receptor atom
    # (which residues does this pose touch) and once per LIGAND atom (how much
    # of the molecule is actually against residue 132).
    #
    # Why the second question is asked at all: the rule is a yes/no on one
    # cutoff, and stage 01 measured its margin as thin, the nearest deposited
    # ligand sitting 5.82 A from residue 132 against a 4.5 A cutoff. A flag
    # raised by one atom at 4.4 A and a flag raised by six atoms at 3.1 A are
    # not the same finding, and reporting only the verdict hides which one a
    # pose is. The depth is measured and reported; it does NOT change the
    # classification, because any threshold on it would be chosen after
    # seeing these numbers.
    d2full = ((rxyz[:, None, :] - lig[None, :, :]) ** 2).sum(-1)
    d2 = d2full.min(axis=1)
    near = d2 <= cut * cut
    contacts = {who[i] for i in np.nonzero(near)[0]}
    res = {(c, r) for c, r in contacts}

    def depth(pick) -> tuple[int, float]:
        """Ligand atoms within the cutoff of a residue set, and how close."""
        idx = [i for i, (c, r) in enumerate(who) if pick(c, r)]
        if not idx:
            return 0, float("nan")
        sub = d2full[idx]
        return (int((sub <= cut * cut).any(axis=0).sum()),
                round(float(np.sqrt(sub.min())), 2))

    n132, d132 = depth(lambda _c, r: r == ex)
    nanc, danc = depth(lambda _c, r: r in (arg, *trps))

    labels = []
    for ch in ("A", "B"):
        if (ch, arg) in res or all((ch, t) in res for t in trps):
            labels.append(f"allosteric-{ch}")

    # G2 dual-allosteric tie-break (§3.3.2): when a pose qualifies in both
    # subunits, assign to the subunit whose Arg119 is nearer; if neither Arg119
    # is within the cutoff, assign by nearest pocket centroid (computed over
    # that subunit's pocket-lining residues) and flag as axis-straddling (the
    # ivosidenib binding mode).
    dual_allosteric = len(labels) == 2
    axis_straddling = False
    assigned_subunit = labels[0].split("-")[1] if len(labels) == 1 else ""
    if dual_allosteric:
        _, da_arg = depth(lambda c, r: c == "A" and r == arg)
        _, db_arg = depth(lambda c, r: c == "B" and r == arg)
        if da_arg <= cut or db_arg <= cut:
            assigned_subunit = "A" if da_arg <= db_arg else "B"
        else:
            axis_straddling = True
            lig_centroid = lig.mean(axis=0)
            pocket_res = {arg, *trps, *(int(x) for x in anchors.get("cross_subunit", []))}
            idx_a = [i for i, (c, r) in enumerate(who) if c == "A" and r in pocket_res]
            idx_b = [i for i, (c, r) in enumerate(who) if c == "B" and r in pocket_res]
            if idx_a and idx_b:
                cent_a = rxyz[idx_a].mean(axis=0)
                cent_b = rxyz[idx_b].mean(axis=0)
                da_cent = float(np.linalg.norm(lig_centroid - cent_a))
                db_cent = float(np.linalg.norm(lig_centroid - cent_b))
                assigned_subunit = "A" if da_cent <= db_cent else "B"
            else:
                _, da_anc = depth(lambda c, r: c == "A" and r in (arg, *trps))
                _, db_anc = depth(lambda c, r: c == "B" and r in (arg, *trps))
                assigned_subunit = "A" if da_anc <= db_anc else "B"

    catalytic = ("A", ex) in res or ("B", ex) in res
    allosteric = bool(labels)
    if catalytic:
        labels.append("catalytic")
    if not labels:
        labels = ["other"]
    return {
        "labels": labels,
        "allosteric": allosteric,
        "catalytic": catalytic,
        "flagged": allosteric and catalytic,
        "dualAllosteric": dual_allosteric,
        "axisStraddling": axis_straddling,
        "assignedSubunit": assigned_subunit,
        "verdict": ("flagged" if (allosteric and catalytic)
                    else "allosteric" if allosteric
                    else "catalytic" if catalytic else "other"),
        "contactResidues": len(res),
        "anchors": sorted(f"{c}{r}" for c, r in res
                          if r in (arg, *trps, ex)),
        # How substantial each half of the verdict is. Reported, never used
        # to classify.
        "ligandAtoms": int(lig.shape[0]),
        "atomsNear132": n132,
        "minDist132": d132,
        "atomsNearAnchors": nanc,
        "minDistAnchors": danc,
    }


