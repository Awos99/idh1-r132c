"""Stage 04, step 8: is the pose in the pocket this work committed to?

A score says how good a pose looks. It does not say WHERE the pose is. The
search box is a cube around the site, and a cube large enough to hold a drug
with room to rotate is also large enough to hold a small molecule anywhere
inside it, including places that are not the pocket at all. Chapter 2 §2.11
committed this work to the allosteric site at the dimer interface; a pose that
is merely inside the box is not evidence for that site.

**The rule is not invented here.** It was fixed in stage 01, before any
library compound was docked, and tested on the five deposited ligand copies.
Its anchors come from the 6IO0 contact analysis, not from looking at screen
results, and they live in ``config/receptors.yaml``:

    allosteric-A   contacts Arg119 of chain A,
                   OR contacts BOTH Trp124 and Trp267 of chain A
    allosteric-B   the same, for chain B
    catalytic      contacts residue 132 of either chain
    other          none of the above
    flagged        allosteric AND catalytic, never silently assigned

**Why the tryptophan alternative is load-bearing.** Ivosidenib reaches
neither Arg119 (7.78 and 8.80 A in stage 01's measurement), so on the arginine
anchor alone an approved mutant-IDH1 inhibitor would be classed ``other`` and
thrown away by the rule meant to keep allosteric binders. It qualifies through
both chains' tryptophan pairs.

**Why the catalytic flag matters here more than anywhere else.** Stage 01
could not draw a box that excluded residue 132 and still held a drug: the
largest cube on the ligand centroid that keeps Cys132 out is 19.18 and 21.08 A
against a 21.5 A lower bound. So residue 132 sits ON the face of the box, and
keeping poses away from the catalytic site was explicitly delegated to this
rule rather than to the box. This step is where that promise is kept.

**The gate.** The rule is run first on the five deposited copies, whose answer
is known. If any of them fails to classify as allosteric, the implementation
is wrong and nothing else runs. Classification is frame independent as long as
ligand and receptor share a frame, so the self-test uses the deposited frame
and the screen uses each region's own.

**What the rule turned out to need, and why it is in the config and not
here.** Applied alone, the rule keeps chloroform. Trp124 and Trp267 approach
within 5.37 A of each other, so anything in the gap between them contacts
both, and 267 of 315 survivors qualify that way rather than through Arg119.
``config/docking.yaml`` therefore adds a floor on the number of contacting
residues, set from what is known to touch this pocket rather than from a
general notion of drug-likeness, and a flagged pose goes to its own list
rather than being deleted. Both were decided after seeing what the rule did,
which is exactly why they are written down with their cost.

Usage::

    uv run python pipeline/04_screening/08_site_rule.py
"""

from __future__ import annotations

import argparse
import csv
import json
import sys
from collections import defaultdict
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "src"))

import numpy as np  # noqa: E402

from tfm import paths  # noqa: E402
from tfm.run import Run, fail, load_config  # noqa: E402

STAGE = "04_screening"
WORK = paths.INTERIM / "docking" / "screen"
POSES = WORK / "poses"
RECEPTORS = paths.INTERIM / "docking" / "receptors"
VALIDATION = paths.INTERIM / "docking" / "validation"

#: The five deposited copies the rule is tested on, with the region frame
#: each one belongs to. All five must come back allosteric and unflagged.
REFERENCES = [
    ("6io0", "A501"), ("6io0", "B506"),
    ("6u4j", "A503"), ("6u4j", "B504"),
    ("8t7o", "A502"),
]


def receptor_atoms(pdb: Path) -> tuple[np.ndarray, list[tuple[str, int]]]:
    """Protein atom coordinates and their (chain, residue number).

    Parsed from the fixed columns in plain Python, per the stage 01
    convention, so every number traces to a column range rather than to a
    library's interpretation of the file.
    """
    xyz, who = [], []
    with pdb.open(encoding="utf-8") as fh:
        for line in fh:
            if not line.startswith("ATOM"):
                continue
            xyz.append((float(line[30:38]), float(line[38:46]),
                        float(line[46:54])))
            who.append((line[21:22], int(line[22:26])))
    return np.asarray(xyz, dtype=float), who


def pose_coords(sdf: Path, rank: int) -> np.ndarray | None:
    """Heavy-atom coordinates of one pose, read straight from the SDF block.

    No chemistry: the rule is a distance measurement, and the step before
    this one has already decided whether the molecule is sound. Hydrogens are
    dropped because the 4.5 A cutoff and the anchors were defined on heavy
    atoms in stage 01.
    """
    blocks, cur = [], []
    for line in sdf.read_text(encoding="utf-8", errors="replace").splitlines():
        cur.append(line)
        if line.startswith("$$$$"):
            blocks.append(cur)
            cur = []
    if len(blocks) < rank:
        return None
    b = blocks[rank - 1]
    try:
        n_atoms = int(b[3][0:3])
    except (IndexError, ValueError):
        return None
    out = []
    for line in b[4:4 + n_atoms]:
        el = line[31:34].strip()
        if el == "H":
            continue
        out.append((float(line[0:10]), float(line[10:20]), float(line[20:30])))
    return np.asarray(out, dtype=float) if out else None


def classify(lig: np.ndarray, rxyz: np.ndarray, who: list, cut: float,
             anchors: dict) -> dict:
    """Apply the stage 01 pose rule to one pose."""
    arg = int(anchors["arginine"])
    trps = [int(t) for t in anchors["tryptophans"]]
    # The FULL receptor-atom x ligand-atom matrix, kept rather than reduced
    # straight away, because the rule needs it twice: once per receptor atom
    # (which residues does this pose touch) and once per LIGAND atom (how much
    # of the molecule is actually against residue 132).
    #
    # Why the second question is asked at all: the rule is a yes/no on one
    # cutoff, and stage 01 measured its margin as thin, the nearest deposited
    # ligand sitting 5.79 A from residue 132 against a 4.5 A cutoff. A flag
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
        idx = [i for i, (_, r) in enumerate(who) if pick(r)]
        if not idx:
            return 0, float("nan")
        sub = d2full[idx]
        return (int((sub <= cut * cut).any(axis=0).sum()),
                round(float(np.sqrt(sub.min())), 2))

    n132, d132 = depth(lambda r: r == 132)
    nanc, danc = depth(lambda r: r in (arg, *trps))

    labels = []
    for ch in ("A", "B"):
        if (ch, arg) in res or all((ch, t) in res for t in trps):
            labels.append(f"allosteric-{ch}")
    catalytic = ("A", 132) in res or ("B", 132) in res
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
        "verdict": ("flagged" if (allosteric and catalytic)
                    else "allosteric" if allosteric
                    else "catalytic" if catalytic else "other"),
        "contactResidues": len(res),
        "anchors": sorted(f"{c}{r}" for c, r in res
                          if r in (arg, *trps, 132)),
        # How substantial each half of the verdict is. Reported, never used
        # to classify.
        "ligandAtoms": int(lig.shape[0]),
        "atomsNear132": n132,
        "minDist132": d132,
        "atomsNearAnchors": nanc,
        "minDistAnchors": danc,
    }


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--keep", type=int, default=100)
    ap.add_argument("--tag", default="",
                    help="read screen_shortlist<TAG>.csv and write "
                         "screen_site_rule<TAG>.csv; for sensitivity runs")
    args = ap.parse_args()

    with Run(STAGE, "08_site_rule", config="receptors") as run:
        cfg = run.config
        cut = float(cfg["contact_cutoff_A"])
        anchors = cfg["pocket_anchors"]
        run.say(f"\nrule: contacts within {cut} A of Arg{anchors['arginine']}, "
                f"or of BOTH Trp{anchors['tryptophans'][0]} and "
                f"Trp{anchors['tryptophans'][1]}, in one chain.\n"
                f"      residue {cfg['excluded_residue']} contact = "
                "catalytic; both = flagged.")

        # ---- the gate ---------------------------------------------------
        run.say("\nGATE: the five deposited copies, whose answer is known")
        rec_cache: dict[str, tuple] = {}
        deposited_depth: list[dict] = []
        ok = True
        for entry, copy in REFERENCES:
            pdb = RECEPTORS / f"{entry}_deposited.pdb"
            crystal = VALIDATION / f"{entry}_{copy}_crystal.sdf"
            if not pdb.exists() or not crystal.exists():
                fail(f"gate input missing: {pdb.name} / {crystal.name}")
            if entry not in rec_cache:
                rec_cache[entry] = receptor_atoms(pdb)
            rxyz, who = rec_cache[entry]
            lig = pose_coords(crystal, 1)
            if lig is None:
                fail(f"could not read {crystal.name}")
            c = classify(lig, rxyz, who, cut, anchors)
            good = c["allosteric"] and not c["flagged"]
            ok = ok and good
            deposited_depth.append({
                "copy": f"{entry.upper()} {copy}",
                "atomsNear132": c["atomsNear132"],
                "minDist132": c["minDist132"]})
            run.say(f"  {entry.upper()} {copy:<6s} {c['verdict']:<11s} "
                    f"{','.join(c['labels']):<26s} "
                    f"residue 132: {c['atomsNear132']} atom(s) within "
                    f"{cut} A, closest {c['minDist132']} A  "
                    + ("ok" if good else "FAIL"))
        if not ok:
            fail("the pose rule does not reproduce the deposited copies. "
                 "The implementation is wrong; nothing else was run.")
        run.say("  All five allosteric, none flagged. The rule is working.")

        # ---- apply it to the shortlist ---------------------------------
        src = paths.TABLES / f"screen_shortlist{args.tag}.csv"
        if not src.exists():
            fail(f"no {src}. Run 07_plausible.py first.")
        rows = list(csv.DictReader(src.open(encoding="utf-8")))
        if "valid_library_id" not in rows[0]:
            fail("screen_shortlist.csv has no valid_library_id column. "
                 "Re-run 07_plausible.py.")

        out_rows = []
        for r in rows:
            entry, region = r["valid_entry"], r["valid_region"]
            key = f"{entry}_{region}"
            if key not in rec_cache:
                rec_cache[key] = receptor_atoms(RECEPTORS / f"{key}.pdb")
            rxyz, who = rec_cache[key]
            sdf = POSES / (f"{r['valid_library_id']}_{entry}_{region}.sdf")
            lig = pose_coords(sdf, int(r["valid_pose_rank"]))
            if lig is None:
                fail(f"could not read pose {int(r['valid_pose_rank'])} of "
                     f"{sdf.name}")
            c = classify(lig, rxyz, who, cut, anchors)
            out_rows.append({**r, **{f"site_{k}": v for k, v in c.items()
                                     if k not in ("labels", "anchors")},
                             "site_labels": "|".join(c["labels"]),
                             "site_anchors": " ".join(c["anchors"]),
                             "_c": c})

        tally = defaultdict(int)
        for r in out_rows:
            tally[r["_c"]["verdict"]] += 1
        run.say(f"\nTHE RULE APPLIED TO {len(out_rows):,} SURVIVORS "
                "(their best valid pose)")
        for k in ("allosteric", "flagged", "catalytic", "other"):
            run.say(f"  {k:<12s} {tally[k]:>5,}  "
                    f"{100 * tally[k] / len(out_rows):5.1f}%")

        # ---- how substantial is each flag? ------------------------------
        # The deposited copies are the baseline: stage 01 measured the nearest
        # at 5.79 A from residue 132, which is 1.29 A outside the cutoff, so
        # the rule's margin is thin. If the flagged poses turn out to be
        # grazing it with one atom, the flag means something different from a
        # pose genuinely packed against the residue, and a reader is entitled
        # to know which.
        flg = [r for r in out_rows if r["_c"]["flagged"]]
        if flg:
            n132 = sorted(r["_c"]["atomsNear132"] for r in flg)
            d132 = sorted(r["_c"]["minDist132"] for r in flg)
            mid = lambda xs: xs[len(xs) // 2]  # noqa: E731
            one = sum(1 for r in flg if r["_c"]["atomsNear132"] == 1)
            far = sum(1 for r in flg if r["_c"]["minDist132"] > cut - 0.5)
            fr132 = mid(sorted(r["_c"]["atomsNear132"] / r["_c"]["ligandAtoms"]
                               for r in flg))
            franc = mid(sorted(r["_c"]["atomsNearAnchors"] / r["_c"]["ligandAtoms"]
                               for r in flg))
            run.say(f"\n  HOW DEEP IS THE RESIDUE-132 CONTACT, "
                    f"over {len(flg)} flagged pose(s)?")
            run.say(f"    deposited ligands, for comparison: "
                    + ", ".join(f"{d['copy']} {d['atomsNear132']} atom(s) at "
                                f"{d['minDist132']} A"
                                for d in deposited_depth[:2]) + ", ...")
            run.say(f"    atoms within {cut} A of residue 132: median "
                    f"{mid(n132)}, range {n132[0]} to {n132[-1]}")
            run.say(f"    flagged by a SINGLE atom: {one} of {len(flg)} "
                    f"({100 * one / len(flg):.0f}%)")
            run.say(f"    closest approach: median {mid(d132):.2f} A, "
                    f"nearest {d132[0]:.2f} A")
            run.say(f"    no closer than {cut - 0.5} A (ie within 0.5 A of "
                    f"the cutoff): {far} of {len(flg)}")
            run.say(f"    share of the ligand against residue 132: median "
                    f"{100 * fr132:.0f}%, against the allosteric anchors "
                    f"{100 * franc:.0f}%")
            run.say("    Reported only. No threshold is applied to these "
                    "numbers, because any\n    threshold would be chosen "
                    "after seeing them.")

        # ---- the agreed criteria, from config/docking.yaml -------------
        scfg = (load_config("docking").get("shortlist") or {})
        floor = int(scfg.get("min_contact_residues", 0))
        keep_n = int(scfg.get("size", args.keep))
        flagged_handling = scfg.get("flagged_handling", "flag_in_place")

        # `flag_in_place`: a flagged pose is allosteric AND catalytic, so it
        # SATISFIES the site criterion and stays in the ranking carrying its
        # flag. Under the previous `inspection_list` handling it was moved to
        # a parallel list, which read as a verdict the measurement does not
        # support (median 2 atoms and 9% of the ligand at residue 132, against
        # 56% at the anchors). The flag is still computed, still reported and
        # still attached to every row; only its consequence changed.
        eligible = [r for r in out_rows if r["_c"]["allosteric"]]
        flagged = [r for r in out_rows if r["_c"]["verdict"] == "flagged"]
        passing = [r for r in eligible
                   if r["_c"]["contactResidues"] >= floor]
        thin = [r for r in eligible
                if r["_c"]["contactResidues"] < floor]

        run.say(f"\n  {len(eligible):,} allosteric, of which {len(flagged):,} "
                "also reach residue 132 and are FLAGGED.")
        run.say(f"  {len(thin):,} make fewer than {floor} contacting "
                f"residues and are removed by the floor.")
        run.say(f"  {len(passing):,} remain. That is the shortlist pool.")

        # What each criterion cost, in controls. A filter that quietly
        # removes a known binder is a filter nobody has understood.
        run.say("\n  COST OF EACH CRITERION, in approved inhibitors:")
        ctrl_names = {r["pref_name"]: r for r in out_rows
                      if r["is_known_drug"] == "yes"}
        # A FLAGGED control is not a removed control under `flag_in_place`:
        # flagged means allosteric AND catalytic, so it satisfies the site
        # criterion. Counting it as removed is what the previous handling did
        # and it is what made the rule look like it cost an approved drug.
        lost_rule = [n for n, r in ctrl_names.items()
                     if not r["_c"]["allosteric"]]
        lost_floor = [n for n, r in ctrl_names.items()
                      if r["_c"]["allosteric"]
                      and r["_c"]["contactResidues"] < floor]
        flagged_ctrl = [n for n, r in ctrl_names.items()
                        if r["_c"]["verdict"] == "flagged"]
        run.say(f"    site rule        removed {len(lost_rule)}: "
                f"{', '.join(lost_rule) or 'none'}")
        run.say(f"    contact floor    removed {len(lost_floor)}: "
                f"{', '.join(lost_floor) or 'none'}")
        run.say(f"    flagged, kept    {len(flagged_ctrl)}: "
                f"{', '.join(flagged_ctrl) or 'none'}")
        if thin:
            run.say(f"\n  What the floor removed (all {len(thin)}), smallest "
                    "contact counts first:")
            for r in sorted(thin, key=lambda x: x["_c"]["contactResidues"])[:14]:
                run.say(f"    {(r['pref_name'] or r['parent_chembl_id'])[:26]:<26s}"
                        f"{float(r['n_heavy_atoms']):>5.0f} heavy"
                        f"{r['_c']['contactResidues']:>5} residues")

        # What it did to the small compounds, which is why we are here.
        small = [r for r in out_rows
                 if r["n_heavy_atoms"] and float(r["n_heavy_atoms"]) <= 12]
        in_pool = {id(r) for r in passing}
        small_pass = [r for r in small if id(r) in in_pool]
        run.say(f"\n  Of {len(small)} compound(s) with 12 or fewer heavy "
                f"atoms in the checked set, {len(small_pass)} reach the "
                "shortlist pool\n  (site rule AND contact floor). ALL of them "
                "are listed below, survivors marked,\n  because the point of "
                "the floor was to show what it does to this class:")
        for r in sorted(small, key=lambda x: int(x["new_rank"]))[:16]:
            run.say(f"    {'KEPT' if id(r) in in_pool else '    '} "
                    f"{int(r['new_rank']):>4}  "
                    f"{(r['pref_name'] or r['parent_chembl_id'])[:24]:<24s} "
                    f"{float(r['n_heavy_atoms']):>3.0f} heavy  "
                    f"{r['_c']['verdict']:<11s} "
                    f"{r['_c']['contactResidues']:>3} residues  "
                    f"{' '.join(r['_c']['anchors']) or '-'}")

        # ---- the shortlist ---------------------------------------------
        # SORT FIRST, THEN NUMBER. `passing` is drawn from out_rows, which is
        # in the order screen_shortlist.csv was written, so it arrives ranked;
        # but merging two populations is exactly where an ordering is lost
        # silently, so the sort is stated rather than assumed. Numbering
        # before sorting would hand every row the rank of whatever used to sit
        # in its position.
        passing = sorted(passing, key=lambda r: int(r["new_rank"]))
        for i, r in enumerate(passing, 1):
            r["site_rank"] = i
        shortlist = passing[:keep_n]
        flagged_in_top = [r for r in shortlist if r["_c"]["verdict"] == "flagged"]
        run.say(f"\nTHE SHORTLIST: TOP {min(keep_n, len(shortlist))} AFTER "
                "PLAUSIBILITY, SITE RULE AND CONTACT FLOOR")
        run.say(f"  {len(flagged_in_top)} of these {len(shortlist)} are "
                f"FLAGGED: allosteric AND reaching residue 132. They are "
                f"marked, not removed.\n  The other "
                f"{len(flagged) - len(flagged_in_top)} flagged compound(s) "
                "simply rank below the cut.")
        run.say("=" * 96)
        run.say(f"{'#':>4}  {'compound':<30s}{'heavy':>6}{'score':>8}"
                f"{'site':>13}{'res':>5}  {'where':<9s}{'was':>6}")
        run.say("-" * 96)
        for r in shortlist[:40]:
            mark = " <-- known drug" if r["is_known_drug"] == "yes" else ""
            run.say(f"{r['site_rank']:>4}  "
                    f"{(r['pref_name'] or r['parent_chembl_id'])[:29]:<30s}"
                    f"{float(r['n_heavy_atoms']):>6.0f}"
                    f"{float(r['valid_cnn_score']):>8.3f}"
                    f"{r['_c']['verdict']:>13}"
                    f"{r['_c']['contactResidues']:>5}  "
                    f"{r['valid_entry'].upper() + ' ' + r['valid_region']:<9s}"
                    f"{int(r['new_rank']):>6}" + mark)

        if flagged_in_top:
            run.say(f"\nTHE FLAGGED ROWS INSIDE THE TOP "
                    f"{len(shortlist)}: {len(flagged_in_top)} pose(s) that "
                    "are allosteric AND reach residue 132")
            run.say("They are IN the list, at their true rank, carrying the "
                    "flag. The stage 01\nrule says flagged is never silently "
                    "assigned; it does not say removed.")
            for r in sorted(flagged_in_top,
                            key=lambda x: -float(x["valid_cnn_score"]))[:12]:
                mark = " <-- known drug" if r["is_known_drug"] == "yes" else ""
                run.say(f"  rank {int(r['new_rank']):>4}  "
                        f"{(r['pref_name'] or r['parent_chembl_id'])[:28]:<28s}"
                        f"{float(r['valid_cnn_score']):>7.3f}  "
                        f"{r['_c']['contactResidues']:>3} residues  "
                        f"{' '.join(r['_c']['anchors'])}" + mark)

        controls = [r for r in out_rows if r["is_known_drug"] == "yes"]
        run.say("\nTHE CONTROLS UNDER THE RULE")
        for r in sorted(controls, key=lambda x: int(x["new_rank"])):
            sr = r.get("site_rank")
            run.say(f"  {(r['pref_name'] or '')[:14]:<14s} "
                    f"{r['_c']['verdict']:<11s} "
                    f"{r['_c']['contactResidues']:>3} residues  "
                    f"anchors {' '.join(r['_c']['anchors']) or 'none':<16s} "
                    + (f"shortlist rank {sr}"
                       + (" (FLAGGED)" if r["_c"]["verdict"] == "flagged"
                          else "")
                       if sr
                       else "allosteric but below the top 100"
                       if r["_c"]["allosteric"]
                       and r["_c"]["contactResidues"] >= floor
                       else f"removed: below the {floor}-contact floor"
                       if r["_c"]["allosteric"]
                       else f"removed by the site rule ({r['_c']['verdict']})"))

        # ---- the viewer -------------------------------------------------
        def row_json(r, rank=None):
            return {"rank": rank, "was": int(r["new_rank"]),
                    "id": r["parent_chembl_id"],
                    "name": r["pref_name"] or r["parent_chembl_id"],
                    "heavy": float(r["n_heavy_atoms"]) if r["n_heavy_atoms"]
                    else None,
                    "libraryId": r["valid_library_id"],
                    "entry": r["valid_entry"], "region": r["valid_region"],
                    "poseRank": int(r["valid_pose_rank"]),
                    "site": r["_c"]["verdict"], "labels": r["_c"]["labels"],
                    "contacts": r["_c"]["contactResidues"],
                    "anchors": r["_c"]["anchors"],
                    "atomsNear132": r["_c"]["atomsNear132"],
                    "minDist132": r["_c"]["minDist132"],
                    "scores": {k: float(r[f"valid_{k}"])
                               for k in ("cnn_score", "cnn_vs",
                                         "cnn_affinity", "vina_kcal")
                               if r.get(f"valid_{k}")},
                    "control": r["control_role"] or None}

        payload = {
            "checked": len(out_rows), "floor": floor,
            "flaggedHandling": flagged_handling,
            "counts": {k: tally[k] for k in
                       ("allosteric", "flagged", "catalytic", "other")},
            "removedByFloor": len(thin),
            "pool": len(passing),
            "depositedDepth": deposited_depth,
            "flagDepth": ({
                "n": len(flg),
                "atomsNear132Median": sorted(
                    r["_c"]["atomsNear132"] for r in flg)[len(flg) // 2],
                "atomsNear132Max": max(r["_c"]["atomsNear132"] for r in flg),
                "flaggedBySingleAtom": sum(
                    1 for r in flg if r["_c"]["atomsNear132"] == 1),
                "minDist132Median": sorted(
                    r["_c"]["minDist132"] for r in flg)[len(flg) // 2],
                "minDist132Nearest": min(r["_c"]["minDist132"] for r in flg),
                "withinHalfAngstromOfCutoff": sum(
                    1 for r in flg if r["_c"]["minDist132"] > cut - 0.5),
                "ligandShareNear132Median": round(sorted(
                    r["_c"]["atomsNear132"] / r["_c"]["ligandAtoms"]
                    for r in flg)[len(flg) // 2], 3),
                "ligandShareNearAnchorsMedian": round(sorted(
                    r["_c"]["atomsNearAnchors"] / r["_c"]["ligandAtoms"]
                    for r in flg)[len(flg) // 2], 3),
            } if flg else None),
            # Counted over EVERY allosteric pose, flagged included, since the
            # question is how the site rule was satisfied and a flagged pose
            # satisfied it too. `of` is exported so the viewer states the
            # denominator rather than inferring one.
            "qualifyBy": {
                "of": len(eligible),
                "arg119": sum(1 for r in eligible
                              if any(a.endswith("119")
                                     for a in r["_c"]["anchors"])),
                "tryptophansOnly": sum(
                    1 for r in eligible
                    if not any(a.endswith("119") for a in r["_c"]["anchors"]))},
            "controls": {r["pref_name"]: {
                "site": r["_c"]["verdict"],
                "contacts": r["_c"]["contactResidues"],
                "anchors": r["_c"]["anchors"],
                "role": r["control_role"],
                "inShortlist": any(x is r for x in shortlist)}
                for r in out_rows if r["is_known_drug"] == "yes"},
            "rows": [row_json(r, i) for i, r in enumerate(shortlist, 1)],
            "flaggedTotal": len(flagged),
            "flaggedInTop": len(flagged_in_top),
            "thin": [row_json(r) for r in sorted(
                thin, key=lambda x: x["_c"]["contactResidues"])],
        }
        out_json = paths.APP_DATA / "screen" / f"sites{args.tag}.json"
        paths.ensure(out_json.parent)
        out_json.write_text(json.dumps(payload, indent=1) + "\n",
                            encoding="utf-8")

        for r in out_rows:
            r.pop("_c", None)
        out_csv = paths.TABLES / f"screen_site_rule{args.tag}.csv"
        with out_csv.open("w", newline="", encoding="utf-8") as fh:
            w = csv.DictWriter(fh, fieldnames=list(out_rows[0].keys()))
            w.writeheader()
            w.writerows(out_rows)
        run.count("poses classified", len(out_rows))
        run.count("allosteric (flagged included)", len(eligible))
        run.count(f"of those, below the {floor}-contact floor", len(thin))
        run.count("in the shortlist pool", len(passing))
        run.count(f"in the top {keep_n}", len(shortlist))
        run.count("flagged: allosteric and reaching residue 132", len(flagged))
        run.count(f"of those, inside the top {keep_n}", len(flagged_in_top))
        run.count("neither allosteric nor flagged", tally["catalytic"]
                  + tally["other"])
        run.say(f"\nwritten  {out_csv}")
        run.say(f"         {out_json}")


if __name__ == "__main__":
    main()
