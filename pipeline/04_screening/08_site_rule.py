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

No size filter is applied, by decision: whether small compounds survive the
site rule is a result, not something to assume.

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
    # Squared distances, so no square roots are taken for a threshold test.
    d2 = ((rxyz[:, None, :] - lig[None, :, :]) ** 2).sum(-1).min(axis=1)
    near = d2 <= cut * cut
    contacts = {who[i] for i in np.nonzero(near)[0]}
    res = {(c, r) for c, r in contacts}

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
    }


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--keep", type=int, default=100)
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
            run.say(f"  {entry.upper()} {copy:<6s} {c['verdict']:<11s} "
                    f"{','.join(c['labels']):<26s} "
                    f"anchors: {' '.join(c['anchors']) or 'none'}  "
                    + ("ok" if good else "FAIL"))
        if not ok:
            fail("the pose rule does not reproduce the deposited copies. "
                 "The implementation is wrong; nothing else was run.")
        run.say("  All five allosteric, none flagged. The rule is working.")

        # ---- apply it to the shortlist ---------------------------------
        src = paths.TABLES / "screen_shortlist.csv"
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

        passing = [r for r in out_rows if r["_c"]["verdict"] == "allosteric"]
        run.say(f"\n  {len(passing):,} pose(s) are allosteric and not flagged. "
                f"That is the shortlist pool.")

        # What it did to the small compounds, which is why we are here.
        small = [r for r in out_rows
                 if r["n_heavy_atoms"] and float(r["n_heavy_atoms"]) <= 12]
        small_pass = [r for r in small if r["_c"]["verdict"] == "allosteric"]
        run.say(f"\n  Of {len(small)} compound(s) with 12 or fewer heavy "
                f"atoms in the checked set, {len(small_pass)} pass:")
        for r in sorted(small, key=lambda x: int(x["new_rank"]))[:16]:
            run.say(f"    {int(r['new_rank']):>4}  "
                    f"{(r['pref_name'] or r['parent_chembl_id'])[:24]:<24s} "
                    f"{float(r['n_heavy_atoms']):>3.0f} heavy  "
                    f"{r['_c']['verdict']:<11s} "
                    f"{r['_c']['contactResidues']:>3} residues  "
                    f"{' '.join(r['_c']['anchors']) or '-'}")

        # ---- the shortlist ---------------------------------------------
        for i, r in enumerate(passing, 1):
            r["site_rank"] = i
        shortlist = passing[:args.keep]
        run.say(f"\nTOP {min(args.keep, len(shortlist))} AFTER THE SITE RULE")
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

        controls = [r for r in out_rows if r["is_known_drug"] == "yes"]
        run.say("\nTHE CONTROLS UNDER THE RULE")
        for r in sorted(controls, key=lambda x: int(x["new_rank"])):
            sr = r.get("site_rank")
            run.say(f"  {(r['pref_name'] or '')[:14]:<14s} "
                    f"{r['_c']['verdict']:<11s} "
                    f"{r['_c']['contactResidues']:>3} residues  "
                    f"anchors {' '.join(r['_c']['anchors']) or 'none':<16s} "
                    + (f"site rank {sr}" if sr else "REMOVED by the rule"))

        for r in out_rows:
            r.pop("_c", None)
        out_csv = paths.TABLES / "screen_site_rule.csv"
        with out_csv.open("w", newline="", encoding="utf-8") as fh:
            w = csv.DictWriter(fh, fieldnames=list(out_rows[0].keys()))
            w.writeheader()
            w.writerows(out_rows)
        run.count("poses classified", len(out_rows))
        run.count("allosteric and not flagged", len(passing))
        run.count("removed by the rule", len(out_rows) - len(passing))
        run.say(f"\nwritten  {out_csv}")


if __name__ == "__main__":
    main()
