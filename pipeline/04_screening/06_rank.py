"""Stage 04, step 6: one ranking over the whole screen.

The simplest honest thing that can be done with 15,190 runs: for each
substance take its best score anywhere in the screen, and sort. No pose
filter, no plausibility check, no size correction. Those come next, and each
will be judged by what it changes about this list.

**Why substance level and not record level.** A substance enters the library
as one record per protonation state and stereoisomer, so olutasidenib is two
rows and a compound with several ionisable groups can be more. Ranking
records would list the same drug repeatedly and let a substance with more
forms occupy more of the top. One row per substance, keeping the best form,
and the form that won is named.

**Why pooled across the three structures, and what that hides.** The user
asked for the overall ranking first, and it is the right place to start: it
is the list a reader expects and the baseline every refinement is measured
against. But step 5 measured that the three structures disagree, and the one
R132C structure is the one where the approved inhibitors do worst. So this
step reports, for every compound, which structure produced its best score and
how it did in the others. A compound whose score comes from one structure
only is a weaker claim than one that scores well in all three, and the table
says which it is rather than averaging the distinction away.

**Why CNN_VS leads.** Of the four scores, step 5 measured it to be the least
size-dependent (Spearman +0.03 to +0.25 against heavy atoms, against +0.78
to +0.84 for CNNaffinity), and it is gnina's own virtual-screening score, the
product of the pose score and the affinity. The honest caveat, recorded here
and in the viewer: its size-neutrality is a cancellation of two opposite
biases, not an absence of bias. All four scores are carried per compound so
that the ranking can be re-sorted rather than taken on trust.

Usage::

    uv run python pipeline/04_screening/06_rank.py
    uv run python pipeline/04_screening/06_rank.py --by cnn_score
"""

from __future__ import annotations

import argparse
import csv
import json
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "src"))

from tfm import paths  # noqa: E402
from tfm.run import Run, fail  # noqa: E402

STAGE = "04_screening"
SLUG = "screening"
WORK = paths.INTERIM / "docking" / "screen"

#: Direction of better, per score.
SCORES = {"consensus_cs_cv": +1, "cnn_vs": +1, "cnn_score": +1, "cnn_affinity": +1, "vina_kcal": -1}

#: The approved mutant-IDH1 inhibitors in the library, and what each one is
#: evidence for. Enasidenib is IDH2-selective: it is a near-negative, and
#: counting it as a positive control would flatter the method.
CONTROLS = {
    "IVOSIDENIB": {"target": "IDH1 R132", "role": "positive",
                   "own_structure": "8t7o"},
    "OLUTASIDENIB": {"target": "IDH1 R132", "role": "positive",
                     "own_structure": "6u4j"},
    "VORASIDENIB": {"target": "IDH1 and IDH2", "role": "positive",
                    "own_structure": None},
    "ENASIDENIB": {"target": "IDH2", "role": "near-negative",
                   "own_structure": None},
}


def update_manifest(entry: dict) -> Path:
    """Register this stage in the viewer's manifest, leaving others alone."""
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
    p.write_text(json.dumps({"stages": stages}, indent=2) + "\n",
                 encoding="utf-8")
    return p


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__)
    # The default is read from config/docking.yaml, not written here. The
    # choice of score is a methods decision with evidence behind it (see the
    # `ranking` block there); a default in code would let a re-run change the
    # ranking without changing anything a reader can quote.
    ap.add_argument("--by", choices=list(SCORES),
                    help="override the score in config/docking.yaml")
    ap.add_argument("--top", type=int, default=50,
                    help="how many rows to print (default 50)")
    # A SENSITIVITY HARNESS, not a second production path. --tag suffixes
    # every output and suppresses the manifest write, so a variant ranking
    # can be carried through 07 and 08 without touching the live result. A
    # run with no tag behaves exactly as before.
    ap.add_argument("--tag", default="",
                    help="suffix for the output files, e.g. _predominant")
    ap.add_argument("--predominant-only", action="store_true",
                    help="keep only records docked in the substance's "
                         "reported (predominant) protonation state")
    args = ap.parse_args()

    with Run(STAGE, "06_rank", config="docking") as run:
        src = WORK / "best_per_run.csv"
        if not src.exists():
            fail(f"no {src}. Run 05_size_bias.py first.")
        runs = list(csv.DictReader(src.open(encoding="utf-8")))
        if not runs:
            fail("no runs in best_per_run.csv")

        if args.predominant_only:
            # the library protocol docks every enumerated protonation state and keeps the
            # best; the reference-charge method reports one predominant form. This restricts the
            # ranking to that one form, so the difference between the two
            # rankings measures how much the result rests on states the pKa
            # rules call minority species. See 09_protonation_sensitivity.py.
            lib = paths.PROCESSED / "library" / "library_standardised.csv"
            refc = paths.TABLES / "library_reference_charge.csv"
            for f in (lib, refc):
                if not f.exists():
                    fail(f"--predominant-only needs {f}")
            charge = {r["library_id"]: int(float(r["formal_charge"]))
                      for r in csv.DictReader(lib.open(encoding="utf-8"))}
            want = {r["parent_chembl_id"]: int(r["reference_charge"])
                    for r in csv.DictReader(refc.open(encoding="utf-8"))}
            before = len(runs)
            runs = [r for r in runs
                    if r["parent_chembl_id"] in want
                    and charge.get(r["library_id"]) == want[r["parent_chembl_id"]]]
            run.say(f"\n  --predominant-only: {len(runs):,} of {before:,} "
                    f"run record(s) kept")
            if not runs:
                fail("no run records survive --predominant-only")

        cfg = (run.config.get("ranking") or {})
        primary = args.by or cfg.get("primary")
        if primary not in SCORES:
            fail("config/docking.yaml has no usable ranking.primary. "
                 f"Expected one of {', '.join(SCORES)}.")
        better = SCORES[primary]
        secondary = cfg.get("secondary")
        run.say(f"\nordering by {primary}"
                + (f", reporting {secondary} beside it" if secondary else "")
                + (" (command-line override)" if args.by else
                   " (config/docking.yaml)"))

        # ---- collapse to one row per substance -------------------------
        subs: dict[str, dict] = {}
        for r in runs:
            key = r["parent_chembl_id"] or r["library_id"]
            s = subs.get(key)
            if s is None:
                s = {"parent_chembl_id": key,
                     "pref_name": r["pref_name"] or "",
                     "n_heavy_atoms": r["n_heavy_atoms"],
                     "molecular_weight": r["molecular_weight"],
                     "longest_dimension_A": r["longest_dimension_A"],
                     "forms": set(), "regions": {}, "best": {}}
                subs[key] = s
            s["forms"].add(r["library_id"])
            # Per structure-region, the best this substance reached there.
            # Kept so the pooled number can be shown with the disagreement it
            # conceals rather than instead of it.
            rk = f"{r['entry']}_{r['region']}"
            for name, dirn in SCORES.items():
                v = r[f"best_{name}"]
                if not v:
                    continue
                v = float(v)
                cur = s["regions"].get(rk, {}).get(name)
                if cur is None or v * dirn > cur * dirn:
                    s["regions"].setdefault(rk, {})[name] = v
                b = s["best"].get(name)
                if b is None or v * dirn > b["value"] * dirn:
                    s["best"][name] = {"value": v, "entry": r["entry"],
                                       "region": r["region"],
                                       "library_id": r["library_id"]}

        ranked = [s for s in subs.values() if primary in s["best"]]
        ranked.sort(key=lambda s: -better * s["best"][primary]["value"])
        for i, s in enumerate(ranked, 1):
            s["rank"] = i

        n = len(ranked)
        run.count("substances ranked", n)
        run.count("records behind them", sum(len(s["forms"]) for s in ranked))
        run.count("substances docked in all three regions",
                  sum(1 for s in ranked if len(s["regions"]) == 3))
        run.count("substances docked in fewer than three",
                  sum(1 for s in ranked if len(s["regions"]) < 3))

        # ---- the table -------------------------------------------------
        run.say(f"\nTOP {args.top} BY {primary.upper()}, pooled over all "
                "three structures")
        run.say("=" * 108)
        run.say(f"{'#':>4}  {'compound':<30s}{'heavy':>6}{'cnn_vs':>9}"
                f"{'cnn_sc':>8}{'cnn_aff':>9}{'vina':>8}  {'best in':<9s}"
                f"{'regions':>8}")
        run.say("-" * 108)
        for s in ranked[:args.top]:
            b = s["best"]
            nm = (s["pref_name"] or s["parent_chembl_id"])[:29]
            flag = ""
            if (s["pref_name"] or "").upper() in CONTROLS:
                flag = " <-- known drug"
            run.say(
                f"{s['rank']:>4}  {nm:<30s}{float(s['n_heavy_atoms']):>6.0f}"
                f"{b['cnn_vs']['value']:>9.2f}"
                f"{b['cnn_score']['value']:>8.3f}"
                f"{b['cnn_affinity']['value']:>9.2f}"
                f"{b['vina_kcal']['value']:>8.2f}  "
                f"{b[primary]['entry'].upper() + ' ' + b[primary]['region']:<9s}"
                f"{len(s['regions']):>8}" + flag)

        # ---- where the known drugs landed ------------------------------
        run.say("\n" + "=" * 108)
        run.say("WHERE THE APPROVED IDH1 INHIBITORS LAND IN THIS LIST")
        run.say("=" * 108)
        found: dict[str, dict] = {}
        for s in ranked:
            nm = (s["pref_name"] or "").upper()
            if nm in CONTROLS:
                found[nm] = s
        for nm, meta in CONTROLS.items():
            s = found.get(nm)
            if s is None:
                run.say(f"  {nm:<14s} NOT IN THE RANKING")
                continue
            b = s["best"][primary]
            own = meta["own_structure"]
            mark = "+" if meta["role"] == "positive" else "~"
            recall = (own == b["entry"])
            run.say(f"  {mark} {nm:<14s} rank {s['rank']:>5,} of {n:,}  "
                    f"(top {100 * s['rank'] / n:.2f}%)   {primary} "
                    f"{b['value']:>7.2f}   best in {b['entry'].upper()} "
                    f"{b['region']}"
                    + ("   <-- its OWN co-crystal, so this is recall"
                       if recall else ""))
            run.say(f"    {'':16s}{meta['target']}, "
                    f"{meta['role']}; per structure: "
                    + "  ".join(
                        f"{k.upper()} {v.get(primary, float('nan')):.2f}"
                        for k, v in sorted(s["regions"].items())))
        run.say("\n  + positive control   ~ IDH2-selective, a near-negative")

        # How much of the library beats a drug that is known to work here is
        # the single most useful number for reading the list: it is the size
        # of the false-positive problem any shortlist inherits.
        for nm in ("OLUTASIDENIB", "IVOSIDENIB"):
            s = found.get(nm)
            if s:
                run.say(f"\n  {s['rank'] - 1:,} substances outrank {nm} "
                        f"({100 * (s['rank'] - 1) / n:.1f}% of the library).")

        # ---- tracked table ---------------------------------------------
        out_csv = paths.TABLES / f"screen_ranking{args.tag}.csv"
        with out_csv.open("w", newline="", encoding="utf-8") as fh:
            w = csv.writer(fh)
            w.writerow(["rank", "parent_chembl_id", "pref_name",
                        "n_heavy_atoms", "molecular_weight",
                        "longest_dimension_A", "n_forms", "n_regions",
                        "best_entry", "best_region", "best_library_id"]
                       + [f"best_{k}" for k in SCORES]
                       + [f"{r}_{k}" for r in ("6io0_A", "6u4j_A", "8t7o_X")
                          for k in SCORES]
                       + ["is_known_drug", "control_role"])
            for s in ranked:
                b = s["best"]
                nm = (s["pref_name"] or "").upper()
                row = [s["rank"], s["parent_chembl_id"], s["pref_name"],
                       s["n_heavy_atoms"], s["molecular_weight"],
                       s["longest_dimension_A"], len(s["forms"]),
                       len(s["regions"]), b[primary]["entry"],
                       b[primary]["region"], b[primary]["library_id"]]
                row += [round(b[k]["value"], 4) if k in b else ""
                        for k in SCORES]
                for rk in ("6io0_A", "6u4j_A", "8t7o_X"):
                    cell = s["regions"].get(rk, {})
                    row += [round(cell[k], 4) if k in cell else ""
                            for k in SCORES]
                row += ["yes" if nm in CONTROLS else "",
                        CONTROLS.get(nm, {}).get("role", "")]
                w.writerow(row)

        # ---- the viewer -------------------------------------------------
        app_rows = []
        for s in ranked:
            b = s["best"]
            nm = (s["pref_name"] or "").upper()
            app_rows.append({
                "rank": s["rank"], "id": s["parent_chembl_id"],
                "name": s["pref_name"] or s["parent_chembl_id"],
                "heavy": float(s["n_heavy_atoms"]) if s["n_heavy_atoms"]
                else None,
                "mw": float(s["molecular_weight"]) if s["molecular_weight"]
                else None,
                "forms": len(s["forms"]), "nRegions": len(s["regions"]),
                "bestEntry": b[primary]["entry"],
                "bestRegion": b[primary]["region"],
                "scores": {k: round(b[k]["value"], 4) for k in SCORES
                           if k in b},
                "perRegion": {k: {kk: round(vv, 4) for kk, vv in v.items()}
                              for k, v in s["regions"].items()},
                "control": CONTROLS.get(nm),
            })
        payload = {
            "rankedBy": primary,
            "secondary": secondary,
            # Carried from the config so the interface states the grounds and
            # the costs of the choice, rather than restating them in JSX where
            # they would drift away from the decision itself.
            "rankingCaveats": cfg.get("caveats") or {},
            "count": n,
            "records": sum(len(s["forms"]) for s in ranked),
            "runs": len(runs),
            "controls": {nm: {"rank": found[nm]["rank"],
                              "percentile": round(
                                  100 * found[nm]["rank"] / n, 2),
                              "bestEntry": found[nm]["best"][primary]["entry"],
                              "bestRegion":
                                  found[nm]["best"][primary]["region"],
                              "recall": CONTROLS[nm]["own_structure"]
                              == found[nm]["best"][primary]["entry"],
                              **CONTROLS[nm]}
                         for nm in found},
            "rows": app_rows,
            # Stated in the payload so the interface cannot show the list
            # without the two caveats that apply to all of it.
            "caveats": [
                "Pooled over three structures. Step 5 measured that they "
                "disagree, and 6IO0, the only R132C entry, is where the "
                "approved inhibitors rank worst. Each row carries its "
                "per-structure scores for that reason.",
                "No pose filter and no plausibility check has been applied "
                "yet. A compound high on this list may be held there by a "
                "pose that is physically impossible or that sits outside "
                "the allosteric site.",
            ],
        }
        out_json = paths.APP_DATA / "screen" / f"ranking{args.tag}.json"
        paths.ensure(out_json.parent)
        out_json.write_text(json.dumps(payload, indent=1) + "\n",
                            encoding="utf-8")
        # A tagged run is a side experiment and must not claim the stage.
        mpath = None if args.tag else update_manifest({
            "slug": SLUG, "order": 5, "title": "Screening",
            "subtitle": "15,190 docking runs, ranked",
            "stage": STAGE, "ready": True,
        })

        run.say(f"\nwritten  {out_csv}")
        run.say(f"         {out_json}  "
                f"({out_json.stat().st_size / 1e6:.1f} MB)")
        if mpath:
            run.say(f"         {mpath}  (screening stage now selectable)")
        run.say("\nThis is the unfiltered list. Nothing has been excluded for "
                "pose plausibility,\nsite, or size. Each of those is a "
                "separate step and each must be judged by\nwhat it changes "
                "here.")


if __name__ == "__main__":
    main()
