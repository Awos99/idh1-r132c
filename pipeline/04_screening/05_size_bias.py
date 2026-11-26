"""Stage 04, step 5: can these scores be compared across compounds at all?

A docking score is an energy, or a model trained on energies. Energies are
sums over interacting atoms, so a larger molecule has more terms to add and
tends to score better whether or not it binds better. If that dependence is
strong, then ranking the library by raw score ranks it by size, and the top
of the list is the largest compounds that fit in the box.

**This is asked before anything is ranked, and the answer changes the
ranking.** The same discipline stage 01 applied to the box: a decision that
shapes every later number is taken on measurement and written down, not
discovered afterwards in the results.

**Four scores, and they are not interchangeable.** gnina writes an empirical
Vina affinity and three CNN outputs. ``config/docking.yaml`` deliberately
left the choice open. The dependence on size is measured for each, because
the right answer may be that one score is usable raw and another is not.

**What is measured, in order.**

1. The correlation of each score with three size measures, by Spearman as
   well as Pearson: Spearman answers "does bigger rank better", which is the
   question a ranking cares about, and it does not assume the relationship is
   a straight line.
2. What that does to a hit list, which is the only thing that matters
   practically. A correlation is an abstraction; "the top 100 have a median
   of N heavy atoms against the library's M" is the consequence.
3. Whether the four approved mutant-IDH1 inhibitors in the library are
   ranked where a working method would put them. They are the only compounds
   here known to bind this pocket, so they are the screen's positive
   controls. Enasidenib is kept separate: it is IDH2-selective, so it is a
   near-negative rather than a positive.
4. Three corrections, compared on the same footing: ligand efficiency,
   size-independent ligand efficiency, and the residual from a fit of score
   against size. The third is the only one that does not assume the shape of
   the dependence in advance, so it is reported alongside the two
   conventional ones rather than instead of them.

**What this step does NOT do.** It does not pick the shortlist. It produces
the evidence on which step 6 picks it, and it writes the chosen correction
nowhere: the choice goes into ``config/docking.yaml`` by hand, so that the
ranking cannot quietly change when this script is re-run.

Usage::

    uv run python pipeline/04_screening/05_size_bias.py
"""

from __future__ import annotations

import csv
import json
import sys
from collections import defaultdict
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "src"))

import numpy as np  # noqa: E402
from scipy import stats  # noqa: E402

from tfm import paths  # noqa: E402
from tfm.run import Run, fail  # noqa: E402

STAGE = "04_screening"
WORK = paths.INTERIM / "docking" / "screen"

#: The four scores, with the direction that counts as better. Vina is a free
#: energy in kcal/mol and more negative is better; the CNN outputs are all
#: larger-is-better.
SCORES = {"vina_kcal": -1, "cnn_score": +1, "cnn_affinity": +1, "cnn_vs": +1}

#: Size measures. Heavy-atom count is the one ligand efficiency is defined
#: on; molecular weight is what a reader will have in mind; longest dimension
#: is the one the box rule was built from, so it is the one that could bias
#: the screen through placement rather than through scoring.
SIZES = ["n_heavy_atoms", "molecular_weight", "longest_dimension_A"]

#: The approved mutant-IDH1 inhibitors present in the library. Positive
#: controls, with their target, because they are not equivalent evidence.
CONTROLS = {
    "IVOSIDENIB": "IDH1 R132, approved",
    "OLUTASIDENIB": "IDH1 R132, approved",
    "VORASIDENIB": "IDH1/IDH2, approved",
    "ENASIDENIB": "IDH2 only, near-negative",
}
POSITIVE = {"IVOSIDENIB", "OLUTASIDENIB", "VORASIDENIB"}

#: Which drug is the deposited ligand of which entry.
#:
#: This is the difference between a prediction and a recall. Docking
#: olutasidenib into 6U4J puts it back into the structure it was crystallised
#: in, with the side chains already arranged around it; the search only has to
#: find a pose the receptor was shaped to accept. The same compound in another
#: entry, or a compound with no structure here at all, is the real test. So
#: every control rank is reported per region with its own structure marked,
#: and the headline claim is made on the independent ones.
NATIVE_LIGAND = {"6u4j": "OLUTASIDENIB", "8t7o": "IVOSIDENIB", "6io0": None}


def best_per_run(path: Path) -> list[dict]:
    """One row per (record, entry, region): the best pose for each score.

    **Best over the nine poses, not the value on the top-ranked pose.** Step 4
    measured that gnina orders its output by CNNscore in every run, so the
    first pose is the best CNNscore but carries an arbitrary Vina affinity.
    Taking each score's own best is what a screen does; the rank-1 values are
    carried alongside so the difference can be shown rather than argued.
    """
    runs: dict[tuple, dict] = {}
    with path.open(encoding="utf-8") as fh:
        for r in csv.DictReader(fh):
            key = (r["library_id"], r["entry"], r["region"])
            row = runs.get(key)
            if row is None:
                row = {"library_id": r["library_id"],
                       "parent_chembl_id": r["parent_chembl_id"],
                       "pref_name": r["pref_name"],
                       "entry": r["entry"], "region": r["region"]}
                for s in SIZES:
                    row[s] = float(r[s]) if r[s] else None
                for s in SCORES:
                    row[f"best_{s}"] = None
                    row[f"rank1_{s}"] = None
                row["n_poses"] = 0
                runs[key] = row
            row["n_poses"] += 1
            for s, better in SCORES.items():
                v = float(r[s]) if r[s] else None
                if v is None:
                    continue
                if r["rank"] == "1":
                    row[f"rank1_{s}"] = v
                cur = row[f"best_{s}"]
                if cur is None or v * better > cur * better:
                    row[f"best_{s}"] = v
    return list(runs.values())


def corr(x: np.ndarray, y: np.ndarray) -> dict:
    """Pearson and Spearman together, with n, on the pairs that are complete."""
    ok = np.isfinite(x) & np.isfinite(y)
    if ok.sum() < 3:
        return {"n": int(ok.sum()), "pearson": None, "spearman": None}
    pr = stats.pearsonr(x[ok], y[ok])
    sr = stats.spearmanr(x[ok], y[ok])
    return {"n": int(ok.sum()), "pearson": round(float(pr.statistic), 3),
            "spearman": round(float(sr.statistic), 3),
            "spearman_p": float(sr.pvalue)}


def main() -> None:
    with Run(STAGE, "05_size_bias", config="docking") as run:
        src = WORK / "scores.csv"
        if not src.exists():
            fail(f"no {src}. Run 04_scores.py first.")
        rows = best_per_run(src)
        if not rows:
            fail("no runs read from scores.csv")

        # Written for step 6 and for the viewer: one row per run, which is the
        # unit a ranking is built from.
        per_run = WORK / "best_per_run.csv"
        with per_run.open("w", newline="", encoding="utf-8") as fh:
            w = csv.DictWriter(fh, fieldnames=list(rows[0].keys()))
            w.writeheader()
            w.writerows(rows)

        regions = sorted({(r["entry"], r["region"]) for r in rows})
        run.count("runs summarised", len(rows))
        run.count("distinct records", len({r["library_id"] for r in rows}))
        run.count("distinct substances",
                  len({r["parent_chembl_id"] for r in rows if
                       r["parent_chembl_id"]}))

        # ---- 1. the correlations ---------------------------------------
        report: dict = {"regions": {}, "controls": {}, "corrections": {}}
        run.say("\n" + "=" * 72)
        run.say("1. DOES A BIGGER MOLECULE SCORE BETTER?")
        run.say("=" * 72)
        run.say("Spearman rho of each score against each size measure, per "
                "region.\nSigned so that POSITIVE means bigger scores better, "
                "whatever the score's\nown direction.")
        for entry, region in regions:
            sub = [r for r in rows if r["entry"] == entry
                   and r["region"] == region]
            run.say(f"\n  {entry.upper()} region {region}  "
                    f"({len(sub):,} compounds)")
            run.say(f"    {'score':<14s}" + "".join(
                f"{s.replace('_A', '').replace('n_', ''):>22s}"
                for s in SIZES))
            block = {}
            for s, better in SCORES.items():
                cells, line = {}, f"    {s:<14s}"
                for size in SIZES:
                    x = np.array([r[size] if r[size] is not None else np.nan
                                  for r in sub], dtype=float)
                    y = np.array([r[f"best_{s}"] if r[f"best_{s}"] is not None
                                  else np.nan for r in sub], dtype=float)
                    c = corr(x, y)
                    # Sign-corrected: multiply by the score's direction so
                    # that +0.8 always reads "bigger is better" regardless of
                    # whether the score itself goes up or down.
                    if c["spearman"] is not None:
                        c["spearman_signed"] = round(
                            c["spearman"] * better, 3)
                        c["pearson_signed"] = round(c["pearson"] * better, 3)
                        line += f"{c['spearman_signed']:>22.3f}"
                    else:
                        line += f"{'-':>22s}"
                    cells[size] = c
                block[s] = cells
                run.say(line)
            report["regions"][f"{entry}_{region}"] = block

        # ---- 2. what it does to a hit list ----------------------------
        run.say("\n" + "=" * 72)
        run.say("2. WHAT THAT DOES TO A HIT LIST")
        run.say("=" * 72)
        heavy_all = np.array([r["n_heavy_atoms"] for r in rows
                              if r["n_heavy_atoms"] is not None], dtype=float)
        med_lib = float(np.median(heavy_all))
        d9 = float(np.quantile(heavy_all, 0.9))
        run.say(f"The library as docked: median {med_lib:.0f} heavy atoms, "
                f"top decile at {d9:.0f} or more.")
        run.say("\nTop 100 by each score, pooled over all three regions:")
        run.say(f"  {'score':<14s}{'median heavy':>14s}{'from top decile':>18s}"
                f"{'largest':>10s}{'smallest':>10s}")
        top_tables = {}
        for s, better in SCORES.items():
            vals = [r for r in rows if r[f"best_{s}"] is not None
                    and r["n_heavy_atoms"] is not None]
            vals.sort(key=lambda r: -better * r[f"best_{s}"])
            top = vals[:100]
            h = np.array([r["n_heavy_atoms"] for r in top], dtype=float)
            frac = float(np.mean(h >= d9))
            run.say(f"  {s:<14s}{np.median(h):>14.0f}{100 * frac:>17.0f}%"
                    f"{h.max():>10.0f}{h.min():>10.0f}")
            top_tables[s] = {"medianHeavy": float(np.median(h)),
                             "fractionTopDecile": round(frac, 3),
                             "maxHeavy": float(h.max()),
                             "minHeavy": float(h.min())}
        report["top100"] = {"libraryMedianHeavy": med_lib,
                            "topDecileThreshold": d9, "byScore": top_tables}
        run.say("\n10% is what a size-blind ranking would draw from the top "
                "decile. Anything far\nabove that is the ranking selecting on "
                "size.")

        # ---- 3. the positive controls ---------------------------------
        run.say("\n" + "=" * 72)
        run.say("3. WHERE THE APPROVED INHIBITORS LAND")
        run.say("=" * 72)
        run.say("The only compounds in this library known to bind this "
                "pocket. A ranking that\ncannot find them is not a ranking "
                "to trust on anything else.")
        for s, better in SCORES.items():
            vals = [r for r in rows if r[f"best_{s}"] is not None]
            vals.sort(key=lambda r: -better * r[f"best_{s}"])
            n = len(vals)
            run.say(f"\n  by {s} (best over {n:,} runs)")
            seen: dict[str, dict] = {}
            for i, r in enumerate(vals, 1):
                nm = (r["pref_name"] or "").upper()
                if nm in CONTROLS and nm not in seen:
                    seen[nm] = {"rank": i, "percentile": round(100 * i / n, 2),
                                "value": r[f"best_{s}"],
                                "entry": r["entry"], "region": r["region"],
                                "heavy": r["n_heavy_atoms"]}
            for nm, info in sorted(seen.items(), key=lambda x: x[1]["rank"]):
                mark = "+" if nm in POSITIVE else "~"
                run.say(f"    {mark} {nm:<13s} rank {info['rank']:>6,} of "
                        f"{n:,}  (top {info['percentile']:>5.2f}%)  "
                        f"{info['value']:>8.2f}  {info['entry'].upper()} "
                        f"{info['region']}  {info['heavy']:.0f} heavy")
            report["controls"][s] = seen
        run.say("\n  + positive control, ~ IDH2-selective and so a "
                "near-negative")

        # ---- 3b. the same thing, per region, with self-docking marked --
        run.say("\n" + "-" * 72)
        run.say("3b. PREDICTION OR RECALL? the same ranks, region by region")
        run.say("-" * 72)
        run.say("A drug docked back into its own co-crystal is a redocking "
                "test, not a screen:\nthe pocket is already shaped around "
                "it. Those cells are marked OWN and are\nnot evidence that "
                "the ranking finds unknown binders. The cells that are NOT\n"
                "marked are.")
        per_region_controls: dict = {}
        for s_name, better in SCORES.items():
            run.say(f"\n  by {s_name}")
            head = f"    {'drug':<14s}"
            for entry, region in regions:
                head += f"{entry.upper() + ' ' + region:>16s}"
            run.say(head)
            rows_out = {}
            for nm in sorted(CONTROLS, key=lambda k: k not in POSITIVE):
                mark = "+" if nm in POSITIVE else "~"
                line = f"    {mark} {nm[:12]:<12s}"
                cells = {}
                for entry, region in regions:
                    sub = [r for r in rows if r["entry"] == entry
                           and r["region"] == region
                           and r[f"best_{s_name}"] is not None]
                    sub.sort(key=lambda r: -better * r[f"best_{s_name}"])
                    pos = next((i for i, r in enumerate(sub, 1)
                                if (r["pref_name"] or "").upper() == nm), None)
                    own = NATIVE_LIGAND.get(entry) == nm
                    if pos is None:
                        line += f"{'not docked':>16s}"
                        cells[f"{entry}_{region}"] = None
                        continue
                    pct = 100 * pos / len(sub)
                    tag = f"{pos:,} ({pct:.1f}%)" + (" OWN" if own else "")
                    line += f"{tag:>16s}"
                    cells[f"{entry}_{region}"] = {
                        "rank": pos, "of": len(sub),
                        "percentile": round(pct, 2), "ownStructure": own}
                run.say(line)
                rows_out[nm] = cells
            per_region_controls[s_name] = rows_out
        report["controlsPerRegion"] = per_region_controls
        run.say("\n  VORASIDENIB has no structure in this set, so every cell "
                "in its row is an\n  independent prediction. It is the one "
                "clean positive control the screen has.")

        # ---- 4. the corrections ---------------------------------------
        run.say("\n" + "=" * 72)
        run.say("4. THREE WAYS TO TAKE SIZE OUT, COMPARED")
        run.say("=" * 72)
        run.say("A correction is only worth applying if it removes the size "
                "dependence AND\nkeeps the positive controls high. Both are "
                "reported; neither alone decides.")
        for s, better in SCORES.items():
            sub = [r for r in rows if r[f"best_{s}"] is not None
                   and r["n_heavy_atoms"] not in (None, 0)]
            y = np.array([better * r[f"best_{s}"] for r in sub], dtype=float)
            h = np.array([r["n_heavy_atoms"] for r in sub], dtype=float)
            # Ligand efficiency: score per heavy atom. The conventional
            # correction, and it is known to over-correct, favouring very
            # small fragments.
            le = y / h
            # Size-independent ligand efficiency: the exponent 0.3 is
            # Nissink's, fitted on measured affinities rather than on this
            # data, so it is a prior and not a fit to our own numbers.
            sile = y / h ** 0.3
            # The residual from a straight-line fit of score on heavy atoms.
            # Assumes nothing about the exponent; what is left is the part of
            # the score the compound's size does not explain.
            A = np.vstack([h, np.ones_like(h)]).T
            coef, *_ = np.linalg.lstsq(A, y, rcond=None)
            resid = y - A @ coef
            variants = {"raw": y, "ligand_efficiency": le,
                        "sile_0.3": sile, "residual_linear": resid}
            run.say(f"\n  {s}   fit: score = {coef[0]:+.4f} x heavy "
                    f"{coef[1]:+.3f}")
            run.say(f"    {'correction':<20s}{'rho vs heavy':>14s}"
                    f"{'top100 med heavy':>18s}{'best control rank':>19s}")
            cvar = {}
            for name, v in variants.items():
                rho = stats.spearmanr(h, v).statistic
                order = np.argsort(-v)
                top = [sub[i] for i in order[:100]]
                medh = float(np.median([r["n_heavy_atoms"] for r in top]))
                ranks = [i + 1 for i, idx in enumerate(order)
                         if (sub[idx]["pref_name"] or "").upper() in POSITIVE]
                bestr = min(ranks) if ranks else None
                run.say(f"    {name:<20s}{rho:>14.3f}{medh:>18.0f}"
                        + (f"{bestr:>19,}" if bestr else f"{'-':>19s}"))
                cvar[name] = {"rhoVsHeavy": round(float(rho), 3),
                              "top100MedianHeavy": medh,
                              "bestPositiveControlRank": bestr}
            cvar["fit"] = {"slope": float(coef[0]), "intercept": float(coef[1])}
            report["corrections"][s] = cvar

        out = paths.APP_DATA / "screen" / "size_bias.json"
        paths.ensure(out.parent)
        out.write_text(json.dumps(report, indent=2) + "\n", encoding="utf-8")

        with (paths.TABLES / "screen_size_bias.csv").open(
                "w", newline="", encoding="utf-8") as fh:
            w = csv.writer(fh)
            w.writerow(["score", "entry", "region", "size_measure", "n",
                        "pearson_signed", "spearman_signed", "spearman_p"])
            for key, block in report["regions"].items():
                entry, region = key.rsplit("_", 1)
                for s, cells in block.items():
                    for size, c in cells.items():
                        w.writerow([s, entry, region, size, c["n"],
                                    c.get("pearson_signed", ""),
                                    c.get("spearman_signed", ""),
                                    f"{c.get('spearman_p', ''):.3e}"
                                    if c.get("spearman_p") is not None else ""])

        run.say(f"\nwritten  {per_run}  (not tracked)")
        run.say(f"         {paths.TABLES / 'screen_size_bias.csv'}")
        run.say(f"         {out}")


if __name__ == "__main__":
    main()
