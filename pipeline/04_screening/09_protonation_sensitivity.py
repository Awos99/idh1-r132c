"""Stage 04, step 9: how much of the ranking rests on minority protonation states?

The library protocol enumerates protonation states with deliberately broad pKa windows,
docks every one, and keeps the best. That is the right input for docking: a
minority species can be the bound form, and binding shifts the equilibrium
toward whatever the pocket holds. The reference-charge method then reports ONE predominant form per
substance, because "what charge does this compound carry" is a different
question from "which forms might bind".

**The gap between those two is never measured, and it should be.** 15 of the
top 100 won on a state whose ionisable group the reference-charge rules do not even
recognise, 14 of them anionic, and the compound at rank 1 is one of them:
olutasidenib's kept pose is a lactam N-H deprotonated at a pH four units below
its pKa. That is not obviously wrong, but it is not free either, because 6IO0
holds an anionic ligand whose carboxylate makes a two-pronged salt bridge to
Arg119, so the deposited pocket rewards anions and the enumeration supplies
them.

**So this re-ranks with the enumeration switched off** and reports what moves.
Every pose already exists; nothing is docked again. Neither ranking is the
correct one. The question is how much the answer depends on the choice, and
that is a number rather than an argument.

**What "predominant state" means here.** A record is kept if its formal charge
equals the reference charge from
``results/tables/library_reference_charge.csv``. A substance with no record at
its reference charge cannot be ranked this way at all; those are counted and
listed rather than dropped silently, because they are the compounds for which
the enumeration is doing ALL of the work.

Usage::

    uv run python pipeline/04_screening/09_protonation_sensitivity.py
"""

from __future__ import annotations

import argparse
import csv
import json
import math
import sys
from collections import defaultdict
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "src"))

from tfm import paths  # noqa: E402
from tfm.run import Run, fail, load_config  # noqa: E402

STAGE = "04_screening"
SCORES = paths.INTERIM / "docking" / "screen" / "scores.csv"
REF = paths.TABLES / "library_reference_charge.csv"

#: Higher is better for every score this step ranks by.
SIGN = {"cnn_score": +1, "cnn_vs": +1, "cnn_affinity": +1, "vina_kcal": -1}


def spearman(xs: list[float], ys: list[float]) -> float:
    """Rank correlation, ties averaged. Plain Python: no SciPy in this env."""
    def rank(v: list[float]) -> list[float]:
        order = sorted(range(len(v)), key=lambda i: v[i])
        out = [0.0] * len(v)
        i = 0
        while i < len(order):
            j = i
            while j + 1 < len(order) and v[order[j + 1]] == v[order[i]]:
                j += 1
            avg = (i + j) / 2 + 1
            for k in range(i, j + 1):
                out[order[k]] = avg
            i = j + 1
        return out
    a, b = rank(xs), rank(ys)
    n = len(a)
    ma, mb = sum(a) / n, sum(b) / n
    num = sum((x - ma) * (y - mb) for x, y in zip(a, b))
    den = math.sqrt(sum((x - ma) ** 2 for x in a)
                    * sum((y - mb) ** 2 for y in b))
    return num / den if den else float("nan")


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--by", help="score to rank by (default: config)")
    args = ap.parse_args()

    with Run(STAGE, "09_protonation_sensitivity", config="docking") as run:
        cfg = run.config
        primary = args.by or (cfg.get("ranking") or {}).get("primary")
        if primary not in SIGN:
            fail(f"ranking.primary must be one of {', '.join(SIGN)}")
        keep_n = int((cfg.get("shortlist") or {}).get("size", 100))
        if not SCORES.exists():
            fail(f"no {SCORES}. Run 04_scores.py first.")
        if not REF.exists():
            fail(f"no {REF}. Run 02_library/05_reference_charge.py first.")

        # ---- the reported charge per substance -------------------------
        ref: dict[str, dict] = {}
        with REF.open(encoding="utf-8") as fh:
            for r in csv.DictReader(fh):
                ref[r["parent_chembl_id"]] = r
        run.say(f"\nreference charges for {len(ref):,} substance(s)")

        # ---- best score per substance, both ways -----------------------
        sign = SIGN[primary]
        allstates: dict[str, float] = {}
        predominant: dict[str, float] = {}
        name: dict[str, str] = {}
        states_seen: dict[str, set] = defaultdict(set)
        rows = 0
        with SCORES.open(encoding="utf-8") as fh:
            for r in csv.DictReader(fh):
                sub = r["parent_chembl_id"]
                if not sub:
                    continue
                try:
                    v = float(r[primary])
                    q = int(float(r["formal_charge"]))
                except (ValueError, TypeError, KeyError):
                    continue
                rows += 1
                name.setdefault(sub, r["pref_name"] or sub)
                states_seen[sub].add(q)
                if sub not in allstates or sign * v > sign * allstates[sub]:
                    allstates[sub] = v
                e = ref.get(sub)
                if e is None:
                    continue
                if q != int(e["reference_charge"]):
                    continue
                if sub not in predominant or sign * v > sign * predominant[sub]:
                    predominant[sub] = v
        run.say(f"  {rows:,} pose record(s) read, {len(allstates):,} substance(s)")

        # Substances the restriction cannot rank: the enumeration is doing
        # all the work for these, so they are the most exposed of all and
        # must be named rather than quietly lost from the denominator.
        no_ref = [s for s in allstates if s not in ref]
        no_state = [s for s in allstates
                    if s in ref and s not in predominant]
        run.say(f"  {len(no_ref):,} substance(s) have no reference charge")
        run.say(f"  {len(no_state):,} substance(s) were NEVER docked in their "
                "reported state")

        shared = sorted(s for s in allstates if s in predominant)
        if not shared:
            fail("no substance could be ranked both ways.")

        def order(score: dict[str, float], pool: list[str]) -> dict[str, int]:
            return {s: i for i, s in enumerate(
                sorted(pool, key=lambda x: -sign * score[x]), 1)}

        # Ranked over the SAME population in both cases, so a rank change is
        # a change of score and not a change of denominator.
        rank_all = order(allstates, shared)
        rank_pre = order(predominant, shared)

        rho = spearman([rank_all[s] for s in shared],
                       [rank_pre[s] for s in shared])
        top_all = {s for s in shared if rank_all[s] <= keep_n}
        top_pre = {s for s in shared if rank_pre[s] <= keep_n}
        run.say(f"\n{len(shared):,} substance(s) ranked both ways, by {primary}")
        run.say(f"  Spearman between the two rankings: {rho:+.3f}")
        run.say(f"  top {keep_n} overlap: {len(top_all & top_pre)} of {keep_n}")

        # ---- the controls ----------------------------------------------
        run.say("\nTHE CONTROLS")
        run.say(f"  {'drug':<16}{'as run':>9}{'predominant':>14}"
                f"{'move':>8}   states docked")
        controls = [s for s in shared
                    if name[s].upper() in
                    ("OLUTASIDENIB", "IVOSIDENIB", "VORASIDENIB", "ENASIDENIB")]
        for s in sorted(controls, key=lambda x: rank_all[x]):
            d = rank_pre[s] - rank_all[s]
            run.say(f"  {name[s][:16]:<16}{rank_all[s]:>9,}{rank_pre[s]:>14,}"
                    f"{d:>+8,}   {sorted(states_seen[s])}")

        # ---- who leaves and who arrives --------------------------------
        left = sorted(top_all - top_pre, key=lambda s: rank_all[s])
        came = sorted(top_pre - top_all, key=lambda s: rank_pre[s])
        run.say(f"\nLEAVES THE TOP {keep_n} when the enumeration is switched "
                f"off: {len(left)}")
        for s in left[:15]:
            run.say(f"  was {rank_all[s]:>4}  ->  {rank_pre[s]:>5,}   "
                    f"{name[s][:28]:<28} reported "
                    f"{int(ref[s]['reference_charge']):+d}, docked states "
                    f"{sorted(states_seen[s])}")
        run.say(f"\nARRIVES in the top {keep_n}: {len(came)}")
        for s in came[:10]:
            run.say(f"  was {rank_all[s]:>5,}  ->  {rank_pre[s]:>4}   "
                    f"{name[s][:28]}")

        # ---- write ------------------------------------------------------
        out = paths.TABLES / "screen_protonation_sensitivity.csv"
        with out.open("w", newline="", encoding="utf-8") as fh:
            w = csv.writer(fh)
            w.writerow(["parent_chembl_id", "pref_name", "reference_charge",
                        "states_docked", "score_all_states",
                        "score_predominant", f"rank_all_states_{primary}",
                        f"rank_predominant_{primary}", "rank_change",
                        "in_top_all", "in_top_predominant"])
            for s in sorted(shared, key=lambda x: rank_all[x]):
                w.writerow([s, name[s], ref[s]["reference_charge"],
                            "|".join(str(q) for q in sorted(states_seen[s])),
                            round(allstates[s], 4), round(predominant[s], 4),
                            rank_all[s], rank_pre[s],
                            rank_pre[s] - rank_all[s],
                            int(s in top_all), int(s in top_pre)])

        payload = {
            "rankedBy": primary, "keep": keep_n,
            "substances": len(shared),
            "spearman": round(rho, 3),
            "topOverlap": len(top_all & top_pre),
            "neverDockedInReportedState": len(no_state),
            "noReferenceCharge": len(no_ref),
            "controls": {name[s]: {
                "allStates": rank_all[s], "predominant": rank_pre[s],
                "move": rank_pre[s] - rank_all[s],
                "statesDocked": sorted(states_seen[s]),
                "referenceCharge": int(ref[s]["reference_charge"]),
            } for s in controls},
            "leaves": [{"name": name[s], "was": rank_all[s],
                        "now": rank_pre[s],
                        "referenceCharge": int(ref[s]["reference_charge"]),
                        "statesDocked": sorted(states_seen[s])}
                       for s in left],
            "arrives": [{"name": name[s], "was": rank_all[s],
                         "now": rank_pre[s]} for s in came],
        }
        out_json = paths.APP_DATA / "screen" / "protonation.json"
        paths.ensure(out_json.parent)
        out_json.write_text(json.dumps(payload, indent=1) + "\n",
                            encoding="utf-8")

        # ---- the SHORTLIST comparison, if the variant has been run ------
        # The comparison above is of RAW rankings. What a reader cares about
        # is the shortlist, and the two are not the same thing: most of what
        # enters the restricted raw top 100 is solvent-sized and is removed
        # again by the contact floor. This reads the tagged outputs of 07 and
        # 08 if they exist, so the claim "the effect on the shortlist is
        # smaller" stops being an expectation and becomes a number.
        live = paths.TABLES / "screen_site_rule.csv"
        var = paths.TABLES / "screen_site_rule_predominant.csv"
        if live.exists() and var.exists():
            def shortlist_of(f: Path) -> list[dict]:
                rows = list(csv.DictReader(f.open(encoding="utf-8")))
                keep = [r for r in rows
                        if r.get("site_rank")
                        and int(r["site_rank"]) <= keep_n]
                keep.sort(key=lambda r: int(r["site_rank"]))
                return keep
            a, b = shortlist_of(live), shortlist_of(var)
            ida = {r["parent_chembl_id"]: r for r in a}
            idb = {r["parent_chembl_id"]: r for r in b}
            both = set(ida) & set(idb)
            run.say(f"\nTHE SHORTLIST, not the raw ranking")
            run.say(f"  as run        {len(a)} compound(s)")
            run.say(f"  predominant   {len(b)} compound(s)")
            run.say(f"  in both       {len(both)}  "
                    f"({100 * len(both) / max(1, len(a)):.0f}% of the live "
                    "shortlist survives)")
            flag_a = sum(1 for r in a if r["site_verdict"] == "flagged")
            flag_b = sum(1 for r in b if r["site_verdict"] == "flagged")
            run.say(f"  flagged       {flag_a} as run, {flag_b} predominant")
            gone = [r for r in a if r["parent_chembl_id"] not in idb]
            new = [r for r in b if r["parent_chembl_id"] not in ida]
            run.say(f"\n  LEAVES the shortlist: {len(gone)}")
            for r in gone[:12]:
                run.say(f"    #{int(r['site_rank']):>3}  "
                        f"{(r['pref_name'] or r['parent_chembl_id'])[:30]:<30}"
                        f"{float(r['n_heavy_atoms']):>4.0f} heavy")
            run.say(f"\n  ARRIVES: {len(new)}")
            for r in new[:12]:
                run.say(f"    #{int(r['site_rank']):>3}  "
                        f"{(r['pref_name'] or r['parent_chembl_id'])[:30]:<30}"
                        f"{float(r['n_heavy_atoms']):>4.0f} heavy  "
                        f"{r['site_contactResidues']:>3} contacts")
            payload["shortlist"] = {
                "liveSize": len(a), "variantSize": len(b),
                "inBoth": len(both),
                "flaggedLive": flag_a, "flaggedVariant": flag_b,
                "leaves": [{"name": r["pref_name"], "rank": int(r["site_rank"]),
                            "heavy": float(r["n_heavy_atoms"])} for r in gone],
                "arrives": [{"name": r["pref_name"], "rank": int(r["site_rank"]),
                             "heavy": float(r["n_heavy_atoms"]),
                             "contacts": int(r["site_contactResidues"])}
                            for r in new],
            }
            out_json.write_text(json.dumps(payload, indent=1) + "\n",
                                encoding="utf-8")
            run.count("live shortlist entries surviving the restriction",
                      len(both))
        else:
            run.say("\n  (no tagged site-rule table yet; run 06/07/08 with "
                    "--predominant-only --tag _predominant for the "
                    "shortlist-level comparison)")

        run.count("substances ranked both ways", len(shared))
        run.count(f"top {keep_n} unchanged by the restriction",
                  len(top_all & top_pre))
        run.count("never docked in their reported state", len(no_state))
        run.say(f"\nwritten  {out}\n         {out_json}")


if __name__ == "__main__":
    main()
