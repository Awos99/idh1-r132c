"""Stage 05, step 1: fix the candidate set and recover what is already known.

Chapter 3 §3.8. This step retrieves nothing. It takes the docking top 100 as
stage 04 left it and recovers, from the ChEMBL extract fetched in stage 02, the
safety-relevant facts the library already carries. Running the retrieval steps
before this one would mean querying external services for facts sitting in
``data/raw/``.

**The candidate set is the top 100, whole.** Not a pre-narrowed 20. The Boltz-2
run of 27 to 28 November 2026 was to have provided a second opinion on the
binding order and could not: its affinity controls span ranks 1 to 100 of its
own list, 61 of 100 of its complexes fail PoseBusters, and its agreement with
the docking order is Spearman +0.133 at p = 0.189. With no second opinion on
binding there is nothing to narrow on except the safety axis itself, which is
this stage. The narrowing is the output, not the input.

**Nothing is excluded here, and that is a decision with a reason.** The stage
reports withdrawn status, black box warnings and route as columns. The test it
is obeying is one this project has twice had to learn: a filter must not remove
its own controls. Of the top 100, 27 carry a black box warning, and two of those
are olutasidenib and ivosidenib, drugs approved for this target. Any
black-box filter discards them. The 16 compounds ChEMBL flags as withdrawn stay
in for a different reason: a withdrawn drug has no current FDA label, so its
regulatory paediatric status is "no label", and that is a finding about the
compound rather than a gap in the method.

**What ChEMBL's flags do and do not mean.** ``withdrawn_flag`` is ChEMBL's
record that the molecule was withdrawn in at least one jurisdiction it tracks,
at some time, for some reason, and the field carries none of those three. It is
reported as a pointer to look, never as a safety conclusion. The same caution
applies to ``max_phase: 4``, which §3.2.1 already records as approval in at
least one jurisdiction ChEMBL tracks, not an FDA approval.

Usage::

    uv run python pipeline/05_safety/01_candidates.py
"""

from __future__ import annotations

import argparse
import csv
import json
import sys
from collections import Counter
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "src"))

from tfm import paths  # noqa: E402
from tfm.run import Run, fail, load_config  # noqa: E402

STAGE = "05_safety"
CHEMBL_RAW = paths.RAW / "chembl" / "molecule_max_phase_4_combined.json"
OUT_TABLE = paths.TABLES / "safety_candidates.csv"

#: Facts the stage 02 extract already carries that bear on the safety axis.
#: Taken from the field list pinned in ``config/library.yaml``, so a change
#: there is visible here rather than silently dropping a column.
CHEMBL_FACTS = (
    "withdrawn_flag",
    "black_box_warning",
    "oral",
    "parenteral",
    "topical",
    "prodrug",
    "first_approval",
    "molecule_type",
    "natural_product",
)


def read_candidates(cfg: dict, run: Run) -> list[dict]:
    """The top N of the stage 04 ranking, in rank order."""
    cand = cfg["candidates"]
    table = paths.TABLES / cand["source_table"]
    if not table.exists():
        fail(f"no screening table at {table}; stage 04 must run first")

    rank_col = cand["rank_column"]
    with table.open(newline="", encoding="utf-8") as fh:
        rows = [r for r in csv.DictReader(fh) if r.get(rank_col)]
    if not rows:
        fail(f"{table.name} has no rows with a {rank_col}")

    rows.sort(key=lambda r: int(r[rank_col]))
    top = rows[: cand["top_n"]]

    ranks = [int(r[rank_col]) for r in top]
    if ranks != list(range(1, len(top) + 1)):
        fail(
            f"{rank_col} in {table.name} is not 1..{len(top)} without gaps "
            f"(got {ranks[:5]} ... {ranks[-3:]}); the candidate set would be "
            "ambiguous"
        )

    run.say(f"candidates   {table.name}, {rank_col} 1 to {len(top)}")
    run.count("candidates carried into stage 05", len(top))
    return top


def read_chembl(run: Run) -> dict[str, dict]:
    """The stage 02 extract, keyed by ChEMBL id."""
    if not CHEMBL_RAW.exists():
        fail(f"no ChEMBL extract at {CHEMBL_RAW}; stage 02 step 1 must run first")
    records = json.loads(CHEMBL_RAW.read_text(encoding="utf-8"))
    if not isinstance(records, list):
        fail(f"{CHEMBL_RAW.name} is not a JSON list of molecules")
    run.say(f"chembl       {CHEMBL_RAW.name}, {len(records):,} molecules")
    run.say(f"             sha256 {paths.sha256(CHEMBL_RAW)[:16]}")
    return {m["molecule_chembl_id"]: m for m in records}


def main() -> None:
    argparse.ArgumentParser(description=__doc__).parse_args()

    with Run(STAGE, "01_candidates", config="safety") as run:
        cfg = run.config

        excluded = cfg["candidates"].get("exclude") or []
        if excluded:
            fail(
                "config/safety.yaml sets candidates.exclude, but this step "
                "implements no exclusions by design. Either clear the key or "
                "write the exclusion with its justification."
            )
        run.say("exclusions   none, by decision of 28 November 2026")
        run.say("")

        top = read_candidates(cfg, run)
        chembl = read_chembl(run)

        missing = [r["parent_chembl_id"] for r in top if r["parent_chembl_id"] not in chembl]
        if missing:
            fail(
                f"{len(missing)} candidates are absent from the ChEMBL extract "
                f"({missing[:5]}); the library and the ranking have diverged"
            )

        rows = []
        for r in top:
            mol = chembl[r["parent_chembl_id"]]
            row = {
                "rank": int(r[cfg["candidates"]["rank_column"]]),
                "parent_chembl_id": r["parent_chembl_id"],
                "pref_name": r["pref_name"],
                "n_heavy_atoms": r["n_heavy_atoms"],
                "control_role": r.get("control_role", ""),
                "site_verdict": r.get("site_verdict", ""),
                "cnn_score": r.get("valid_cnn_score", ""),
                "vina_kcal": r.get("valid_vina_kcal", ""),
            }
            for field in CHEMBL_FACTS:
                value = mol.get(field)
                # ChEMBL mixes 0/1 integers and true/false booleans across these
                # fields. Normalised to 0/1 here so the CSV is one type per
                # column and a reader does not have to know which is which.
                if isinstance(value, bool):
                    value = int(value)
                row[field] = "" if value is None else value
            # The route flags are what will actually separate the azole cluster,
            # so a single readable summary is carried alongside the three flags.
            routes = [n for n in ("oral", "parenteral", "topical") if row.get(n) == 1]
            row["routes"] = "+".join(routes) if routes else "none recorded"
            rows.append(row)

        paths.ensure(OUT_TABLE.parent)
        with OUT_TABLE.open("w", newline="", encoding="utf-8") as fh:
            writer = csv.DictWriter(fh, fieldnames=list(rows[0].keys()))
            writer.writeheader()
            writer.writerows(rows)

        run.say("")
        run.say("what the library already knows about these 100")
        run.say("-" * 72)
        for field, label in (
            ("withdrawn_flag", "withdrawn in at least one ChEMBL jurisdiction"),
            ("black_box_warning", "carries a black box warning"),
            ("prodrug", "prodrug"),
        ):
            n = sum(1 for r in rows if r[field] == 1)
            run.count(label, n)
        for route in ("oral", "parenteral", "topical"):
            run.count(f"route flag: {route}", sum(1 for r in rows if r[route] == 1))
        run.count(
            "no route flag at all",
            sum(1 for r in rows if r["routes"] == "none recorded"),
        )

        n_withdrawn = sum(1 for r in rows if r["withdrawn_flag"] == 1)
        run.say("")
        run.say(f"the withdrawn {n_withdrawn}, which will have no current FDA label")
        run.say("-" * 72)
        for r in rows:
            if r["withdrawn_flag"] == 1:
                bbw = "  black box" if r["black_box_warning"] == 1 else ""
                run.say(
                    f"  rank {r['rank']:>3}  {r['pref_name'][:34]:<34}"
                    f"  first approval {r['first_approval'] or '?':<6}{bbw}"
                )

        n_bbw = sum(1 for r in rows if r["black_box_warning"] == 1)
        run.say("")
        run.say(f"the black box {n_bbw}, which no filter here removes")
        run.say("-" * 72)
        run.say("  two of them are approved for this target:")
        for r in rows:
            if r["black_box_warning"] == 1 and r["control_role"]:
                run.say(f"    rank {r['rank']:>3}  {r['pref_name']}  ({r['control_role']} control)")

        run.say("")
        run.say("controls carried through, for the filter test downstream")
        run.say("-" * 72)
        for r in rows:
            if r["control_role"]:
                run.say(
                    f"  rank {r['rank']:>3}  {r['pref_name'][:24]:<24}"
                    f"  {r['control_role']:<9}  routes {r['routes']}"
                )

        run.say("")
        run.say(f"site verdicts in the set: {dict(Counter(r['site_verdict'] for r in rows))}")
        run.say(f"written      {OUT_TABLE}")


if __name__ == "__main__":
    main()
