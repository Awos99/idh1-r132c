"""Stage 04, step 4: harvest every score the screen produced. No ranking.

15,190 runs returned nine poses each. This reads all of them into one table
and checks the harvest is complete. It ranks nothing and chooses nothing,
because two decisions have to be taken first and both need this table to
exist before they can be taken honestly:

* **which score.** gnina writes an empirical Vina affinity and a CNN affinity
  per pose, and ``config/docking.yaml`` says explicitly that which one drives
  the ranking "is a decision the results chapter has to defend, not one to
  bury here". Step 5 settles it on measurement.
* **whether the score can be compared across compounds at all.** A docking
  score is an energy, and energies grow with the number of atoms contributing
  to them. If that dependence is strong, ranking by raw score ranks by size,
  and the hit list is a list of the largest compounds that fit. Step 5
  measures it.

**Why the tags are parsed as text rather than through RDKit.** The scores are
SD tags, so reading them needs no chemistry. ``read_poses`` in ``tfm.gnina``
sanitises each molecule, which costs about two orders of magnitude more time
over 136,710 poses and, worse, returns nothing for a pose RDKit refuses to
sanitise. A pose that cannot be sanitised is a result this step must still
report, not one it may quietly drop. Chemistry is applied in step 6, where
PoseBusters needs it and where a sanitisation failure is itself a finding.

**What order the poses come in is measured, not assumed.** gnina sorts its
output, but which score it sorts by depends on the scoring mode, and "rank 1"
is meaningless until that is known. The run reports the monotonicity of each
score down the file so the answer is in the log rather than in a comment.

Usage::

    uv run python pipeline/04_screening/04_scores.py
"""

from __future__ import annotations

import csv
import json
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "src"))

from tfm import paths  # noqa: E402
from tfm.run import Run, fail  # noqa: E402

STAGE = "04_screening"
WORK = paths.INTERIM / "docking" / "screen"
POSES = WORK / "poses"

#: The SD tags gnina writes, and the column names used from here on.
#:
#: ``CNNaffinity_variance`` is the CNN's own uncertainty on its affinity. It is
#: carried because a confident 7.0 and an uncertain 7.0 are not the same
#: evidence, and a shortlist that ignores the difference cannot say which of
#: its members the model was unsure about.
TAGS = {
    "minimizedAffinity": "vina_kcal",
    "CNNscore": "cnn_score",
    "CNNaffinity": "cnn_affinity",
    "CNN_VS": "cnn_vs",
    "CNNaffinity_variance": "cnn_variance",
}


def poses_of(path: Path) -> list[dict[str, float]]:
    """Every pose in a gnina SDF, in file order, as its tag values.

    One pass, no chemistry. A tag whose value will not parse as a float is
    kept as ``None`` rather than skipped: a missing score and a malformed
    score are different problems and the caller counts them separately.
    """
    out: list[dict[str, float | None]] = []
    cur: dict[str, float | None] = {}
    tag: str | None = None
    with path.open(encoding="utf-8", errors="replace") as fh:
        for line in fh:
            if line.startswith("> <"):
                name = line[3:].split(">", 1)[0]
                tag = TAGS.get(name)
            elif tag is not None:
                v = line.strip()
                if v:
                    try:
                        cur[tag] = float(v)
                    except ValueError:
                        cur[tag] = None
                    tag = None
            elif line.startswith("$$$$"):
                out.append(cur)
                cur, tag = {}, None
    if cur:
        out.append(cur)
    return out


def monotone(values: list[float], sense: str) -> bool:
    """Is this sequence sorted in the stated direction, allowing ties?"""
    if sense == "up":
        return all(b >= a for a, b in zip(values, values[1:]))
    return all(b <= a for a, b in zip(values, values[1:]))


def main() -> None:
    with Run(STAGE, "04_scores", config="docking") as run:
        jobs_path = WORK / "jobs.json"
        if not jobs_path.exists():
            fail("no jobs.json. Run 01_plan.py first.")
        jobs = json.loads(jobs_path.read_text(encoding="utf-8"))

        geom_path = paths.TABLES / "library_geometry.csv"
        if not geom_path.exists():
            fail(f"no {geom_path}. Run 02_library first.")
        geom = {r["library_id"]: r for r in
                csv.DictReader(geom_path.open(encoding="utf-8"))}

        expect = jobs[0]["num_modes"] if jobs else 9
        rows: list[dict] = []
        missing: list[str] = []
        short: list[tuple[str, int]] = []
        no_geom: set[str] = set()
        bad_values = 0
        # Which score the file is sorted by, counted over runs rather than
        # asserted once: if it is not the same score every time, a rank means
        # different things in different files and nothing may be read off it.
        sorted_by = {name: 0 for name in TAGS.values()}
        multi = 0

        for j in jobs:
            out = paths.ROOT / j["out"]
            if not out.exists() or out.stat().st_size == 0:
                missing.append(j["out"])
                continue
            poses = poses_of(out)
            if len(poses) != expect:
                short.append((Path(j["out"]).name, len(poses)))
            g = geom.get(j["copy"])
            if g is None:
                no_geom.add(j["copy"])

            # Vina affinity is more negative when better, the CNN scores are
            # larger when better, so each is tested in its own direction.
            senses = {"vina_kcal": "up", "cnn_score": "down",
                      "cnn_affinity": "down", "cnn_vs": "down",
                      "cnn_variance": None}
            hits = 0
            for name, sense in senses.items():
                if sense is None:
                    continue
                vals = [p.get(name) for p in poses]
                if len(vals) > 1 and all(v is not None for v in vals) \
                        and monotone(vals, sense):
                    sorted_by[name] += 1
                    hits += 1
            if hits > 1:
                multi += 1

            for rank, p in enumerate(poses, 1):
                row = {
                    "library_id": j["copy"],
                    "parent_chembl_id": (g or {}).get("parent_chembl_id", ""),
                    "pref_name": (g or {}).get("pref_name", ""),
                    "entry": j["entry"], "region": j["region"], "rank": rank,
                    "n_heavy_atoms": (g or {}).get("n_heavy_atoms", ""),
                    "molecular_weight": (g or {}).get("molecular_weight", ""),
                    "formal_charge": (g or {}).get("formal_charge", ""),
                    "longest_dimension_A": (g or {}).get(
                        "longest_dimension_A", ""),
                }
                for name in TAGS.values():
                    v = p.get(name)
                    if v is None and name in p:
                        bad_values += 1
                    row[name] = "" if v is None else v
                rows.append(row)

        if not rows:
            fail("no poses read. Did 03_collect.py report the screen complete?")

        # The per-pose table is 136,710 rows and is NOT tracked: it is
        # rebuildable from the poses in one pass, and results/tables holds the
        # tables the memoria quotes, not the intermediate it quotes them from.
        per_pose = WORK / "scores.csv"
        with per_pose.open("w", newline="", encoding="utf-8") as fh:
            w = csv.DictWriter(fh, fieldnames=list(rows[0].keys()))
            w.writeheader()
            w.writerows(rows)

        run.say("")
        run.count("runs expected", len(jobs))
        run.count("runs read", len(jobs) - len(missing))
        run.count("poses read", len(rows))
        run.count("runs missing or empty", len(missing))
        run.count(f"runs with other than {expect} poses", len(short))
        run.count("score values present but unparseable", bad_values)
        run.count("records with no geometry row", len(no_geom))

        if missing:
            fail(f"{len(missing)} run(s) have no output. The screen is not "
                 "complete; run 03_collect.py to see what is outstanding.")
        if no_geom:
            for m in sorted(no_geom)[:5]:
                run.say(f"  no geometry row: {m}")
            fail(f"{len(no_geom)} record(s) were docked but are absent from "
                 "library_geometry.csv. The screen and the library disagree.")

        n_runs = len(jobs) - len(missing)
        run.say("\nWhich score the output is sorted by, over "
                f"{n_runs:,} runs:")
        for name, n in sorted(sorted_by.items(), key=lambda x: -x[1]):
            run.say(f"  {name:<14s} monotone in {n:>7,} runs "
                    f"({100 * n / n_runs:5.1f}%)")
        run.say(f"  more than one score monotone: {multi:,} run(s)")
        run.say("  A rank is only meaningful if one score is monotone in "
                "essentially every run.\n  Where several are, they agree on "
                "the order and the rank is not evidence for\n  one of them "
                "over another.")

        run.say(f"\nwritten  {per_pose}")
        run.say(f"         {len(rows):,} poses x {len(rows[0])} columns, "
                f"{per_pose.stat().st_size / 1e6:.1f} MB (not tracked)")
        run.say("\nNothing is ranked. Step 5 asks whether these scores can be "
                "compared across\ncompounds at all before step 6 ranks "
                "anything on them.")


if __name__ == "__main__":
    main()
