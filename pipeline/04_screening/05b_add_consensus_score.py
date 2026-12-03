"""Stage 04, step 5b: add the enrichment-validated consensus_cs_cv column to screen tables.

Computes ``consensus_cs_cv = 0.5 * pct_rank(cnn_score) + 0.5 * pct_rank(cnn_vs)``
across all poses in ``data/interim/docking/screen/scores.csv`` and records
``best_consensus_cs_cv`` (and ``rank1_consensus_cs_cv``) per run in
``data/interim/docking/screen/best_per_run.csv``, so ``06_rank.py``,
``07_plausible.py``, and ``08_site_rule.py`` can rank natively by
``ranking.primary: consensus_cs_cv`` (the ChEMBL R132C enrichment winner in
``results/tables/validation_enrichment_metrics.csv``).

Idempotent: safe to re-run without duplicating columns.

Usage::

    uv run python pipeline/04_screening/05b_add_consensus_score.py
"""

from __future__ import annotations

import csv
import sys
from collections import defaultdict
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "src"))

import numpy as np  # noqa: E402

from tfm import paths  # noqa: E402
from tfm.run import Run, fail  # noqa: E402

STAGE = "04_screening"
WORK = paths.INTERIM / "docking" / "screen"
SCORES_CSV = WORK / "scores.csv"
BEST_CSV = WORK / "best_per_run.csv"


def pct_rank(vals: list[float]) -> np.ndarray:
    arr = np.array(vals, dtype=float)
    order = np.argsort(-arr)
    ranks = np.empty_like(order, dtype=float)
    ranks[order] = np.linspace(1.0, 0.0, len(arr))
    return ranks


def main() -> None:
    with Run(STAGE, "05b_add_consensus_score") as run:
        if not SCORES_CSV.exists() or not BEST_CSV.exists():
            fail("missing scores.csv or best_per_run.csv")

        with SCORES_CSV.open(encoding="utf-8") as fh:
            reader = csv.DictReader(fh)
            s_fields = [f for f in (reader.fieldnames or []) if f != "consensus_cs_cv"]
            s_rows = list(reader)

        cs = [float(r["cnn_score"]) for r in s_rows]
        cv = [float(r["cnn_vs"]) for r in s_rows]
        cons = 0.5 * (pct_rank(cs) + pct_rank(cv))

        best_per_run: dict[tuple[str, str, str], float] = {}
        rank1_per_run: dict[tuple[str, str, str], float] = {}
        for r, val in zip(s_rows, cons):
            v = round(float(val), 6)
            r["consensus_cs_cv"] = f"{v:.6f}"
            key = (r["library_id"], r["entry"], r["region"])
            if key not in best_per_run or v > best_per_run[key]:
                best_per_run[key] = v
            if r.get("rank") == "1":
                rank1_per_run[key] = v

        s_fields.append("consensus_cs_cv")
        tmp_s = SCORES_CSV.with_suffix(".csv.tmp")
        with tmp_s.open("w", newline="", encoding="utf-8") as fh:
            w = csv.DictWriter(fh, fieldnames=s_fields)
            w.writeheader()
            w.writerows(s_rows)
        tmp_s.replace(SCORES_CSV)
        run.say(f"updated {SCORES_CSV.name} with consensus_cs_cv ({len(s_rows):,} poses)")

        with BEST_CSV.open(encoding="utf-8") as fh:
            reader = csv.DictReader(fh)
            b_fields = [
                f for f in (reader.fieldnames or [])
                if f not in ("best_consensus_cs_cv", "rank1_consensus_cs_cv")
            ]
            b_rows = list(reader)

        for r in b_rows:
            key = (r["library_id"], r["entry"], r["region"])
            r["best_consensus_cs_cv"] = f"{best_per_run.get(key, 0.0):.6f}"
            r["rank1_consensus_cs_cv"] = f"{rank1_per_run.get(key, 0.0):.6f}"

        b_fields.extend(["best_consensus_cs_cv", "rank1_consensus_cs_cv"])
        tmp_b = BEST_CSV.with_suffix(".csv.tmp")
        with tmp_b.open("w", newline="", encoding="utf-8") as fh:
            w = csv.DictWriter(fh, fieldnames=b_fields)
            w.writeheader()
            w.writerows(b_rows)
        tmp_b.replace(BEST_CSV)
        run.say(f"updated {BEST_CSV.name} with best_consensus_cs_cv ({len(b_rows):,} runs)")


if __name__ == "__main__":
    main()
