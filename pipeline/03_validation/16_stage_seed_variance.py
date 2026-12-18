"""Stage 03, step 16: stage the 50-compound x 3-region x 3-seed variance test (G12).

Measure run-to-run variation in docking scores (KNOWN_GAPS.md G12).
Selects 50 compounds uniformly across the top 100 shortlist (every odd
``site_rank`` from 1 to 99, covering the full top-100 score span and including
all three approved mutant-IDH1 controls: olutasidenib #1, ivosidenib #7,
vorasidenib #9) and stages each compound's winning library record across all
three screened regions (``6io0_A``, ``6u4j_A``, ``8t7o_X``) under three
independent random seeds (450 runs total).

The staged folder ``data/interim/docking/seed_variance/stage/`` is
self-contained and runs directly with ``run_shard.py`` on the compute machine.

Usage::

    uv run python pipeline/03_validation/16_stage_seed_variance.py
"""

from __future__ import annotations

import csv
import json
import shutil
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "src"))

from tfm import paths  # noqa: E402
from tfm.frames import box_for_gnina  # noqa: E402
from tfm.run import Run, fail  # noqa: E402

STAGE = "03_validation"
SITE_RULE_CSV = paths.TABLES / "screen_site_rule.csv"
LIBRARY_3D = paths.PROCESSED / "library" / "library_3d.sdf"
RECEPTORS = paths.INTERIM / "docking" / "receptors"
REGIONS_JSON = paths.INTERIM / "receptors" / "regions.json"
RUN_SHARD = paths.ROOT / "pipeline" / "04_screening" / "run_shard.py"

WORK = paths.INTERIM / "docking" / "seed_variance"
OUT_STAGE = WORK / "stage"

# Three independent seeds: the baseline screen seed plus two fresh seeds.
SEEDS = [0xC0FFEE, 0x1BADD00D, 0x5EED2026]
SCREEN_REGIONS = [("6io0", "A"), ("6u4j", "A"), ("8t7o", "X")]


def extract_ligands(wanted: set[str], out_dir: Path) -> set[str]:
    paths.ensure(out_dir)
    found: set[str] = set()
    block: list[str] = []
    with LIBRARY_3D.open(encoding="utf-8") as fh:
        for line in fh:
            block.append(line)
            if line.startswith("$$$$"):
                name = block[0].strip()
                if name in wanted:
                    (out_dir / f"{name}.sdf").write_text(
                        "".join(block), encoding="utf-8"
                    )
                    found.add(name)
                block = []
    return wanted - found


def main() -> None:
    with Run(STAGE, "16_stage_seed_variance", config="docking") as run:
        scoring = run.config["scoring"]
        if not SITE_RULE_CSV.exists():
            fail(f"missing {SITE_RULE_CSV}")
        if not LIBRARY_3D.exists():
            fail(f"missing {LIBRARY_3D}")

        rows = []
        with SITE_RULE_CSV.open(encoding="utf-8") as fh:
            for r in csv.DictReader(fh):
                sr = r.get("site_rank", "").strip()
                if sr and sr.isdigit():
                    rank = int(sr)
                    if 1 <= rank <= 99 and rank % 2 == 1:
                        rows.append((rank, r))
        rows.sort(key=lambda x: x[0])
        if len(rows) != 50:
            fail(f"expected 50 odd-ranked compounds in top 100, got {len(rows)}")

        reg_map = {
            (r["entry"].lower(), r["region"]): r
            for r in json.loads(REGIONS_JSON.read_text(encoding="utf-8"))["regions"]
        }

        paths.ensure(OUT_STAGE / "receptors")
        paths.ensure(OUT_STAGE / "ligands")
        paths.ensure(OUT_STAGE / "poses")

        for entry, reg in SCREEN_REGIONS:
            tag = f"{entry}_{reg}"
            src_pdb = RECEPTORS / f"{tag}.pdb"
            if not src_pdb.exists():
                fail(f"missing prepared receptor {src_pdb}")
            shutil.copy2(src_pdb, OUT_STAGE / "receptors" / f"{tag}.pdb")

        shutil.copy2(RUN_SHARD, OUT_STAGE / "run_shard.py")

        wanted_lids = {r["valid_library_id"] for _, r in rows}
        missing = extract_ligands(wanted_lids, OUT_STAGE / "ligands")
        if missing:
            fail(f"missing {len(missing)} ligands from {LIBRARY_3D}: {sorted(missing)[:5]}")

        jobs = []
        manifest_rows = []
        for rank, r in rows:
            lid = r["valid_library_id"]
            manifest_rows.append({
                "site_rank": rank,
                "parent_chembl_id": r["parent_chembl_id"],
                "pref_name": r["pref_name"],
                "library_id": lid,
                "baseline_cnn_score": r["valid_cnn_score"],
                "baseline_entry": r["valid_entry"],
                "baseline_region": r["valid_region"],
            })
            for entry, reg in SCREEN_REGIONS:
                tag = f"{entry}_{reg}"
                box = box_for_gnina(reg_map[(entry, reg)])
                for seed_idx, seed in enumerate(SEEDS):
                    jobs.append({
                        "mode": "dock",
                        "entry": entry,
                        "copy": lid,
                        "region": reg,
                        "seed_index": seed_idx,
                        "receptor": f"receptors/{tag}.pdb",
                        "ligand": f"ligands/{lid}.sdf",
                        "out": f"poses/{lid}_{tag}_s{seed_idx}.sdf",
                        "box": box,
                        "exhaustiveness": scoring["exhaustiveness"],
                        "num_modes": scoring["num_modes"],
                        "seed": seed,
                        "cnn_scoring": scoring["cnn"],
                        "cpu": scoring.get("cpu", 1),
                    })

        (OUT_STAGE / "jobs.json").write_text(
            json.dumps(jobs, indent=2) + "\n", encoding="utf-8"
        )
        manifest_csv = WORK / "seed_variance_sample.csv"
        with manifest_csv.open("w", newline="", encoding="utf-8") as fh:
            w = csv.DictWriter(fh, fieldnames=list(manifest_rows[0].keys()))
            w.writeheader()
            w.writerows(manifest_rows)

        run.say(f"staged {len(jobs)} jobs ({len(rows)} compounds x 3 regions x {len(SEEDS)} seeds)")
        run.say(f"seeds: {[hex(s) for s in SEEDS]}")
        run.say(f"bundle: {OUT_STAGE}")
        run.say(f"manifest: {manifest_csv}")
        run.say("run on compute node: python3 run_shard.py --jobs jobs.json --workers 256")


if __name__ == "__main__":
    main()
