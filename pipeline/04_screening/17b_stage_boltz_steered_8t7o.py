"""Stage 04, step 17b: stage the 9 central-axis (8T7O_X) steered Boltz-2 inputs.

Complements step 17 (which steered all 23 compounds to the 6IO0 R132C Arg119
sub-pocket). Selects every compound in ``results/tables/phase2_cohort.csv``
whose winning docking region was ``8t7o_X`` (plus enasidenib, whose best
docking region is also ``8t7o_X``) and builds steered Boltz-2 YAMLs using:

  1. ``sequence``: 6IO0 R132C dimer SEQRES (target mutation preserved)
  2. ``templates``: ``8t7o.cif`` (ivosidenib central-axis dimer conformation)
  3. ``constraints.pocket``: ``[[A, 124], [A, 267], [B, 124], [B, 267]]``
     at ``max_distance: 6.0`` (omitting ``Arg119``, which lies 7.8 to 8.8 A
     away from central-axis binders in 8T7O)
  4. ``--diffusion_samples 5`` and ``--no_kernels``.

Packs ``data/interim/boltz_steered_8t7o/boltz_steered_8t7o_bundle.tar.gz``.

Usage::

    uv run python pipeline/04_screening/17b_stage_boltz_steered_8t7o.py
"""

from __future__ import annotations

import csv
import re
import shutil
import sys
import tarfile
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "src"))

from tfm import paths  # noqa: E402
from tfm.run import Run, fail  # noqa: E402

STAGE = "04_screening"
COHORT_CSV = paths.TABLES / "phase2_cohort.csv"
REF_CHARGE = paths.TABLES / "library_reference_charge.csv"
CIF_8T7O = paths.RAW / "pdb" / "8t7o.cif"

WORK = paths.INTERIM / "boltz_steered_8t7o"
STAGE_DIR = WORK / "stage"
INPUTS_DIR = STAGE_DIR / "inputs"
TEMPLATES_DIR = STAGE_DIR / "templates"
TAR_OUT = WORK / "boltz_steered_8t7o_bundle.tar.gz"

SEQ_6IO0 = (
    "MSKKISGGSVVEMQGDEMTRIIWELIKEKLIFPYVELDLHSYDLGIENRDATNDQVTKDAAEAIKKHNVGVK"
    "CATITPDEKRVEEFKLKQMWKSPNGTIRNILGGTVFREAIICKNIPRLVSGWVKPIIIGCHAYGDQYRATDF"
    "VVPGPGKVEITYTPSDGTQKVTYLVHNFEEGGGVAMGMYNQDKSIEDFAHSSFQMALSKGWPLYLSTKNTIL"
    "KKYDGRFKDIFQEIYDKQYKSQFEAQKIWYEHRLIDDMVAQAMKSEGGFIWACKNYDGDVQSDSVAQGYGSL"
    "GMMTSVLVCPDGKTVEAEAAHGTVTRHYRMYQKGQETSTNPIASIFAWTRGLAHRAKLDNNKELAFFANALE"
    "EVSIETIEAGFMTKDLAACIKGLPNVQRSDYLNTFEFMDKLGENLKIKLAQAKL"
)


def safe_stem(rank: int, name: str) -> str:
    clean = re.sub(r"[^A-Za-z0-9]+", "_", name).strip("_").upper()
    return f"{rank:03d}_{clean}"


def build_yaml(smiles: str) -> str:
    smi_escaped = smiles.replace("'", "''")
    return (
        "version: 1\n"
        "sequences:\n"
        "  - protein:\n"
        "      id: [A, B]\n"
        f"      sequence: {SEQ_6IO0}\n"
        "  - ligand:\n"
        "      id: [C, D]\n"
        "      ccd: NDP\n"
        "  - ligand:\n"
        "      id: E\n"
        f"      smiles: '{smi_escaped}'\n"
        "templates:\n"
        "  - cif: /root/boltz_steered_8t7o/templates/8t7o.cif\n"
        "constraints:\n"
        "  - pocket:\n"
        "      binder: E\n"
        "      contacts: [[A, 124], [A, 267], [B, 124], [B, 267]]\n"
        "      max_distance: 6.0\n"
        "properties:\n"
        "  - affinity:\n"
        "      binder: E\n"
    )


RUN_SH = """#!/usr/bin/env bash
set -u
cd /root/boltz_steered_8t7o
SECONDS=0
(
  while true; do
    nvidia-smi --query-gpu=timestamp,memory.used,memory.total,utilization.gpu --format=csv,noheader >> /root/boltz_steered_8t7o/vram.log 2>/dev/null || true
    sleep 30
  done
) &
MON_PID=$!

boltz predict /root/boltz_steered_8t7o/inputs \\
  --out_dir /root/boltz_steered_8t7o/out \\
  --use_msa_server \\
  --diffusion_samples 5 \\
  --diffusion_samples_affinity 5 \\
  --no_kernels \\
  > /root/boltz_steered_8t7o/runall.log 2>&1
rc=$?

kill "$MON_PID" 2>/dev/null || true
peak=$(awk -F',' '{gsub(/[^0-9]/,"",$2); if($2+0>m) m=$2+0} END{print m+0}' /root/boltz_steered_8t7o/vram.log 2>/dev/null || echo 0)
echo "ALLDONE EXIT=$rc SECONDS=$SECONDS PEAK_MIB=$peak" >> /root/boltz_steered_8t7o/runall.log
"""


def main() -> None:
    with Run(STAGE, "17b_stage_boltz_steered_8t7o") as run:
        if not COHORT_CSV.exists() or not CIF_8T7O.exists():
            fail("missing phase2_cohort.csv or 8t7o.cif")

        if STAGE_DIR.exists():
            shutil.rmtree(STAGE_DIR)
        paths.ensure(INPUTS_DIR)
        paths.ensure(TEMPLATES_DIR)
        shutil.copy2(CIF_8T7O, TEMPLATES_DIR / "8t7o.cif")

        rows = [
            r for r in csv.DictReader(COHORT_CSV.open(encoding="utf-8"))
            if r["best_region"].strip().lower() == "8t7o_x"
        ]
        # Add enasidenib (best docking region is also 8t7o_X)
        for r in csv.DictReader(REF_CHARGE.open(encoding="utf-8")):
            if r["pref_name"].strip().upper() == "ENASIDENIB":
                rows.append({
                    "cohort": "weak_control_idh2",
                    "consensus_site_rank": "136",
                    "parent_chembl_id": r["parent_chembl_id"],
                    "pref_name": "ENASIDENIB",
                    "reference_smiles": r["reference_smiles"],
                })
                break

        for r in rows:
            stem = safe_stem(int(r["consensus_site_rank"]), r["pref_name"])
            (INPUTS_DIR / f"{stem}.yaml").write_text(build_yaml(r["reference_smiles"].strip()), encoding="utf-8")
            run.say(f"  staged {stem}.yaml ({r['cohort']})")

        run_sh = STAGE_DIR / "run_steered_8t7o.sh"
        run_sh.write_text(RUN_SH, encoding="utf-8")
        run_sh.chmod(0o755)

        with tarfile.open(TAR_OUT, "w:gz") as tf:
            tf.add(STAGE_DIR, arcname=".")

        run.say(f"packed {len(rows)} 8T7O_X central-axis inputs into {TAR_OUT} ({TAR_OUT.stat().st_size / 1024:.1f} KiB)")


if __name__ == "__main__":
    main()
