"""Stage 04, step 17: stage the Phase 2.1 steered Boltz-2 ablation bundle.

Builds Boltz-2 YAML inputs for the locked 22-compound Phase 2 cohort
(``results/tables/phase2_cohort.csv``) plus enasidenib (unmemorised weak IDH2
control; 23 inputs total), using the exact 6IO0 R132C dimer SEQRES and NDP
cofactor from step 10, while enabling the three controlled ablation variables
that were omitted in the 28 November unsteered run:

  1. ``templates``: deposited 6IO0 dimer CIF (``../templates/6io0.cif``)
  2. ``constraints.pocket``: binder ``E`` constrained within 6.0 A of the
     Stage 01 allosteric anchors ``[A, 119]``, ``[A, 124]``, ``[A, 267]``,
     and cross-subunit interface ``[B, 277]``, ``[B, 280]``
  3. ``--diffusion_samples 5`` in the remote runner script (paired with
     ``--no_kernels`` and the pinned PyTorch 2.5.1 + CUDA 12.4 + NumPy 2.1.3
     environment from ``config/boltz2.yaml``).

Remember: Boltz-2 requires ONLY ``.yaml`` files in the inputs directory
(no stray ``.json`` files). The bundle is packed into
``data/interim/boltz_steered/boltz_steered_bundle.tar.gz`` ready for an
80 GB GPU (A100 80 GB or H100 80 GB) on Vast.ai.

Usage::

    uv run python pipeline/04_screening/17_stage_boltz_steered.py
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
CIF_6IO0 = paths.RAW / "pdb" / "6io0.cif"

WORK = paths.INTERIM / "boltz_steered"
STAGE_DIR = WORK / "stage"
INPUTS_DIR = STAGE_DIR / "inputs"
TEMPLATES_DIR = STAGE_DIR / "templates"
TAR_OUT = WORK / "boltz_steered_bundle.tar.gz"

# 6IO0 R132C dimer SEQRES (identical to step 10 unsteered run)
SEQ_6IO0 = (
    "MSKKISGGSVVEMQGDEMTRIIWELIKEKLIFPYVELDLHSYDLGIENRDATNDQVTKDAAEAIKKHNVGVK"
    "CATITPDEKRVEEFKLKQMWKSPNGTIRNILGGTVFREAIICKNIPRLVSGWVKPIIIGCHAYGDQYRATDF"
    "VVPGPGKVEITYTPSDGTQKVTYLVHNFEEGGGVAMGMYNQDKSIEDFAHSSFQMALSKGWPLYLSTKNTIL"
    "KKYDGRFKDIFQEIYDKQYKSQFEAQKIWYEHRLIDDMVAQAMKSEGGFIWACKNYDGDVQSDSVAQGYGSL"
    "GMMTSVLVCPDGKTVEAEAAHGTVTRHYRMYQKGQETSTNPIASIFAWTRGLAHRAKLDNNKELAFFANALE"
    "EVSIETIEAGFMTKDLAACIKGLPNVQRSDYLNTFEFMDKLGENLKIKLAQAKL"
)


def assert_sequence_anchors() -> None:
    expected = {119: "R", 124: "W", 132: "C", 267: "W", 277: "Q", 280: "S"}
    for pos, aa in expected.items():
        actual = SEQ_6IO0[pos - 1]
        if actual != aa:
            fail(f"6IO0 SEQRES position {pos} expected {aa}, got {actual}")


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
        "  - cif: /root/boltz_steered/templates/6io0.cif\n"
        "constraints:\n"
        "  - pocket:\n"
        "      binder: E\n"
        "      contacts: [[A, 119], [A, 124], [A, 267], [B, 277], [B, 280]]\n"
        "      max_distance: 6.0\n"
        "properties:\n"
        "  - affinity:\n"
        "      binder: E\n"
    )


RUN_SH = """#!/usr/bin/env bash
set -u
cd /root/boltz_steered
SECONDS=0
(
  while true; do
    nvidia-smi --query-gpu=timestamp,memory.used,memory.total,utilization.gpu --format=csv,noheader >> /root/boltz_steered/vram.log 2>/dev/null || true
    sleep 30
  done
) &
MON_PID=$!

boltz predict /root/boltz_steered/inputs \\
  --out_dir /root/boltz_steered/out \\
  --use_msa_server \\
  --diffusion_samples 5 \\
  --diffusion_samples_affinity 5 \\
  --no_kernels \\
  > /root/boltz_steered/runall.log 2>&1
rc=$?

kill "$MON_PID" 2>/dev/null || true
peak=$(awk -F',' '{gsub(/[^0-9]/,"",$2); if($2+0>m) m=$2+0} END{print m+0}' /root/boltz_steered/vram.log 2>/dev/null || echo 0)
echo "ALLDONE EXIT=$rc SECONDS=$SECONDS PEAK_MIB=$peak" >> /root/boltz_steered/runall.log
"""


def main() -> None:
    with Run(STAGE, "17_stage_boltz_steered") as run:
        assert_sequence_anchors()
        if not COHORT_CSV.exists():
            fail(f"missing {COHORT_CSV}; run 16_select_phase2_cohort.py first.")
        if not CIF_6IO0.exists():
            fail(f"missing {CIF_6IO0}")

        if STAGE_DIR.exists():
            shutil.rmtree(STAGE_DIR)
        paths.ensure(INPUTS_DIR)
        paths.ensure(TEMPLATES_DIR)
        shutil.copy2(CIF_6IO0, TEMPLATES_DIR / "6io0.cif")

        rows = list(csv.DictReader(COHORT_CSV.open(encoding="utf-8")))
        # Add enasidenib (unmemorised weak IDH2 control)
        enas_smi = None
        for r in csv.DictReader(REF_CHARGE.open(encoding="utf-8")):
            if r["pref_name"].strip().upper() == "ENASIDENIB":
                enas_smi = r["reference_smiles"]
                break
        if enas_smi:
            rows.append({
                "cohort": "weak_control_idh2",
                "consensus_site_rank": "136",
                "parent_chembl_id": "ENASIDENIB",
                "pref_name": "ENASIDENIB",
                "reference_smiles": enas_smi,
            })

        written = 0
        for r in rows:
            smi = r["reference_smiles"].strip()
            if not smi:
                fail(f"missing SMILES for {r['pref_name']}")
            stem = safe_stem(int(r["consensus_site_rank"]), r["pref_name"])
            (INPUTS_DIR / f"{stem}.yaml").write_text(build_yaml(smi), encoding="utf-8")
            written += 1

        run_sh = STAGE_DIR / "run_steered.sh"
        run_sh.write_text(RUN_SH, encoding="utf-8")
        run_sh.chmod(0o755)

        with tarfile.open(TAR_OUT, "w:gz") as tf:
            tf.add(STAGE_DIR, arcname=".")

        run.say(f"verified 6IO0 R132C anchors (R119, W124, C132, W267, Q277, S280)")
        run.say(f"wrote {written} steered Boltz-2 YAMLs to {INPUTS_DIR}")
        run.say(f"packed {TAR_OUT} ({TAR_OUT.stat().st_size / 1024:.1f} KiB)")
        run.say("ready for 1x A100 80 GB or H100 80 GB on Vast.ai (image: pytorch/pytorch:2.5.1-cuda12.4-cudnn9-runtime)")


if __name__ == "__main__":
    main()
