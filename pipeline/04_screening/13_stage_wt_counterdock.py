"""Stage 04, step 13: fetch holo WT human IDH1 (1T0L) and stage WT counter-docking.

Tests whether top-100 shortlisted candidates show preference for the mutant
dimer-interface allosteric pocket versus the wild-type holo conformation
(PDB 1T0L, 2.40 A, human cytosolic IDH1 WT bound to NADP, isocitrate, and
Ca2+ with an ordered alpha10 regulatory helix).

Steps:
  1. Download ``1T0L.pdb`` into ``data/raw/pdb_wt/`` with ``PROVENANCE.md``
     (verified no-op if already present).
  2. Superpose the 1T0L homodimer C-alpha atoms onto 6IO0 (selecting the lower
     RMSD of the two homodimer chain assignments, enforcing det(R) = +1) so
     the 6IO0_A and 8T7O_X dimer-interface centres map into 1T0L's coordinate
     frame.
  3. Prepare 1T0L with ``pdb2pqr`` (PROPKA at cytosolic pH 7.1), retaining
     NADP, isocitrate (ICT), and Ca2+ (the ordered holo WT active-site state),
     and rotate into the 6IO0_A-equivalent region frame.
  4. Stage all top-100 shortlisted ligands (+ enasidenib) into
     ``data/interim/docking/wt_counterdock/stage/`` for execution with
     ``run_shard.py``.

Usage::

    uv run python pipeline/04_screening/13_stage_wt_counterdock.py
"""

from __future__ import annotations

import csv
import json
import shutil
import subprocess
import sys
import urllib.request
from datetime import datetime, timezone
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "src"))

import numpy as np  # noqa: E402

from tfm import paths  # noqa: E402
from tfm.run import Run, fail  # noqa: E402

STAGE = "04_screening"
RAW_WT = paths.RAW / "pdb_wt"
PROVENANCE = RAW_WT / "PROVENANCE.md"
WT_ID = "1t0l"
WT_URL = "https://files.rcsb.org/download/1T0L.pdb"
USER_AGENT = "tfm-idh1-pipeline/0.1 (academic research; python-urllib)"

SITE_RULE = paths.TABLES / "screen_site_rule.csv"
LIBRARY_3D = paths.PROCESSED / "library" / "library_3d.sdf"
REGIONS_JSON = paths.INTERIM / "receptors" / "regions.json"
RUN_SHARD = paths.ROOT / "pipeline" / "04_screening" / "run_shard.py"

WORK = paths.INTERIM / "docking" / "wt_counterdock"
OUT_STAGE = WORK / "stage"

# Keep biological holo WT cofactors/substrate/metal; strip waters and buffers.
KEEP_HET = {"NAP", "NDP", "ICT", "CA", "MG"}


def fetch_wt(run: Run) -> Path:
    paths.ensure(RAW_WT)
    pdb_path = RAW_WT / f"{WT_ID}.pdb"
    if pdb_path.exists() and PROVENANCE.exists():
        run.say(f"using cached {pdb_path} (sha256 {paths.sha256(pdb_path)[:16]})")
        return pdb_path
    req = urllib.request.Request(WT_URL, headers={"User-Agent": USER_AGENT})
    raw = urllib.request.urlopen(req, timeout=120).read()
    pdb_path.write_bytes(raw)
    digest = paths.sha256(pdb_path)
    now = datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")
    PROVENANCE.write_text(
        "\n".join([
            "# Provenance: holo WT human IDH1 counter-screen receptor",
            "",
            f"- **Retrieved:** {now}",
            f"- **Source:** `{WT_URL}`",
            f"- **PDB ID:** `1T0L` (human cytosolic IDH1 WT + NADP + isocitrate + Ca2+, 2.40 A)",
            f"- **File:** `1t0l.pdb` ({len(raw)} bytes, SHA-256 `{digest}`)",
            "- **Script:** `pipeline/04_screening/13_stage_wt_counterdock.py`",
            "",
        ]),
        encoding="utf-8",
    )
    run.say(f"fetched {pdb_path} ({len(raw)} bytes, sha256 {digest[:16]})")
    return pdb_path


def parse_ca(pdb_path: Path) -> dict[tuple[str, int], np.ndarray]:
    ca = {}
    for line in pdb_path.read_text(encoding="utf-8").splitlines():
        if line.startswith("ATOM  ") and line[12:16].strip() == "CA":
            alt = line[16]
            if alt not in (" ", "A"):
                continue
            ch = line[21].strip()
            resseq = int(line[22:26])
            ca[(ch, resseq)] = np.array([
                float(line[30:38]), float(line[38:46]), float(line[46:54])
            ])
    return ca


def kabsch(P: np.ndarray, Q: np.ndarray) -> tuple[np.ndarray, np.ndarray, float]:
    """Find R, t mapping P onto Q (Q ~= P @ R.T + t) with det(R) = +1."""
    pc, qc = P.mean(axis=0), Q.mean(axis=0)
    H = (P - pc).T @ (Q - qc)
    U, _, Vt = np.linalg.svd(H)
    d = np.linalg.det(Vt.T @ U.T)
    D = np.diag([1.0, 1.0, 1.0 if d >= 0 else -1.0])
    R = Vt.T @ D @ U.T
    t = qc - pc @ R.T
    pred = P @ R.T + t
    rmsd = float(np.sqrt(np.mean(np.sum((pred - Q) ** 2, axis=1))))
    return R, t, rmsd


def prepare_wt_pdb(wt_pdb: Path, out_pdb: Path, run: Run) -> None:
    """Protonate WT protein chains A+B at pH 7.1 with pdb2pqr, then re-attach holo HETATMs."""
    clean_prot = WORK / "1t0l_protein_ab.pdb"
    het_lines = []
    prot_lines = []
    for line in wt_pdb.read_text(encoding="utf-8").splitlines():
        if line.startswith("ATOM  "):
            ch = line[21].strip()
            alt = line[16]
            if ch in ("A", "B") and alt in (" ", "A"):
                prot_lines.append(line[:16] + " " + line[17:])
        elif line.startswith("HETATM"):
            ch = line[21].strip()
            resname = line[17:20].strip()
            alt = line[16]
            if ch in ("A", "B") and resname in KEEP_HET and alt in (" ", "A"):
                het_lines.append(line[:16] + " " + line[17:])
    paths.ensure(WORK)
    clean_prot.write_text("\n".join(prot_lines) + "\nEND\n", encoding="utf-8")

    pqr_out = WORK / "1t0l_ph71.pqr"
    pdb_out = WORK / "1t0l_ph71.pdb"
    cmd = [
        sys.executable, "-m", "pdb2pqr",
        "--ff=AMBER", "--titration-state-method=propka", "--with-ph=7.1",
        "--pdb-output", str(pdb_out),
        str(clean_prot), str(pqr_out),
    ]
    res = subprocess.run(cmd, capture_output=True, text=True)
    if res.returncode != 0 or not pdb_out.exists():
        fail(f"pdb2pqr failed: {res.stderr[-400:]}")

    # Combine protonated protein with retained holo HETATMs (NADP, ICT, CA)
    body = [
        ln for ln in pdb_out.read_text(encoding="utf-8").splitlines()
        if ln.startswith("ATOM  ") or ln.startswith("TER")
    ]
    out_pdb.write_text("\n".join(body + het_lines + ["END"]) + "\n", encoding="utf-8")
    run.say(f"prepared holo WT receptor {out_pdb.name} ({len(body)} protein lines, {len(het_lines)} cofactor/substrate lines)")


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
                    (out_dir / f"{name}.sdf").write_text("".join(block), encoding="utf-8")
                    found.add(name)
                block = []
    return wanted - found


def main() -> None:
    with Run(STAGE, "13_stage_wt_counterdock", config="docking") as run:
        scoring = run.config["scoring"]
        wt_raw = fetch_wt(run)

        # Superpose 6IO0 dimer onto 1T0L dimer to map 6IO0_A centroid into 1T0L frame
        ca_6io0 = parse_ca(paths.RAW / "pdb" / "6io0.pdb")
        ca_wt = parse_ca(wt_raw)

        best = None
        for mapping in [{"A": "A", "B": "B"}, {"A": "B", "B": "A"}]:
            P, Q = [], []
            for (ch, resseq), p in sorted(ca_6io0.items()):
                if ch in mapping and (mapping[ch], resseq) in ca_wt:
                    P.append(p)
                    Q.append(ca_wt[(mapping[ch], resseq)])
            R, t, rmsd = kabsch(np.array(P), np.array(Q))
            if best is None or rmsd < best[2]:
                best = (R, t, rmsd, mapping, len(P))
        R, t, rmsd, mapping, n_ca = best
        run.say(f"6IO0 -> 1T0L dimer superposition: {n_ca} C-alpha, RMSD={rmsd:.3f} A (mapping {mapping})")

        # Map 6IO0_A and 8T7O_X centres into 1T0L frame (axis-aligned 22 A cube on dimer interface)
        regs = json.loads(REGIONS_JSON.read_text(encoding="utf-8"))["regions"]
        reg_6io0_a = next(r for r in regs if r["entry"].lower() == "6io0" and r["region"] == "A")
        c_6io0 = np.array(reg_6io0_a["centre"])
        c_wt = c_6io0 @ R.T + t
        # Also map the dimer-axis midpoint between 6IO0 A and B into 1T0L
        reg_6io0_b = next(r for r in regs if r["entry"].lower() == "6io0" and r["region"] == "B")
        c_mid_wt = (0.5 * (c_6io0 + np.array(reg_6io0_b["centre"]))) @ R.T + t
        run.say(f"mapped 6IO0_A centre into 1T0L: ({c_wt[0]:.3f}, {c_wt[1]:.3f}, {c_wt[2]:.3f})")
        run.say(f"mapped dimer-axis centre into 1T0L: ({c_mid_wt[0]:.3f}, {c_mid_wt[1]:.3f}, {c_mid_wt[2]:.3f})")

        paths.ensure(OUT_STAGE / "receptors")
        paths.ensure(OUT_STAGE / "ligands")
        paths.ensure(OUT_STAGE / "poses")
        wt_prep = OUT_STAGE / "receptors" / "1t0l_wt.pdb"
        prepare_wt_pdb(wt_raw, wt_prep, run)
        shutil.copy2(RUN_SHARD, OUT_STAGE / "run_shard.py")

        # Gather top-100 winning library_ids from screen_site_rule.csv
        top100 = []
        with SITE_RULE.open(encoding="utf-8") as fh:
            for r in csv.DictReader(fh):
                sr = r.get("site_rank", "").strip()
                if sr and sr.isdigit() and int(sr) <= 100:
                    top100.append((int(sr), r))
        top100.sort(key=lambda x: x[0])

        wanted_lids = {r["valid_library_id"] for _, r in top100}
        missing = extract_ligands(wanted_lids, OUT_STAGE / "ligands")
        if missing:
            fail(f"missing {len(missing)} ligands from {LIBRARY_3D}")

        # Axis-aligned 22.0 A box at the mapped dimer-interface centre (covers both sub-pocket and axis)
        wt_box = {
            "center_x": round(float(c_mid_wt[0]), 3),
            "center_y": round(float(c_mid_wt[1]), 3),
            "center_z": round(float(c_mid_wt[2]), 3),
            "size_x": 22.0,
            "size_y": 22.0,
            "size_z": 22.0,
        }

        jobs = []
        for rank, r in top100:
            lid = r["valid_library_id"]
            jobs.append({
                "mode": "dock",
                "entry": "1t0l",
                "copy": lid,
                "region": "WT",
                "site_rank": rank,
                "receptor": "receptors/1t0l_wt.pdb",
                "ligand": f"ligands/{lid}.sdf",
                "out": f"poses/{lid}_1t0l_WT.sdf",
                "box": wt_box,
                "exhaustiveness": scoring["exhaustiveness"],
                "num_modes": scoring["num_modes"],
                "seed": scoring["seed"],
                "cnn_scoring": scoring["cnn"],
                "cpu": scoring.get("cpu", 1),
            })

        (OUT_STAGE / "jobs.json").write_text(json.dumps(jobs, indent=2) + "\n", encoding="utf-8")
        run.say(f"staged {len(jobs)} WT counter-docking jobs in {OUT_STAGE}")
        run.say("run on compute node: python3 run_shard.py --jobs jobs.json --workers 100")


if __name__ == "__main__":
    main()
