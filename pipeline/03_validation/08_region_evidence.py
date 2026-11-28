"""Stage 03, step 8: gather the evidence behind the region design.

Two decisions rest on measurement rather than argument, and this collects what
each rests on so the viewer can show it.

**A is equivalent to B.** Within a dimer the two copies of the sub-pocket
differ by less than the method can resolve, so docking both asks the same
question twice. The comparison that makes this a claim rather than an
impression is the same measurement applied ACROSS structures, where the
difference is two to three times larger.

**M does not replace the small boxes.** The five reference ligands suggested
it might: M reproduced their crystal poses. Twenty library compounds say
otherwise, and the difference between those two answers is the point. The
reference ligands bind; the library mostly does not, and a compound with no
strongly preferred site settles wherever the search takes it in six times the
volume.

Nothing is computed here that a run has not already produced, except the
superposition table, which is pure geometry and needs no docking.

Usage::

    uv run python pipeline/03_validation/08_region_evidence.py
"""

from __future__ import annotations

import csv
import json
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "src"))

import numpy as np  # noqa: E402

from tfm import paths  # noqa: E402
from tfm.run import Run  # noqa: E402
from tfm.structure import read_cif_atoms  # noqa: E402

STAGE = "03_validation"
OUT = paths.APP_DATA / "validation"
COMPARISON = paths.INTERIM / "docking" / "comparison"


def kabsch(P: np.ndarray, Q: np.ndarray):
    Pc, Qc = P.mean(0), Q.mean(0)
    U, _S, Vt = np.linalg.svd((P - Pc).T @ (Q - Qc))
    d = np.sign(np.linalg.det(Vt.T @ U.T))
    return Vt.T @ np.diag([1, 1, d]) @ U.T, Pc, Qc


def ca_by_chain(entry: str) -> dict:
    out: dict = {}
    for a in read_cif_atoms(paths.RAW / "pdb" / f"{entry}.cif"):
        if a.group == "ATOM" and a.name == "CA" and a.altloc in ("", ".", "A"):
            out.setdefault(a.chain, {})[a.resseq] = np.array([a.x, a.y, a.z])
    return out


def main() -> None:
    with Run(STAGE, "08_region_evidence", config="docking") as run:
        entries = ["6io0", "8t7o", "6u4j"]
        ca = {e: ca_by_chain(e) for e in entries}
        ligands = json.loads(
            (paths.INTERIM / "receptors" / "ligands.json").read_text(encoding="utf-8"))

        # The pocket is defined ONCE, on 6IO0, so every comparison below is
        # over the same residues. Defining it per structure would let the
        # definition move with the thing being measured.
        atoms6 = read_cif_atoms(paths.RAW / "pdb" / "6io0.cif")
        lig6 = np.array([[a.x, a.y, a.z] for a in atoms6
                         if a.resname == ligands["6io0"]["code"]])
        pocket = sorted(r for r, xyz in ca["6io0"]["A"].items()
                        if np.linalg.norm(lig6 - xyz, axis=1).min() < 10)
        shared_pocket = sorted(
            r for r in pocket
            if all(r in ca[e][c] for e in entries for c in ("A", "B") if c in ca[e])
        )

        def compare(e1, c1, e2, c2):
            common = sorted(set(ca[e1][c1]) & set(ca[e2][c2]))
            P = np.array([ca[e1][c1][r] for r in common])
            Q = np.array([ca[e2][c2][r] for r in common])
            R, Pc, Qc = kabsch(P, Q)
            pk = [r for r in pocket if r in ca[e1][c1] and r in ca[e2][c2]]
            Pp = np.array([ca[e1][c1][r] for r in pk])
            Qp = np.array([ca[e2][c2][r] for r in pk])
            Psh = np.array([ca[e1][c1][r] for r in shared_pocket])
            Qsh = np.array([ca[e2][c2][r] for r in shared_pocket])
            return {
                "global": round(float(np.sqrt(
                    ((((P - Pc) @ R.T + Qc) - Q) ** 2).sum(1).mean())), 3),
                "pocket": round(float(np.sqrt(
                    ((((Pp - Pc) @ R.T + Qc) - Qp) ** 2).sum(1).mean())), 3),
                "residues": len(pk),
                "pocketShared": round(float(np.sqrt(
                    ((((Psh - Pc) @ R.T + Qc) - Qsh) ** 2).sum(1).mean())), 3),
                "sharedResidues": len(shared_pocket),
            }

        within, across = [], []
        for e in entries:
            if "A" in ca[e] and "B" in ca[e]:
                r = compare(e, "A", e, "B")
                within.append({"label": f"{e.upper()} A vs B", **r})
        for c in ("A", "B"):
            for a, b in (("6io0", "6u4j"), ("6io0", "8t7o"), ("8t7o", "6u4j")):
                r = compare(a, c, b, c)
                across.append({"label": f"{a.upper()} {c} vs {b.upper()} {c}", **r})

        run.say("A vs B, within one structure")
        for r in within:
            run.say(f"   {r['label']:<22s} pocket {r['pocket']:5.2f} A "
                    f"({r['residues']} res)")
        run.say("\nsame region, across structures")
        for r in across:
            run.say(f"   {r['label']:<22s} pocket {r['pocket']:5.2f} A "
                    f"({r['residues']} res)")

        # The twenty-compound A-versus-M comparison, as it was measured.
        comparison = []
        cpath = paths.TABLES / "validation_region_comparison.csv"
        if cpath.exists():
            with cpath.open(encoding="utf-8") as fh:
                for r in csv.DictReader(fh):
                    comparison.append({
                        "id": r["library_id"], "name": r["name"],
                        "heavy": int(r["heavy_atoms"]),
                        "longestA": (float(r["longest_dimension_A"])
                                     if r.get("longest_dimension_A") else None),
                        "placeableInA": (r.get("placeable_in_A", "True") == "True"),
                        "rmsd": float(r["top_pose_rmsd_A"]),
                        "vinaA": float(r["vina_A"]) if r["vina_A"] else None,
                        "vinaM": float(r["vina_M"]) if r["vina_M"] else None,
                        "cnnA": float(r["cnn_A"]) if r["cnn_A"] else None,
                        "cnnM": float(r["cnn_M"]) if r["cnn_M"] else None,
                        "same": r["same_pose"] == "True",
                    })

        # The reference ligands redocked into M, where 'wrong' turned out to
        # mean 'found the equivalent copy'. This is the other half of the A
        # equals B evidence, and it comes from docking rather than geometry.
        mref = []
        mpath = paths.TABLES / "validation_redock_regionM.csv"
        if mpath.exists():
            with mpath.open(encoding="utf-8") as fh:
                for r in csv.DictReader(fh):
                    mref.append({
                        "entry": r["entry"], "copy": r["copy"],
                        "drug": r["drug"],
                        "rmsd": float(r["top_pose_rmsd_A"]),
                        "best": float(r["best_rmsd_A"]),
                    })

        cfg = run.config.get("region_comparison", {})
        payload = {
            "pocketResidues": len(pocket),
            "sharedPocketResidues": len(shared_pocket),
            "within": within, "across": across,
            "comparison": comparison,
            "accept": cfg.get("accept", {}),
            "mReference": mref,
            # Measured on the same machine, paired per compound, which is the
            # only way the question 'is the big region more expensive' can be
            # answered. It is not.
            "timings": [],
        }
        tpath = paths.INTERIM / "docking" / "validation" / "timings.json"
        if tpath.exists():
            by = {}
            for t in json.loads(tpath.read_text(encoding="utf-8")):
                if t.get("mode") != "dock" or not t.get("ok"):
                    continue
                name = t["job"]
                if name.endswith("_A_poses.sdf"):
                    by.setdefault(name[: -len("_A_poses.sdf")], {})["A"] = t["seconds"]
                elif name.endswith("_M_poses.sdf"):
                    by.setdefault(name[: -len("_M_poses.sdf")], {})["M"] = t["seconds"]
            payload["timings"] = [
                {"id": k, "A": v["A"], "M": v["M"]}
                for k, v in sorted(by.items()) if "A" in v and "M" in v]

        paths.ensure(OUT)
        (OUT / "regions.json").write_text(
            json.dumps(payload, indent=2) + "\n", encoding="utf-8")

        run.count("compounds in the A vs M comparison", len(comparison))
        run.count("paired timings", len(payload["timings"]))
        run.say(f"\nwritten  {OUT / 'regions.json'}")


if __name__ == "__main__":
    main()
