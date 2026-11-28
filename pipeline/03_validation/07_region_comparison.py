"""Stage 03, step 7: three small boxes, or one region covering the cleft?

Chapter 3 §3.3.2, and the tutor's first question, settled by running both on
the same compounds rather than by argument.

**Why the reference ligands are not enough.** They already say M reproduces
the crystal pose: 0.26 to 0.63 A against the nearest deposited copy, four of
four, with ivosidenib better in M than in its own box. But they are large,
25 to 41 heavy atoms, and they genuinely bind. The library's median longest
dimension is 11.48 A and almost none of it binds. **A small compound in a 36
to 43 A box is the worst case for sampling**, six times the volume at the same
exhaustiveness, and it is untested.

**What is measured.** A library compound has no crystal pose, so correctness
cannot be assessed. Agreement can: if the two regions are interchangeable they
should find the same pose and score it alike. The acceptance thresholds are in
``config/docking.yaml``, written before these numbers exist.

The sample is stratified by size, because size is the variable under
suspicion. Equal numbers from each quintile, so the small end is represented
by design rather than by luck.

Usage::

    uv run python pipeline/03_validation/07_region_comparison.py --prepare
    uv run python pipeline/03_validation/07_region_comparison.py --compare
"""

from __future__ import annotations

import argparse
import csv
import json
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "src"))

import numpy as np  # noqa: E402
from rdkit import Chem  # noqa: E402
from rdkit.Chem import rdMolAlign  # noqa: E402
from scipy.stats import spearmanr  # noqa: E402

from tfm import paths  # noqa: E402
from tfm.frames import box_for_gnina, from_region  # noqa: E402
from tfm.run import Run, fail  # noqa: E402

STAGE = "03_validation"
WORK = paths.INTERIM / "docking" / "comparison"
RECEPTORS = paths.INTERIM / "docking" / "receptors"
JOBS = paths.INTERIM / "docking" / "validation" / "jobs.json"
REGIONS = paths.INTERIM / "receptors" / "regions.json"
LIB = paths.PROCESSED / "library" / "library_3d.sdf"


def pick_sample(cfg, run: Run) -> list[str]:
    """Library ids, stratified by size, deterministic."""
    scfg = cfg["sample"]
    rows = []
    with (paths.TABLES / "library_geometry.csv").open(encoding="utf-8") as fh:
        for r in csv.DictReader(fh):
            if r.get("longest_dimension_A"):
                rows.append((r["library_id"], r["parent_chembl_id"],
                             r["pref_name"], float(r["longest_dimension_A"])))
    if scfg.get("one_record_per_substance"):
        seen, keep = set(), []
        for r in sorted(rows, key=lambda x: x[0]):
            if r[1] in seen:
                continue
            seen.add(r[1])
            keep.append(r)
        rows = keep

    rows.sort(key=lambda x: x[3])
    k = scfg["strata"]
    per = scfg["n_compounds"] // k
    rng = np.random.default_rng(scfg["seed"])
    chosen = []
    edges = np.linspace(0, len(rows), k + 1).astype(int)
    for i in range(k):
        band = rows[edges[i]:edges[i + 1]]
        idx = rng.choice(len(band), size=min(per, len(band)), replace=False)
        picked = [band[j] for j in sorted(idx)]
        chosen += picked
        lo, hi = band[0][3], band[-1][3]
        run.say(f"  stratum {i + 1}: {lo:5.2f} to {hi:5.2f} A, "
                f"{len(band):,} records, took {len(picked)}")
        for _lid, _p, name, d in picked:
            run.say(f"        {name[:34]:<34s} {d:5.2f} A")
    return chosen


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--prepare", action="store_true")
    ap.add_argument("--compare", action="store_true")
    args = ap.parse_args()
    if not (args.prepare or args.compare):
        ap.error("choose --prepare or --compare")

    with Run(STAGE, "07_region_comparison", config="docking") as run:
        cfg = run.config["region_comparison"]
        scoring = run.config["scoring"]
        entry = cfg["entry"]
        regions = {r["region"]: r for r in
                   json.loads(REGIONS.read_text(encoding="utf-8"))["regions"]
                   if r["entry"].lower() == entry}

        if args.prepare:
            paths.ensure(WORK)
            if not LIB.exists():
                fail(f"no library at {LIB}.")
            chosen = pick_sample(cfg, run)
            wanted = {c[0] for c in chosen}

            # One SDF per compound, pulled from the library by identity.
            written = {}
            supplier = Chem.SDMolSupplier(str(LIB), removeHs=False, sanitize=False)
            for mol in supplier:
                if mol is None:
                    continue
                lid = mol.GetProp("_Name").strip()
                if lid not in wanted or lid in written:
                    continue
                out = WORK / f"{lid}.sdf"
                w = Chem.SDWriter(str(out))
                w.write(mol)
                w.close()
                written[lid] = out
            missing = wanted - set(written)
            if missing:
                fail(f"{len(missing)} sampled compound(s) not found in the "
                     f"library SDF: {sorted(missing)[:5]}")

            jobs = json.loads(JOBS.read_text(encoding="utf-8")) \
                if JOBS.exists() else []
            existing = {j["out"] for j in jobs}
            added = 0
            for lid in sorted(written):
                for label in cfg["regions"]:
                    reg = regions[label]
                    out = WORK / f"{lid}_{label}_poses.sdf"
                    rel = str(out.relative_to(paths.ROOT))
                    if rel in existing:
                        continue
                    jobs.append({
                        "mode": "dock", "entry": entry, "copy": lid,
                        "region": label,
                        "receptor": str((RECEPTORS / f"{entry}_{label}.pdb")
                                        .relative_to(paths.ROOT)),
                        "ligand": str(written[lid].relative_to(paths.ROOT)),
                        "out": rel,
                        "box": box_for_gnina(reg),
                        "exhaustiveness": scoring["exhaustiveness"],
                        "num_modes": scoring["num_modes"],
                        "seed": scoring["seed"],
                        "cnn_scoring": scoring["cnn"],
                        "cpu": scoring.get("cpu"),
                    })
                    added += 1
            JOBS.write_text(json.dumps(jobs, indent=2) + "\n", encoding="utf-8")
            run.count("compounds sampled", len(written))
            run.count("jobs appended", added)
            run.say(f"\nwritten  {WORK}/")
            run.say(f"         {JOBS}")
            run.say("\nNext: 04_stage_for_colab.py, run the notebook, bring "
                    "the poses back,\nthen --compare.")
            return

        # ---- compare ----------------------------------------------------
        # Recover compound names and longest dimensions from library tables
        # (gnina does not carry custom SD tags into output pose files).
        meta: dict[str, dict] = {}
        geom_p = paths.TABLES / "library_geometry.csv"
        if geom_p.exists():
            with geom_p.open(encoding="utf-8") as fh:
                for g in csv.DictReader(fh):
                    meta[g["library_id"]] = {
                        "name": g.get("pref_name", ""),
                        "longest_A": (float(g["longest_dimension_A"])
                                      if g.get("longest_dimension_A") else None),
                    }
        std_p = paths.PROCESSED / "library" / "library_standardised.csv"
        if std_p.exists():
            with std_p.open(encoding="utf-8") as fh:
                for s in csv.DictReader(fh):
                    entry_m = meta.setdefault(s["library_id"], {})
                    if not entry_m.get("name"):
                        entry_m["name"] = s.get("pref_name", "")

        a_label, m_label = cfg["regions"]
        side_a = float(regions[a_label].get("side")
                       or min(regions[a_label]["sides"]))
        rows = []
        for a_path in sorted(WORK.glob(f"*_{a_label}_poses.sdf")):
            lid = a_path.name[: -len(f"_{a_label}_poses.sdf")]
            m_path = WORK / f"{lid}_{m_label}_poses.sdf"
            if not m_path.exists():
                continue

            def top(path, label):
                sup = Chem.SDMolSupplier(str(path), removeHs=False, sanitize=True)
                for mol in sup:
                    if mol is None:
                        continue
                    # Out of the region frame before anything is compared.
                    conf = mol.GetConformer()
                    conf.SetPositions(
                        from_region(np.array(conf.GetPositions()), regions[label]))
                    return mol
                return None

            ma, mm = top(a_path, a_label), top(m_path, m_label)
            if ma is None or mm is None:
                continue
            rms = float(rdMolAlign.CalcRMS(Chem.RemoveHs(Chem.Mol(mm)),
                                           Chem.RemoveHs(Chem.Mol(ma))))
            va = float(ma.GetProp("minimizedAffinity")) \
                if ma.HasProp("minimizedAffinity") else None
            vm = float(mm.GetProp("minimizedAffinity")) \
                if mm.HasProp("minimizedAffinity") else None
            ca = float(ma.GetProp("CNNscore")) if ma.HasProp("CNNscore") else None
            cm = float(mm.GetProp("CNNscore")) if mm.HasProp("CNNscore") else None
            m_info = meta.get(lid, {})
            name = (ma.GetProp("pref_name") if ma.HasProp("pref_name") else "") or m_info.get("name", "")
            longest_a = m_info.get("longest_A")
            placeable_a = (longest_a <= side_a) if longest_a is not None else True
            rows.append({
                "library_id": lid,
                "name": name,
                "heavy_atoms": Chem.RemoveHs(ma).GetNumAtoms(),
                "longest_dimension_A": round(longest_a, 2) if longest_a is not None else "",
                f"placeable_in_{a_label}": placeable_a,
                "top_pose_rmsd_A": round(rms, 3),
                f"vina_{a_label}": va, f"vina_{m_label}": vm,
                "delta_vina": round(abs(va - vm), 3) if (va is not None and vm is not None) else "",
                f"cnn_{a_label}": ca, f"cnn_{m_label}": cm,
                "same_pose": rms <= cfg["accept"]["pose_rmsd_A"],
            })

        if not rows:
            fail("no paired results yet. Run the jobs first.")

        paths.ensure(paths.TABLES)
        with (paths.TABLES / "validation_region_comparison.csv").open(
                "w", newline="", encoding="utf-8") as fh:
            w = csv.DictWriter(fh, fieldnames=list(rows[0].keys()))
            w.writeheader()
            w.writerows(rows)

        def summarise(subset: list[dict]) -> tuple[float, float, float]:
            same_s = [r for r in subset if r["same_pose"]]
            frac_s = len(same_s) / len(subset)
            dv_s = [r["delta_vina"] for r in subset if r["delta_vina"] != ""]
            med_s = float(np.median(dv_s)) if dv_s else float("nan")
            paired = [(r[f"vina_{a_label}"], r[f"vina_{m_label}"])
                      for r in subset
                      if r[f"vina_{a_label}"] is not None
                      and r[f"vina_{m_label}"] is not None]
            if len(paired) > 2:
                rho = float(spearmanr([p[0] for p in paired],
                                      [p[1] for p in paired]).statistic)
            else:
                rho = float("nan")
            return frac_s, med_s, rho

        frac, med, corr = summarise(rows)
        placeable_rows = [r for r in rows if r[f"placeable_in_{a_label}"]]
        p_frac, p_med, p_corr = summarise(placeable_rows)

        run.say(f"\n{'compound':<34s} {'heavy':>6s} {'len A':>6s} {'top-pose RMSD':>14s} "
                f"{'d Vina':>8s}")
        for r in sorted(rows, key=lambda x: x["heavy_atoms"]):
            flag = "" if r[f"placeable_in_{a_label}"] else " [>side A]"
            run.say(f"  {str(r['name'])[:32]:<32s} {r['heavy_atoms']:>6d} "
                    f"{str(r['longest_dimension_A']):>6s} "
                    f"{r['top_pose_rmsd_A']:>14.2f} "
                    f"{r['delta_vina'] if r['delta_vina'] != '' else 0:>8} "
                    f"{'same' if r['same_pose'] else 'DIFFERENT'}{flag}")

        acc = cfg["accept"]
        checks = [
            ("same top pose", frac, acc["fraction_within_pose_rmsd"], frac >= acc["fraction_within_pose_rmsd"]),
            ("median |d Vina| (kcal/mol)", med, acc["median_abs_delta_vina_kcal"], med <= acc["median_abs_delta_vina_kcal"]),
            ("rank correlation (Spearman)", corr, acc["min_rank_correlation"], corr >= acc["min_rank_correlation"]),
        ]
        run.say("")
        for name, got, want, ok in checks:
            run.say(f"  {name:<30s} {got:8.3f}   threshold {want:6.3f}   "
                    f"[{'ok' if ok else 'FAILS'}]")
        if len(placeable_rows) < len(rows):
            run.say(f"\n  placeable-in-{a_label} subset ({len(placeable_rows)}/{len(rows)}, "
                    f"longest <= {side_a:.2f} A): same {p_frac:.3f}, "
                    f"median |d Vina| {p_med:.3f} kcal/mol, Spearman {p_corr:.3f}")

        run.count("compounds compared", len(rows))
        run.say(f"\nwritten  {paths.TABLES / 'validation_region_comparison.csv'}")
        if all(c[3] for c in checks):
            run.say(f"\nRegion {m_label} reproduces region {a_label} on this "
                    "sample. One region covering the\ncleft can replace the "
                    "small boxes, at the cost of needing the pose rule to say\n"
                    "which subunit a pose is in.")
        else:
            run.say(f"\nRegion {m_label} does NOT reproduce region {a_label} "
                    "on this sample. The small boxes\nare doing work the "
                    "merged region does not. Which compounds disagree, and at\n"
                    "what size, is in the table.")


if __name__ == "__main__":
    main()
