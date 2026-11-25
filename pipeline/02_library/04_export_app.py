"""Stage 02, step 4: export the library for the result viewer.

The viewer in ``app/`` is one application with a section per pipeline stage, so
each stage exports its own view data into ``app/public/data/<stage>/`` and
registers itself in ``app/public/data/manifest.json``. Adding a stage to the
viewer is then an export script plus a section component, and no stage has to
know what any other stage shows.

Nothing here computes a result. It reshapes what stage 02 already produced into
what a browser can load, which is why it is an export step and not an analysis
one. The exported files are derived data and are not tracked by git.

Usage::

    uv run python pipeline/02_library/04_export_app.py
"""

from __future__ import annotations

import csv
import json
import shutil
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "src"))

from rdkit import Chem, RDLogger  # noqa: E402

from tfm import paths  # noqa: E402
from tfm.run import Run, fail  # noqa: E402

RDLogger.DisableLog("rdApp.*")

STAGE = "02_library"
SLUG = "library"
LIB_DIR = paths.PROCESSED / "library"
OUT = paths.APP_DATA / SLUG


def read_csv(path: Path) -> list[dict]:
    if not path.exists():
        return []
    with path.open("r", encoding="utf-8") as fh:
        return list(csv.DictReader(fh))


def update_manifest(entry: dict) -> Path:
    """Register this stage in the viewer's manifest, leaving others alone."""
    paths.ensure(paths.APP_DATA)
    manifest_path = paths.APP_DATA / "manifest.json"
    manifest = {"stages": []}
    if manifest_path.exists():
        try:
            manifest = json.loads(manifest_path.read_text(encoding="utf-8"))
        except json.JSONDecodeError:
            pass
    stages = [s for s in manifest.get("stages", []) if s.get("slug") != SLUG]
    stages.append(entry)
    stages.sort(key=lambda s: s.get("order", 99))
    manifest_path.write_text(
        json.dumps({"stages": stages}, indent=2) + "\n", encoding="utf-8"
    )
    return manifest_path


def main() -> None:
    with Run(STAGE, "04_export_app") as run:
        standardised = read_csv(LIB_DIR / "library_standardised.csv")
        geometry = {g["library_id"]: g for g in read_csv(paths.TABLES / "library_geometry.csv")}
        attrition = read_csv(paths.TABLES / "library_attrition.csv")
        detail = read_csv(paths.TABLES / "library_attrition_detail.csv")
        failures = read_csv(paths.TABLES / "library_embedding_failures.csv")
        # The charge a SUBSTANCE is reported as carrying (§3.7.1), which is not
        # the charge of an individual enumerated docking state (§3.2.2). The
        # viewer must show both and label them differently, or it reproduces
        # exactly the conflation 05_reference_charge.py exists to undo.
        reference = {r["parent_chembl_id"]: r
                     for r in read_csv(paths.TABLES / "library_reference_charge.csv")}

        if not standardised:
            fail("no standardised library. Run 02_standardise.py first.")

        sdf_source = LIB_DIR / "library_3d.sdf"

        # Preserve anything another step wrote here (the crystal check), and
        # rewrite only what this step owns. A stale structure file would be
        # worse than a missing one, because it would silently display the wrong
        # molecule, so the sdf directory itself is rebuilt from scratch.
        paths.ensure(OUT)
        if (OUT / "sdf").exists():
            shutil.rmtree(OUT / "sdf")
        paths.ensure(OUT / "sdf")

        written: set[str] = set()
        if not sdf_source.exists():
            run.say(f"NOTE: no 3D structures at {sdf_source.name} yet. The index "
                    "is exported without them;\n      re-run this step after "
                    "03_conformers.py to populate the viewer's structures.")
        else:
            run.say("splitting the 3D library into per-record files")
            supplier = Chem.SDMolSupplier(str(sdf_source), removeHs=False,
                                          sanitize=False)
            for mol in supplier:
                if mol is None:
                    continue
                name = mol.GetProp("_Name") if mol.HasProp("_Name") else None
                if not name:
                    continue
                (OUT / "sdf" / f"{name}.sdf").write_text(
                    Chem.MolToMolBlock(mol, kekulize=False), encoding="utf-8"
                )
                written.add(name)
        run.count("3D structures exported", len(written))

        index = []
        for row in standardised:
            lid = row["library_id"]
            geo = geometry.get(lid, {})
            index.append({
                "id": lid,
                "parent": row["parent_chembl_id"],
                "name": row["pref_name"] or row["parent_chembl_id"],
                "smiles": row["smiles"],
                "inchikey": row["inchikey"],
                "charge": int(row["formal_charge"] or 0),
                "refCharge": (int(reference[row["parent_chembl_id"]]["reference_charge"])
                              if row["parent_chembl_id"] in reference else None),
                "compartmentSensitive": (
                    reference.get(row["parent_chembl_id"], {}).get(
                        "compartment_sensitive") == "1"),
                "heavy": int(row["n_heavy_atoms"] or 0),
                "mw": float(row["molecular_weight"] or 0),
                "pIndex": int(row["protonation_index"] or 0),
                "sIndex": int(row["stereo_index"] or 0),
                "unassigned": int(row["unassigned_stereocentres"] or 0),
                "beyondCap": row["stereo_beyond_cap"] == "1",
                "mergedIds": [x for x in (row.get("merged_chembl_ids") or "").split(";") if x],
                "longest": float(geo["longest_dimension_A"]) if geo.get("longest_dimension_A") else None,
                "has3d": lid in written,
            })

        (OUT / "index.json").write_text(
            json.dumps(index, separators=(",", ":")), encoding="utf-8"
        )
        run.count("library records indexed", len(index))

        substances = {r["parent_chembl_id"] for r in standardised}

        # Which MEDICINES, as opposed to which records, are absent from the
        # screen. A substance is only lost when EVERY one of its records
        # failed to embed: a drug with four stereoisomers of which one fails
        # is still screened, on the other three. Reporting the 26 failed
        # records as 26 missing drugs would overstate the loss by an order of
        # magnitude, and reporting only the record count would hide which
        # drugs cannot be ranked at all.
        by_parent: dict[str, list[dict]] = {}
        for rec in index:
            by_parent.setdefault(rec["parent"], []).append(rec)

        excluded, partial = [], []
        for parent, recs in by_parent.items():
            built = sum(1 for r in recs if r["has3d"])
            entry = {
                "id": parent,
                "name": recs[0]["name"],
                "records": len(recs),
                "built": built,
                "heavy": recs[0]["heavy"],
                "mw": round(recs[0]["mw"], 1),
                "reasons": sorted({f["reason"] for f in failures
                                   if f["library_id"].startswith(parent + "_")}),
            }
            if built == 0:
                excluded.append(entry)
            elif built < len(recs):
                partial.append(entry)
        excluded.sort(key=lambda e: e["name"])
        partial.sort(key=lambda e: e["name"])

        # Written as a table as well as to the viewer: the memoria has to be
        # able to name the drugs it did not screen, and a JSON blob inside
        # the app is not a citable figure.
        paths.ensure(paths.TABLES)
        with (paths.TABLES / "library_excluded_substances.csv").open(
                "w", newline="", encoding="utf-8") as fh:
            w = csv.writer(fh)
            w.writerow(["status", "pref_name", "parent_chembl_id",
                        "records_built", "records_total", "n_heavy_atoms",
                        "molecular_weight", "reasons"])
            for status, group in (("absent", excluded), ("partial", partial)):
                for e in group:
                    w.writerow([status, e["name"], e["id"], e["built"],
                                e["records"], e["heavy"], e["mw"],
                                "; ".join(e["reasons"])])
        run.say(f"\nwritten  {paths.TABLES / 'library_excluded_substances.csv'}")

        run.count("medicines absent from the screen", len(excluded))
        run.count("medicines built in part", len(partial))
        for e in excluded:
            run.say(f"    EXCLUDED  {e['name']:<22s} {e['id']:<16s} "
                    f"0 of {e['records']} records, {e['heavy']} heavy atoms")

        # Substances whose stereocentres exceed the enumeration cap. The
        # library says these are "flagged rather than dropped"; a flag nobody
        # can look up is not a flag, so they are named here and written to a
        # table, exactly as the absent medicines are.
        capped: dict[str, dict] = {}
        for r in index:
            if not r.get("beyondCap"):
                continue
            e = capped.setdefault(r["parent"], {
                "id": r["parent"], "name": r["name"], "records": 0,
                "built": 0, "heavy": r["heavy"], "smiles": r["smiles"]})
            e["records"] += 1
            e["built"] += 1 if r["has3d"] else 0

        capped_list = sorted(capped.values(), key=lambda e: e["name"])
        for e in capped_list:
            e.pop("smiles", None)

        with (paths.TABLES / "library_stereo_capped.csv").open(
                "w", newline="", encoding="utf-8") as fh:
            w = csv.writer(fh)
            w.writerow(["pref_name", "parent_chembl_id", "records_screened",
                        "n_heavy_atoms"])
            for e in capped_list:
                w.writerow([e["name"], e["id"], e["built"], e["heavy"]])
        run.say(f"written  {paths.TABLES / 'library_stereo_capped.csv'}")
        run.count("substances past the stereocentre cap", len(capped_list))

        summary = {
            "substances": len(substances),
            "excludedSubstances": excluded,
            "partialSubstances": partial,
            "stereoCapped": capped_list,
            "records": len(index),
            "with3d": len(written),
            "embeddingFailures": len(failures),
            # The attrition table as written by 02_standardise.py ends at the
            # standardised records, because that is where that stage ends. But
            # a record with no 3D conformer cannot be docked, so stopping
            # there reports a library larger than the one that is actually
            # screened. The conformer step is appended here, where both counts
            # are in hand, and it is the row every later count must agree with.
            "attrition": [
                {"step": ("standardised library records"
                          if a["step"] == "final library records" else a["step"]),
                 "remaining": int(a["remaining"])}
                for a in attrition
            ] + [
                {"step": "3D conformer built (the dockable library)",
                 "remaining": len(written), "final": True},
            ],
            "detail": [
                {"reason": d["reason"], "count": int(d["count"])} for d in detail
            ],
            "failures": [
                {"id": f["library_id"], "name": f["pref_name"], "reason": f["reason"]}
                for f in failures
            ],
        }
        (OUT / "summary.json").write_text(
            json.dumps(summary, indent=2) + "\n", encoding="utf-8"
        )

        manifest = update_manifest({
            "slug": SLUG,
            "order": 2,
            "title": "Drug library",
            "subtitle": "ChEMBL approved drugs, standardised and built in 3D",
            "stage": STAGE,
            "chapter": "3.2",
            "ready": True,
        })

        run.say(f"\nwritten  {OUT / 'index.json'}")
        run.say(f"         {OUT / 'summary.json'}")
        run.say(f"         {OUT / 'sdf'}/  ({len(written)} files)")
        run.say(f"         {manifest}")


if __name__ == "__main__":
    main()
