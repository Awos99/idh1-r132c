"""Stage 02, step 3: build one 3D conformer per library record.

Chapter 3 §3.2.2, the conformer and embedding-failure rows. Reads the
standardised library and writes 3D structures plus the per-compound geometry
that later stages need.

**Why one conformer is enough, and where it is not.** Vina re-samples every
acyclic torsion during docking, so the input conformer is not a starting
geometry in any meaningful sense. It does *not* sample ring conformations, so a
ring-flexible compound enters the screen as a single pucker. That is a declared
limitation, not an oversight.

**Embedding failures are named, not dropped.** The earlier run lost 64
compounds to failed embedding and they were not a random sample: roughly equal
numbers of large macrocycles, which belong in the size tail, and compact
bridged polycyclics, which belong near the median. A silently shortened
denominator would bias the size statistics in both directions at once, so
failures are retried with random coordinates and whatever still fails is listed
by name.

**Parallel, and still deterministic.** Embedding dominates the runtime, so the
records are spread over worker processes. Each record is embedded from a fixed
seed and depends on nothing but its own SMILES, and results are reassembled in
input order, so the output does not depend on how many cores ran it. Verify
this if the parallel code is ever changed: a conformer set that moves with the
worker count would make every downstream distance irreproducible.

Outputs:

- ``data/processed/library/library_3d.sdf``      one conformer per record
- ``results/tables/library_geometry.csv``        heavy atoms, longest dimension
- ``results/tables/library_embedding_failures.csv``

Usage::

    uv run python pipeline/02_library/03_conformers.py
    uv run python pipeline/02_library/03_conformers.py --limit 100
    uv run python pipeline/02_library/03_conformers.py --workers 1   # serial
"""

from __future__ import annotations

import argparse
import csv
import os
import signal
import sys
import time
from multiprocessing import Pool
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "src"))

import numpy as np  # noqa: E402
from rdkit import Chem, RDLogger  # noqa: E402
from rdkit.Chem import AllChem  # noqa: E402

from tfm import paths  # noqa: E402
from tfm.run import Run, fail  # noqa: E402

RDLogger.DisableLog("rdApp.*")

STAGE = "02_library"
LIB_DIR = paths.PROCESSED / "library"
STANDARDISED = LIB_DIR / "library_standardised.csv"

#: Set once per worker by the initialiser, so the config is not pickled with
#: every task.
_CFG: dict = {}


def _init_worker(cfg: dict) -> None:
    global _CFG
    _CFG = cfg
    RDLogger.DisableLog("rdApp.*")


def longest_dimension(mol: Chem.Mol, conf_id: int = 0) -> float:
    """Largest heavy-atom to heavy-atom separation, in Angstrom.

    This is the quantity the search-region sizing depends on, so it is measured
    on the conformer that is actually written out, not on an average.
    """
    conf = mol.GetConformer(conf_id)
    heavy = [a.GetIdx() for a in mol.GetAtoms() if a.GetAtomicNum() > 1]
    if len(heavy) < 2:
        return 0.0
    coords = np.array([list(conf.GetAtomPosition(i)) for i in heavy])
    diff = coords[:, None, :] - coords[None, :, :]
    return float(np.sqrt((diff ** 2).sum(-1)).max())


def _embed(mol: Chem.Mol, cfg: dict, random_coords: bool):
    params = AllChem.ETKDGv3()
    params.randomSeed = cfg["seed"]
    params.pruneRmsThresh = cfg["prune_rms"]
    params.useRandomCoords = random_coords
    if random_coords:
        params.maxIterations = cfg["retry_failures"]["max_attempts"]

    molh = Chem.AddHs(mol)
    ids = AllChem.EmbedMultipleConfs(molh, numConfs=cfg["n_conformers"], params=params)
    if len(ids) == 0:
        return None, "embedding produced no conformer"

    note = ""
    try:
        results = AllChem.MMFFOptimizeMoleculeConfs(molh, maxIters=cfg["max_iterations"])
        if all(converged == -1 for converged, _ in results):
            energies = [0.0] * len(ids)
            note = "MMFF parameters unavailable; conformers unoptimised"
        else:
            energies = [float("inf") if converged == -1 else e
                        for converged, e in results]
            if any(converged != 0 for converged, _ in results):
                note = "MMFF did not fully converge for some conformers"
    except Exception:
        energies = [0.0] * len(ids)
        note = "MMFF parameters unavailable; conformers unoptimised"

    best_id = list(ids)[int(np.argmin(energies))]
    keeper = Chem.Mol(molh)
    keeper.RemoveAllConformers()
    keeper.AddConformer(molh.GetConformer(best_id), assignId=True)
    return keeper, note


class _Timeout(Exception):
    pass


def _alarm(_signum, _frame):
    raise _Timeout()


def build(indexed: tuple[int, dict]) -> dict:
    """Embed one record. Runs in a worker process; returns plain data only.

    The index travels with the record so that results can be reassembled in
    input order even when they are consumed out of order. That matters: the
    progress counter has to reflect work actually finished, and an ordered
    consumer hides a slow molecule behind the chunk it sits in.

    Each record is also given a wall-clock budget. Without one, a single
    pathological molecule in the random-coordinate retry runs unbounded, and
    the whole run appears hung while it is in fact still working. A molecule
    that exceeds the budget is recorded as a named failure, which is the same
    treatment every other embedding failure gets.
    """
    index, row = indexed
    cfg = _CFG
    out = {"index": index, "library_id": row["library_id"],
           "pref_name": row["pref_name"],
           # Carried out of the worker so a failure row can say how long the
           # record was actually given, rather than leaving that only in the
           # prose of the reason.
           "timeout_s": int(cfg.get("per_molecule_timeout_s", 120))}

    mol = Chem.MolFromSmiles(row["smiles"])
    if mol is None:
        return {**out, "ok": False, "reason": "RDKit cannot parse the SMILES"}

    budget = int(cfg.get("per_molecule_timeout_s", 120))
    signal.signal(signal.SIGALRM, _alarm)
    signal.alarm(budget)
    try:
        built, note = _embed(mol, cfg, random_coords=False)
        recovered = False
        if built is None and cfg["retry_failures"]["use_random_coords"]:
            built, note = _embed(mol, cfg, random_coords=True)
            if built is not None:
                recovered = True
                note = (note + "; " if note else "") + "recovered with random coordinates"
    except _Timeout:
        return {**out, "ok": False,
                "reason": f"embedding exceeded {budget}s and was abandoned"}
    finally:
        signal.alarm(0)

    if built is None:
        return {**out, "ok": False, "reason": note or "embedding failed"}

    for key in ("parent_chembl_id", "pref_name", "inchikey", "formal_charge",
                "protonation_index", "stereo_index"):
        built.SetProp(key, str(row.get(key, "")))
    built.SetProp("_Name", row["library_id"])

    import io
    buf = io.StringIO()
    with Chem.SDWriter(buf) as w:
        w.SetKekulize(False)
        w.write(built)
    sdf_block = buf.getvalue()
    if sdf_block.endswith("$$$$\n"):
        sdf_block = sdf_block[:-len("$$$$\n")]

    return {
        **out,
        "ok": True,
        "recovered": recovered,
        "note": note,
        "molblock": sdf_block,
        "longest_dimension_A": round(longest_dimension(built), 3),
        "parent_chembl_id": row["parent_chembl_id"],
        "n_heavy_atoms": row["n_heavy_atoms"],
        "molecular_weight": row["molecular_weight"],
        "formal_charge": row["formal_charge"],
    }


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--limit", type=int, default=None)
    parser.add_argument("--workers", type=int, default=max(1, (os.cpu_count() or 2) - 1),
                        help="worker processes; 1 runs serially")
    parser.add_argument("--timeout", type=int, default=None,
                        help="override the per-molecule budget, in seconds")
    parser.add_argument("--retry-failed", action="store_true",
                        help="rebuild ONLY the records that have no conformer, "
                             "merging the result into the existing library. "
                             "Use with a larger --timeout: every failure so "
                             "far has been a timeout rather than a refusal, "
                             "so the budget is the thing to change.")
    args = parser.parse_args()

    with Run(STAGE, "03_conformers", config="library") as run:
        cfg = run.config["conformers"]
        if not STANDARDISED.exists():
            fail(f"no standardised library at {STANDARDISED}. Run 02_standardise.py.")

        with STANDARDISED.open("r", encoding="utf-8") as fh:
            rows = list(csv.DictReader(fh))
        all_rows = rows
        if args.limit:
            rows = rows[: args.limit]
            run.say(f"LIMIT {args.limit}: this is a test run, not a library")

        if args.timeout:
            cfg = dict(cfg, per_molecule_timeout_s=args.timeout)
            run.say(f"TIMEOUT overridden to {args.timeout}s "
                    f"(config says {run.config['conformers']['per_molecule_timeout_s']}s)")

        # Rebuild only what has no conformer, and merge rather than replace.
        # Every failure so far has been a timeout, which means the molecule
        # was not refused but abandoned, so the budget is the variable to
        # change. Rerunning the whole library to recover a handful of records
        # would cost 80 minutes and re-derive 5,381 structures that are
        # already correct and already hashed.
        carried: list[str] = []
        if args.retry_failed:
            prior = paths.TABLES / "library_embedding_failures.csv"
            if not prior.exists():
                fail(f"no failure table at {prior}. Run the full build first.")
            with prior.open("r", encoding="utf-8") as fh:
                wanted = {r["library_id"] for r in csv.DictReader(fh)}
            sdf_existing = LIB_DIR / "library_3d.sdf"
            if not sdf_existing.exists():
                fail(f"no library at {sdf_existing} to merge into.")
            blocks = sdf_existing.read_text(encoding="utf-8").split("$$$$\n")
            # Keyed by library_id, which is the first line of a molblock, so
            # the merge is by identity rather than by position. Matching on
            # position would silently misalign if one record moved.
            carried_by_id = {b.strip().split("\n", 1)[0].strip(): b + "$$$$\n"
                             for b in blocks if b.strip()}
            carried = list(carried_by_id)
            rows = [r for r in rows if r["library_id"] in wanted]
            run.say(f"RETRY: {len(rows)} record(s) with no conformer, "
                    f"merging into {len(carried)} already built")
            if not rows:
                fail("nothing to retry: every record already has a conformer.")

        run.say(f"{cfg['n_conformers']} conformers by {cfg['method']}, "
                f"{cfg['forcefield']} ({cfg['max_iterations']} iterations), "
                f"seed {cfg['seed']:#x}, keeping the {cfg['keep'].replace('_', ' ')}")
        run.say(f"{args.workers} worker process(es); results reassembled in input order")
        run.say("")

        paths.ensure(LIB_DIR, paths.TABLES)

        tasks = list(enumerate(rows))
        started = time.time()

        if args.workers == 1:
            _init_worker(cfg)
            results = [build(t) for t in tasks]
        else:
            results = []
            # imap_unordered, deliberately: the counter then reports work that
            # has actually finished. With an ordered consumer one slow molecule
            # stalls the counter while the other workers carry on, which reads
            # exactly like a hang and is not one. Order is restored below from
            # the index each result carries, so the output is unchanged.
            with Pool(args.workers, initializer=_init_worker, initargs=(cfg,)) as pool:
                for i, res in enumerate(pool.imap_unordered(build, tasks, chunksize=4), 1):
                    results.append(res)
                    if i % 200 == 0:
                        bad = sum(1 for r in results if not r["ok"])
                        rate = i / max(time.time() - started, 1e-9)
                        eta = (len(tasks) - i) / rate if rate else 0
                        run.say(f"    {i}/{len(tasks)}  ({bad} failures)  "
                                f"{rate:.1f}/s  eta {eta/60:.1f} min")

        results.sort(key=lambda r: r["index"])

        sdf_path = LIB_DIR / "library_3d.sdf"
        geometry: list[dict] = []
        failures: list[dict] = []
        retried = notes = 0

        new_blocks, new_geom = {}, {}
        for res in results:
            if not res["ok"]:
                failures.append({
                    "library_id": res["library_id"],
                    "pref_name": res["pref_name"],
                    "reason": res["reason"],
                    # The budget this record was actually given, as a column
                    # rather than only inside the sentence. A retry run at a
                    # short timeout produces the same rows as a long one, and
                    # with the number buried in prose the two are
                    # indistinguishable at a glance: a 1-second test reads as
                    # the same evidence as a 900-second one.
                    "timeout_s": res.get("timeout_s", ""),
                })
                continue
            new_blocks[res["library_id"]] = res["molblock"] + "$$$$\n"
            retried += int(res["recovered"])
            notes += int(bool(res["note"]))
            new_geom[res["library_id"]] = {
                    "library_id": res["library_id"],
                    "parent_chembl_id": res["parent_chembl_id"],
                    "pref_name": res["pref_name"],
                    "n_heavy_atoms": res["n_heavy_atoms"],
                    "molecular_weight": res["molecular_weight"],
                    "formal_charge": res["formal_charge"],
                "longest_dimension_A": res["longest_dimension_A"],
                "note": res["note"],
            }

        if args.retry_failed:
            # Carry forward everything that was already built, and carry
            # forward the failures that this run did not attempt, so the
            # failure table stays a complete account rather than a record of
            # the last attempt only.
            prior_geom = {}
            gpath = paths.TABLES / "library_geometry.csv"
            if gpath.exists():
                with gpath.open("r", encoding="utf-8") as fh:
                    # Coerced back to numbers. csv.DictReader yields strings,
                    # and mixing them with this run's floats gives a geometry
                    # table that writes correctly and then fails the moment a
                    # percentile is taken from it.
                    prior_geom = {}
                    for r in csv.DictReader(fh):
                        for k in ("n_heavy_atoms", "molecular_weight",
                                  "formal_charge", "longest_dimension_A"):
                            if r.get(k) not in (None, ""):
                                r[k] = (int(r[k]) if k in ("n_heavy_atoms",
                                                           "formal_charge")
                                        else float(r[k]))
                        prior_geom[r["library_id"]] = r
                    # Carried-forward rows count toward the summary too, or a
                    # retry reports a library with no force-field notes and no
                    # recoveries, which is a description of this run and not of
                    # the library.
                    retried += sum(1 for r in prior_geom.values()
                                   if "recovered with random coordinates" in str(r.get("note", "")))
                    notes += sum(1 for r in prior_geom.values()
                                 if r.get("note"))
            merged_blocks = dict(carried_by_id)
            merged_blocks.update(new_blocks)
            merged_geom = dict(prior_geom)
            merged_geom.update(new_geom)
        else:
            merged_blocks, merged_geom = new_blocks, new_geom

        # Written in standardised-library order, by identity, so a retry run
        # produces the same file a full run would.
        order = [r["library_id"] for r in all_rows]
        with sdf_path.open("w", encoding="utf-8") as sdf:
            for lid in order:
                if lid in merged_blocks:
                    sdf.write(merged_blocks[lid])
        geometry = [merged_geom[lid] for lid in order if lid in merged_geom]

        with (paths.TABLES / "library_geometry.csv").open("w", newline="", encoding="utf-8") as fh:
            w = csv.DictWriter(fh, fieldnames=list(geometry[0].keys()) if geometry else ["library_id"])
            w.writeheader()
            w.writerows(geometry)

        with (paths.TABLES / "library_embedding_failures.csv").open("w", newline="", encoding="utf-8") as fh:
            w = csv.DictWriter(
                fh, fieldnames=["library_id", "pref_name", "reason", "timeout_s"])
            w.writeheader()
            w.writerows(failures)

        run.say("")
        run.count("records in", len(rows))
        run.count("conformers written", len(geometry))
        run.count("recovered by retry with random coordinates", retried)
        run.count("embedding failures remaining", len(failures))
        run.count("conformers carrying a force-field note", notes)

        if geometry:
            dims = np.array([float(g["longest_dimension_A"]) for g in geometry
                             if g.get("longest_dimension_A") not in (None, "")],
                            dtype=float)
            run.say("\nlongest heavy-atom dimension, Angstrom")
            for label, value in [("median", np.median(dims)), ("p90", np.percentile(dims, 90)),
                                 ("p95", np.percentile(dims, 95)), ("max", dims.max())]:
                run.say(f"  {label:>8}  {value:8.2f}")
            run.say("\np95 is a floor, not an estimate: the embedding failures are "
                    "not a random sample,\nand recovering them can only move it.")

        run.say(f"\nwritten  {sdf_path}")


if __name__ == "__main__":
    main()
