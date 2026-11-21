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
        energies = [e for _converged, e in results]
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
           "pref_name": row["pref_name"]}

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

    return {
        **out,
        "ok": True,
        "recovered": recovered,
        "note": note,
        "molblock": Chem.MolToMolBlock(built, kekulize=False),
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
    args = parser.parse_args()

    with Run(STAGE, "03_conformers", config="library") as run:
        cfg = run.config["conformers"]
        if not STANDARDISED.exists():
            fail(f"no standardised library at {STANDARDISED}. Run 02_standardise.py.")

        with STANDARDISED.open("r", encoding="utf-8") as fh:
            rows = list(csv.DictReader(fh))
        if args.limit:
            rows = rows[: args.limit]
            run.say(f"LIMIT {args.limit}: this is a test run, not a library")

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

        with sdf_path.open("w", encoding="utf-8") as sdf:
            for res in results:
                if not res["ok"]:
                    failures.append({
                        "library_id": res["library_id"],
                        "pref_name": res["pref_name"],
                        "reason": res["reason"],
                    })
                    continue
                sdf.write(res["molblock"])
                sdf.write("$$$$\n")
                retried += int(res["recovered"])
                notes += int(bool(res["note"]))
                geometry.append({
                    "library_id": res["library_id"],
                    "parent_chembl_id": res["parent_chembl_id"],
                    "pref_name": res["pref_name"],
                    "n_heavy_atoms": res["n_heavy_atoms"],
                    "molecular_weight": res["molecular_weight"],
                    "formal_charge": res["formal_charge"],
                    "longest_dimension_A": res["longest_dimension_A"],
                    "note": res["note"],
                })

        with (paths.TABLES / "library_geometry.csv").open("w", newline="", encoding="utf-8") as fh:
            w = csv.DictWriter(fh, fieldnames=list(geometry[0].keys()) if geometry else ["library_id"])
            w.writeheader()
            w.writerows(geometry)

        with (paths.TABLES / "library_embedding_failures.csv").open("w", newline="", encoding="utf-8") as fh:
            w = csv.DictWriter(fh, fieldnames=["library_id", "pref_name", "reason"])
            w.writeheader()
            w.writerows(failures)

        run.say("")
        run.count("records in", len(rows))
        run.count("conformers written", len(geometry))
        run.count("recovered by retry with random coordinates", retried)
        run.count("embedding failures remaining", len(failures))
        run.count("conformers carrying a force-field note", notes)

        if geometry:
            dims = np.array([g["longest_dimension_A"] for g in geometry])
            run.say("\nlongest heavy-atom dimension, Angstrom")
            for label, value in [("median", np.median(dims)), ("p90", np.percentile(dims, 90)),
                                 ("p95", np.percentile(dims, 95)), ("max", dims.max())]:
                run.say(f"  {label:>8}  {value:8.2f}")
            run.say("\np95 is a floor, not an estimate: the embedding failures are "
                    "not a random sample,\nand recovering them can only move it.")

        run.say(f"\nwritten  {sdf_path}")


if __name__ == "__main__":
    main()
