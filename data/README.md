# Data sources and provenance

[Workflow](../docs/README.md) · [Table catalogue](../results/tables/README.md) · [Run records](../logs/README.md)

Each source below has a local provenance record. Follow those records for retrieval dates, queries, file digests where recorded, and source-specific notices. They describe the thesis snapshot. A fresh query can give different results.

| Source | Study use | Local record |
| --- | --- | --- |
| RCSB PDB | 6IO0, 6U4J and 8T7O coordinates | [Mutant structures](raw/pdb/PROVENANCE.md) |
| RCSB PDB | Ligand bond-order templates | [Chemical components](raw/ccd/PROVENANCE.md) |
| RCSB PDB | 1T0L closed wild-type comparison | [Wild type](raw/pdb_wt/PROVENANCE.md) |
| ChEMBL 37 | Approved-drug library | [Molecule extract](raw/chembl/PROVENANCE.md) |
| ChEMBL 37 | IDH1 biochemical activities | [Benchmark](raw/chembl_idh1_actives/PROVENANCE.md) |
| ChEMBL | Trial search names | [Synonyms](raw/chembl_synonyms/PROVENANCE.md) |
| openFDA | Prescribing information | [Label retrieval](raw/openfda/PROVENANCE.md) |
| ClinicalTrials.gov | Intervention and age evidence | [Registry retrieval](raw/clinicaltrials/PROVENANCE.md) |
| European Medicines Agency | Centrally assessed medicines | [EMA report](raw/ema/PROVENANCE.md) |

## Storage and reuse

- `raw/` holds immutable source snapshots. Git tracks their provenance documents. Preserve the originals and verify digests before reproducing a run.
- `interim/` holds working files, external job packages, returned poses and trajectories. `processed/` holds derived inputs such as the 3D library. Both are excluded from Git.
- `results/tables/` and `logs/` are tracked. `app/public/data/` contains generated exports excluded from `main`. A reviewed snapshot ships with the website on `gh-pages`. Treat any files placed there as visible to anyone accessing a deployed viewer.
- The [viewer acknowledgements](../app/public/sources.html) list the data sources and software notices. The provenance records identify ChEMBL’s CC BY-SA 3.0 and the PDB’s CC0 notices. Preserve original attribution, regulatory disclaimers and source notices. Check the terms for each derived table and any proposed downloadable archive before distributing it.
- Older provenance entries refer to the original script names. The current ChEMBL entry point is [01_fetch.py](../pipeline/02_library/01_fetch.py). The archived mutant PDB download script is absent. See [stage 01](../pipeline/01_receptors/README.md) for the required files.
