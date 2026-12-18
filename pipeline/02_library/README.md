# 02 · Approved-drug library

[Workflow](../../docs/README.md) · [Library configuration](../../config/library.yaml) · [ChEMBL snapshot](../../data/raw/chembl/PROVENANCE.md) · [Attrition](../../results/tables/library_attrition.csv)

Viewer step 02 distinguishes parent drugs from the forms generated for docking. ChEMBL 37 supplied 4,225 records with `max_phase = 4`. Standardisation and deduplication retained 2,114 parents. The approval filter reflects the source snapshot, including records that may carry withdrawal flags.

| Step | Purpose | Output to inspect |
| --- | --- | --- |
| [01](01_fetch.py) | Verify or retrieve the ChEMBL extract. A missing cache triggers a network request. | `data/raw/chembl/` and provenance |
| [02](02_standardise.py) | Standardise, deduplicate and enumerate protonation and stereochemical forms. | `library_attrition.csv` and `library_excluded.csv` |
| [03](03_conformers.py) | Generate coordinates and record failures. | `library_geometry.csv` and the processed SDF |
| [05](05_reference_charge.py) | Estimate one reporting charge per parent at pH 7.1. | `library_reference_charge.csv` |
| [04](04_export_app.py) | Build the viewer index, summary and molecular files. | `app/public/data/library/` |
| [06](06_crystal_check.py) | Compare identity, stereochemistry and conformations against deposited reference drugs from stage 01. | `library_crystal_check.csv` and viewer overlays |

Run each script with `uv run --frozen python pipeline/02_library/<filename>` in the order above. Use the existing snapshot to reproduce the published counts. Keep refreshes and partial test runs in a separate copy because outputs share filenames.

## Reading the counts

Of 5,407 enumerated forms, 5,381 acquired 3D coordinates. The [26 failures](../../results/tables/library_embedding_failures.csv) affected 13 parents, three completely and ten partially. This leaves 2,111 parents with coordinates. Regional size checks reduced the docked set to 2,066.

Join forms by `library_id` and substances by `parent_chembl_id`. A winning docked form can carry a different charge from the reported parent. Use the separate sensitivity analysis when comparing charge assumptions.
