# 06 · Three-axis report and final hypotheses

[Workflow](../../docs/README.md) · [Report settings](../../config/report.yaml) · [Viewer setup](../../app/README.md) · [Earlier report design](old/2026-12-03.md)

Viewer step 08 covers thesis §§3.6, 3.9 and 4.6. Binding predictions, tissue descriptors and paediatric evidence remain distinct. The stage also supplies inputs to the simulation cohort, so it runs in two passes.

## Before selecting the MD cohort

1. [01_tissue_properties.py](01_tissue_properties.py) derives physicochemical descriptors, charge classes and Cys269 proximity for the shortlisted poses. The [tissue table](../../results/tables/report_tissue_properties.csv) describes properties relevant to transport. It cannot establish cartilage exposure.
2. [02_hypothesis_set.py](02_hypothesis_set.py) joins site, tissue, regulatory, trial and available earlier Boltz-2 results. It reads cached FDA records and the clinical annotations in `config/report.yaml`. Outputs include [100 joined records](../../results/tables/report_three_axes.csv), [20 under-12 reviews](../../results/tables/report_paediatric_sub12_clinical.csv) and `report/report.json`.
3. Return to [stage 04](../04_screening/README.md) for orthogonal signals, selection and simulation. The under-12 review groups four as chronic use plausible under the study criteria, ten with major caveats, five as acute or procedural, and one without corroborating registry studies.

## After simulation

- [04_export_phase1_app.py](04_export_phase1_app.py) writes supplementary benchmark, screening, safety, Boltz-2 and limitation data. It updates protocol metadata on an existing MD export. Generate the trajectory data with stage 04 step 22 first.
- [05_generate_thesis_figures.py](05_generate_thesis_figures.py) writes TikZ sources to the sibling thesis directory `00 - TFM/figures/src/`. It assumes the author's workspace layout. This is optional for the viewer.
- [06_check_viewer.py](06_check_viewer.py) checks exported records against the CSVs, including ChEMBL IDs, ordering, trajectories, receptor assets and clinical annotations. Run `npm run verify` from `app/`.

## Reconstruct Table 4.3

Filter [MD summaries](../../results/tables/phase2_md_summary.csv) to `stability_tier = stable` and exclude `approved_control`. Group `secondary_paediatric_sub12` as Track A (two) and `primary_blind_go2` as Track B (eleven). Join [limitations](../../results/tables/report_table43_limitations.csv) by `parent_chembl_id`. These short annotations were transcribed from the thesis and require editorial review if the candidate set changes.

The [CSV check](../../tools/check_results.py) verifies this membership without any viewer exports. The [viewer audit](../../app/AUDIT.md) records the table comparison.
