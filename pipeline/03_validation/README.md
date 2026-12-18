# 03 · Search-region selection and validation

[Workflow](../../docs/README.md) · [Docking settings](../../config/docking.yaml) · [Scoring benchmark](../../results/tables/validation_enrichment_metrics.csv) · [Validation notebook](../../notebooks/colab_dock.ipynb)

Viewer steps 03 and 04 cover separate questions. Region selection asks where to search. Validation asks how reliably a pose or an active compound can be recovered.

## Execution map

| Scripts | Inputs and dependencies | Evidence |
| --- | --- | --- |
| [01](01_prepare_receptors.py), [02](02_selftest_frames.py) | Prepared regions, original coordinates and protonation settings. Run the frame self-test before docking. | Receptor manifest, reversible rotation and ligand containment |
| [03](03_redock.py), [04](04_stage_for_colab.py), [14](14_crossdock.py) | Prepared receptors and reference ligands. The staging script supports a separate compute environment and collection. | Baseline and variant redocking, two cross-docking directions |
| [06](06_split_check.py), [07](07_region_comparison.py), [08](08_region_evidence.py) | Validation poses and processed library. Step 07 uses `--prepare` before external docking and `--compare` after collection. | Split scoring, focused versus merged poses, chain comparisons |
| [09](09_posebusters.py), [05](05_export_app.py) | Completed validation poses and geometric checks. Refresh the export when adding comparisons. | Validation JSON and SDF overlays |
| [11](11_mmgbsa.py), [12](12_scoring_compare.py), [13](13_future_methods.py) | Baseline poses, the validation export and pilot energy calculations. | Static rescoring and cost estimates |
| [15](15_fetch_chembl_actives.py), [17](17_build_enrichment_set.py), [18](18_collect_enrichment.py) | ChEMBL activity snapshot, new benchmark jobs and collected [stage 04](../04_screening/README.md) library scores. | Benchmark membership, scores and metrics |
| [16](16_stage_seed_variance.py), [19](19_collect_seed_variance.py) | A shortlist snapshot and three-seed jobs on a compute host. | Score dispersion across 450 runs |
| [10](10_facts.py) | Existing region, validation, library and screening artefacts. Refresh after upstream changes. | Shared `facts.json` |

## Interpretation

- Pocket Cα RMSDs were 0.77–1.07 Å within dimers and 1.16–2.66 Å between corresponding chains of different structures. The merged region agreed with the focused pose for 3/20 compounds against the 80% criterion.
- Rank-one redocking recovered four of five copies within 2 Å. Ivosidenib missed its deposited orientation. Both cross-docking directions failed.
- [625 benchmark entries](../../results/tables/validation_enrichment_set.csv) yielded [621 scores](../../results/tables/validation_enrichment_scores.csv). Use the scored set for metrics. The three comparisons use 496 matched drugs, 75 measured inactives or all 571 negatives against the same 50 actives.
- The benchmark summary reports BEDROC20 and ROC AUC to three decimals. Use the full-precision values computed from the score rows for rounding. The metric CSV stores four decimals.
- The [repeatability table](../../results/tables/validation_seed_variance.csv) records the ranks at sampling time. Match it to the final screen by parent ID.
