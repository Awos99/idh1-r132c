# Reproducing the study

[Project overview](../README.md) · [Environment](../env/README.md) · [Input sources](../data/README.md) · [Table catalogue](../results/tables/README.md) · [Viewer](../app/README.md)

For copyable commands and checkpoints, use the [replication guide](reproduce.md).

## Choose a starting point

| Goal | Minimum material | First step |
| --- | --- | --- |
| Audit reported counts and cohort membership | Tracked files and Python 3.13.13 | `uv run --no-project --python 3.13.13 tools/check_results.py` |
| Inspect trial evidence for one molecule | Tracked tables | Start with `report_three_axes.csv`, then match the rank and name in `safety_label_statements.csv` and `safety_trial_studies.csv`. |
| Run the interactive viewer | Matching viewer exports, uv, Node.js and npm | [Viewer setup](../app/README.md) |
| Repeat a computation | Matching source snapshots and the upstream artefacts for that step | [Environment and prerequisites](../env/README.md) |

## Dependency order

The six directories group related scripts. The eight viewer steps follow the research questions, from identifying binding regions to selecting candidates for experimental testing. Running every script in filename order would mix experiments and overwrite outputs.

1. Prepare the [three structures](../pipeline/01_receptors/README.md) and [drug library](../pipeline/02_library/README.md). Crystal identity checks use both.
2. Run the [structural checks](../pipeline/03_validation/README.md), choose the three search regions and prepare docking inputs. The measured comparison with the merged region is in [validation_region_comparison.csv](../results/tables/validation_region_comparison.csv).
3. [Plan and collect the screen](../pipeline/04_screening/README.md) through pose scoring. Enrichment uses saved screen scores for library decoys. Run the enrichment analysis before applying its selected consensus. The repeatability check also uses screened compounds.
4. Rank and filter the screen. Preserve flagged compounds and carry the same 100 parent IDs into [safety](../pipeline/05_safety/README.md), tissue properties and the closed wild-type comparison.
5. Produce the [three-axis report](../pipeline/06_report/README.md) and then compute the [orthogonal signals](../pipeline/04_screening/12_orthogonal_signals.py) before selecting the simulation cohort. The earlier unsteered Boltz-2 experiment has its own input list. Matching it by current rank would join different drugs.
6. Analyse the steered run and MD trajectories in [stage 04](../pipeline/04_screening/README.md). Refresh the supplementary exports and run [viewer verification](../app/README.md). The [audit](../app/AUDIT.md) maps the results in each viewer step to the underlying data tables.

## Evidence trail

For example, find amlodipine by `CHEMBL1491`. Its final site rank is 46. Follow the same parent ID through [site filtering](../results/tables/screen_site_rule.csv), [the safety assessment](../results/tables/safety_axis.csv), [the clinical review](../results/tables/report_paediatric_sub12_clinical.csv), [cohort selection](../results/tables/phase2_cohort.csv), [trajectory summary](../results/tables/phase2_md_summary.csv) and [candidate limitations](../results/tables/report_table43_limitations.csv). Its general screen rank and the pose number within a docking run answer different questions.

[Run records](../logs) are appended by UTC day. Find the script header and the relevant run within the file. A single day can include failed, exploratory and superseded runs. For example, the [December wild-type collection](../logs/2026-12-09_04_screening.log) supersedes the earlier counter-docking summary. [Logging code](../src/tfm/run.py) records a configuration hash prefix when the run declares a configuration.

## Publication and archives

See the [release checklist](release.md), [configuration guide](../config/README.md) and [index of earlier iterations](old/README.md).

The [November progress report](old/2026-11-21-progress-report.md), [region decision](old/2026-11-25-three-search-regions.md), [upgrade plan](old/2026-11-30-sota-upgrade-plan.md) and [earlier gap register](old/gaps-2026-12-01.md) explain decisions at their respective dates. The [GPU notes](compute.md) cover external jobs. Use the [current limitations](../KNOWN_GAPS.md) and the committed result tables for the final analysis.
