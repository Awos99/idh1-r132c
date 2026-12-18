# IDH1 R132C viewer audit, 18 December 2026

The viewer reports two paediatric research hypotheses and eleven oral candidates selected independently of paediatric evidence. This audit connects each stage to its underlying tables. See [viewer setup](README.md) for export requirements and the [earlier comparison](old/2026-12-17-comparison.md) for prior corrections.

## Eight-stage comparison

Principal inputs below are CSV files in `results/tables`. The viewer exposes the corresponding JSON files through **Data sources** in each stage.

| Viewer stage | Checks and findings | Principal tables |
| --- | --- | --- |
| 01 · Protein | 6IO0 is R132C. 6U4J and 8T7O are R132H proxies. Three dimers at pH 7.1 give 12 candidate boxes. Residue 132 exclusion applies to the focused regions. | `receptor_regions` |
| 02 · Library | 4,225 records, 2,114 parents, 5,407 enumerated forms. 5,381 forms cover 2,111 parents. Of 26 failed forms, three parents were lost entirely and ten partially. | `library_attrition`, `library_geometry` |
| 03 · Search | M agreed in 3 of 20 cases against an 80% threshold. Screening 6IO0 A, 6U4J A and 8T7O X gave 15,190 runs. | `validation_region_comparison`, `screen_plan` |
| 04 · Accuracy | Redocking recovered 4/5 copies and 2/3 drugs. Both cross-docking directions failed. The benchmark scored 50 actives, 496 decoys and 75 inactives. Consensus EF1% was 10.92× for matched decoys and 12.42× for all negatives. | `validation_redock`, `validation_crossdock`, `validation_enrichment_metrics`, `validation_seed_variance` |
| 05 · Screening | 2,066 docked → 400 checked → 399 geometrically valid → 375 allosteric → 369 above contact floor → 100 shortlisted, including 13 flagged. Closed 1T0L median penalties were +0.3442 CNNscore and +22.64 kcal/mol Vina. Positive Vina values for 92/100 indicate steric exclusion in this conformation. Biological selectivity remains unproven. | `screen_ranking`, `screen_site_rule`, `screen_wt_counterdock` |
| 06 · Paediatric evidence | FDA matches for 72 compounds, 374 label sections, 1,122 study records and 44 EMA matches. Of 20 with use below 12, 4 were Tier 1, 10 Tier 2, 5 acute and 1 without registry support. | `safety_axis`, `safety_label_statements`, `safety_trial_studies`, `safety_ema_status` |
| 07 · Boltz-2 and MD | Steered geometry passed for 7/23 before relaxation and 23/23 afterwards. The 22 simulations yielded 15 stable, 5 moderate drift and 2 unstable. Verified 2,200 displayed time points. MM-GBSA used 30 snapshots per compound. | `boltz_steered_ablation`, `phase2_cohort`, `phase2_md_summary`, `phase2_md_timeseries` |
| 08 · Candidates | The stable set comprises two controls, amlodipine and valacyclovir in Track A and eleven blind oral candidates in Track B. All 13 candidates have individual evidence limitations. These remain research hypotheses. | `report_three_axes`, `report_paediatric_sub12_clinical`, `report_table43_limitations`, `phase2_md_summary` |

The comparison covered all 22 trajectories and all 13 candidates. Ranks, RMSD and energy values agreed within rounding, as did the checked ligand efficiencies, hydrogen-bond counts, charges, cLogP values and study counts.

## Data flow and repeatable checks

The React app reads generated files in `app/public/data`, including molecular structures for the 3D views. Its stage summaries, candidate lists, trial records and plotted results use those exports. UI labels, explanatory text and descriptions of fixed study methods remain in source. The candidate limitations in `report_table43_limitations.csv` are linked by parent ChEMBL ID. Review those notes whenever the candidate set or its supporting evidence changes.

From `app/`, run `npm run verify` to compare key fields, counts and joins with the CSVs. The same check runs before `npm run build`. To refresh the shared facts and supplementary viewer exports from the existing stage outputs, run the following from the repository root.

```sh
uv run python pipeline/03_validation/10_facts.py
uv run python pipeline/06_report/04_export_phase1_app.py
cd app
npm run build
```

These commands assume the individual stage exports already exist. Changes to stage data require regenerating the affected stage exports first. The check covers key CSV fields and joins. It does not validate every 3D asset or rerun scientific simulations.

## Interface checks

- Checked the eight guides and 24 substeps at 1340 × 950 and 390 × 844. Tested deep links, browser history, the candidate dialog, search-box controls and dark mode. The original measurements and candidate caveats match the earlier snapshot. The additional explanations use the same parent IDs.

- Walked all eight stages at 1366 × 900 and 390 × 844. Main content stayed within the phone viewport across the main tabs, with wide tables scrolling locally.
- Tested the stage selector, the 13-row proximity filter, the evidence search, the expanded screening diagnostics and the amlodipine, valacyclovir and bosutinib detail panels. Inspected the protein viewer and dark mode.
- The production build passed. Vite still warns about the 3Dmol dependency's use of `eval` and the JavaScript bundle size.
