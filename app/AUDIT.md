# TFM viewer audit, 18 December 2026

I compared the eight viewer stages with the 17 December final PDF, `00 - TFM/build/TFM_Amos_Wolf.pdf`, and the local pipeline outputs. The two Track A hypotheses and eleven Track B hypotheses agree with Table 4.3. All three findings below were corrected in the 18 December submission PDF at the same path. The original scientific results are unchanged. Only the pages containing §3.8.1, §4.1, Table 4.1 and Appendix Table A.3 changed.

## Resolved differences from the 17 December PDF

1. **Section 3.8.1, unsteered Boltz-2 cohort.** The 101 inputs cover an earlier shortlist plus enasidenib. Joining `boltz_inputs.csv` and `boltz_results.csv` to the final shortlist by parent ChEMBL ID gives 56 submitted and 55 scored from that final 100. Palonosetron had no returned score. Of the 23 steered compounds, 20 have unsteered results, including the comparator. The viewer separates the runs and shows the paired records. The steered and MD cohorts match the thesis.
2. **Table 4.1, printed page 51.** Recomputing BEDROC20, EF1% and ROC AUC with the pipeline's metric functions on `validation_enrichment_scores.csv` reproduced all 18 rows of `validation_enrichment_metrics.csv` to export precision. The viewer uses the export. The selected consensus and conclusions are unchanged. The largest differences concern the combined negatives benchmark below. Minor last-decimal AUC differences also occur for CNNscore and CNN VS.
3. **Section 4.1, dimer symmetry.** The largest exported within-dimer pocket Cα RMSD is 1.066 Å for 6IO0, slightly above the largest successful redocking RMSD of 1.05 Å. These metrics measure different objects. The revised text compares pocket Cα RMSDs within dimers (0.77–1.07 Å) with those across structures (1.16–2.66 Å).

| Combined benchmark, 571 negatives | 17 Dec PDF | CSV | 18 Dec PDF |
| --- | ---: | ---: | ---: |
| CNNaffinity EF1% | 2.07× | 4.14× | 4.14× |
| CNNaffinity BEDROC20 | 0.273 | 0.2745 | 0.274 |
| CNN VS BEDROC20 | 0.436 | 0.4489 | 0.449 |
| CNNscore + minimizedAffinity BEDROC20 | 0.369 | 0.3577 | 0.358 |
| Vina minimizedAffinity BEDROC20 | 0.145 | 0.1496 | 0.150 |

Table 4.1 was rounded directly from the recomputed values. All 36 numerical cells were verified. Matched CNN VS AUC is 0.796 and combined CNNscore AUC is 0.717.

## Eight-stage comparison

Principal inputs below are CSV files in `results/tables`. The viewer exposes the corresponding JSON files through **Data sources** in each stage.

| Stage and TFM section | Checks and findings | Principal tables |
| --- | --- | --- |
| 01 · Protein, §3.1 | 6IO0 is R132C. 6U4J and 8T7O are R132H proxies. Three dimers at pH 7.1 give 12 candidate boxes. Residue 132 exclusion applies to the focused regions. | `receptor_regions` |
| 02 · Library, §3.2 | 4,225 records, 2,114 parents, 5,407 enumerated forms. 5,381 forms cover 2,111 parents. Of 26 failed forms, three parents were lost entirely and ten partially. | `library_attrition`, `library_geometry` |
| 03 · Search, §§3.3, 4.1 | M agreed in 3 of 20 cases against an 80% threshold. Screening 6IO0 A, 6U4J A and 8T7O X gave 15,190 runs. | `validation_region_comparison`, `screen_plan` |
| 04 · Accuracy, §§3.4, 4.2 | Redocking recovered 4/5 copies and 2/3 drugs. Both cross-docking directions failed. The benchmark scored 50 actives, 496 decoys and 75 inactives. Consensus EF1% was 10.92× for matched decoys and 12.42× for all negatives. | `validation_redock`, `validation_crossdock`, `validation_enrichment_metrics`, `validation_seed_variance` |
| 05 · Screening, §§3.5, 4.3 | 2,066 docked → 400 checked → 399 geometrically valid → 375 allosteric → 369 above contact floor → 100 shortlisted, including 13 flagged. Closed 1T0L median penalties were +0.3442 CNNscore and +22.64 kcal/mol Vina. Positive Vina values for 92/100 indicate steric exclusion in this conformation. Biological selectivity remains unproven. | `screen_ranking`, `screen_site_rule`, `screen_wt_counterdock` |
| 06 · Paediatric evidence, §§3.7, 4.4 | FDA matches for 72 compounds, 374 label sections, 1,122 study records and 44 EMA matches. Of 20 with use below 12, 4 were Tier 1, 10 Tier 2, 5 acute and 1 without registry support. | `safety_axis`, `safety_label_statements`, `safety_trial_studies`, `safety_ema_status` |
| 07 · Boltz-2 and MD, §§3.8, 4.5 | Steered geometry passed for 7/23 before relaxation and 23/23 afterwards. The 22 simulations yielded 15 stable, 5 moderate drift and 2 unstable. Verified 2,200 displayed time points. MM-GBSA used 30 snapshots per compound. | `boltz_steered_ablation`, `phase2_cohort`, `phase2_md_summary`, `phase2_md_timeseries` |
| 08 · Candidates, §§3.6, 3.9, 4.6 | The stable set comprises two controls, amlodipine and valacyclovir in Track A and eleven blind oral candidates in Track B. All 13 candidates show the limitations from Table 4.3. These remain research hypotheses. | `report_three_axes`, `report_paediatric_sub12_clinical`, `report_table43_limitations`, `phase2_md_summary` |

I compared all 22 rows of Table 4.2 and 13 rows of Table 4.3. The ranks, RMSD and energy values agreed within rounding, as did the checked ligand efficiencies and H-bond counts in Table 4.2 and charges, cLogP and study counts in Table 4.3.

## Data flow and repeatable checks

The React app reads generated files in `app/public/data`, including molecular structures for the 3D views. Its stage summaries, candidate lists, trial records and plotted results use those exports. UI labels, explanatory text and descriptions of fixed study methods remain in source. The limitation notes were transcribed from the thesis source into `report_table43_limitations.csv` and linked by parent ChEMBL ID. If Table 4.3 is edited, update that CSV as well.

From `02 - Code/app`, run `npm run verify` to compare key fields, counts and joins with the CSVs. The same check runs before `npm run build`. To refresh the shared facts and supplementary viewer exports from the existing stage outputs, run the following from `02 - Code`.

```sh
uv run python pipeline/03_validation/10_facts.py
uv run python pipeline/06_report/04_export_phase1_app.py
cd app
npm run build
```

These commands assume the individual stage exports already exist. Changes to stage data require regenerating the affected stage exports first. The check covers key CSV fields and joins. It does not parse the PDF, validate every 3D asset or rerun scientific simulations.

## Interface checks

- Walked all eight stages at 1366 × 900 and 390 × 844. Main content stayed within the phone viewport across the main tabs, with wide tables scrolling locally.
- Tested the stage selector, the 13-row proximity filter, the evidence search, the expanded screening diagnostics and the amlodipine, valacyclovir and bosutinib detail panels. Inspected the protein viewer and dark mode.
- The production build passed. Vite still warns about the 3Dmol dependency's use of `eval` and the JavaScript bundle size. The thesis build reported no LaTeX errors or undefined references or citations.
