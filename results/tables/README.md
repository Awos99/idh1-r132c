# Result tables

[Study overview](../../README.md) · [Pipeline order](../../docs/README.md) · [Check the snapshot](../../tools/check_results.py)

Start with [the three-axis report](report_three_axes.csv) for the 100 shortlisted parents. Join [the simulation summary](phase2_md_summary.csv) by `parent_chembl_id` to inspect the 22 trajectories. The [candidate caveats](report_table43_limitations.csv) cover the 13 stable non-control hypotheses.

## Keys and units

- `parent_chembl_id` identifies the compound. One parent may have several prepared forms, each with a `library_id`. Use `valid_library_id` to trace the selected pose back to its form.
- `rank` in `screen_ranking` precedes filtering. `site_rank` in `screen_site_rule` orders the retained site pool. Its first 100 become `rank` in the safety and three-axis tables and `consensus_site_rank` in the simulation summary. Join earlier comparisons by ID because ranks changed.
- For label statements and trial studies, use both `rank` and `pref_name` to find the parent in `safety_candidates`. A study identified by `nct_id` can occur against multiple drugs. Count unique IDs when counting studies.
- `_A` indicates ångströms for distances, `_ns` nanoseconds, `_nM` nanomolar and `vina_kcal` kcal/mol. Blank fields can mean unavailable or inapplicable. Preserve them when importing.
- Counts below exclude headers. Rows may represent poses, forms, studies or time points. The sensitivity, pilot and historical tables remain here because they support the analyses and comparisons documented in the [viewer audit](../../app/AUDIT.md).

## Structures

| CSV | Rows | Contents |
| --- | ---: | --- |
| [receptor_het_inventory](receptor_het_inventory.csv) | 1,289 | Heterogeneous groups in the deposited structures and their classifications |
| [receptor_regions](receptor_regions.csv) | 12 | Candidate search regions by PDB entry, with coordinates and provenance |
| [receptor_selftest_boxes](receptor_selftest_boxes.csv) | 2 | Geometric checks on the box construction |
| [receptor_superposition](receptor_superposition.csv) | 4 | Alternative chain mappings and global and local alignment errors |

## Library

| CSV | Rows | Contents |
| --- | ---: | --- |
| [library_attrition](library_attrition.csv) | 8 | Remaining records after each selection step |
| [library_attrition_detail](library_attrition_detail.csv) | 16 | Counts by reason for attrition |
| [library_crystal_check](library_crystal_check.csv) | 2 | Comparison of prepared forms with deposited ligands |
| [library_embedding_failures](library_embedding_failures.csv) | 26 | Forms without usable coordinates |
| [library_excluded](library_excluded.csv) | 2,111 | Excluded source records and the reason for exclusion |
| [library_excluded_substances](library_excluded_substances.csv) | 13 | Affected parents, three missing entirely and ten with partial coverage |
| [library_geometry](library_geometry.csv) | 5,381 | Dimensions and charge of each successfully built 3D form |
| [library_reference_charge](library_reference_charge.csv) | 2,114 | Reference structure and charge for each parent |
| [library_stereo_capped](library_stereo_capped.csv) | 61 | Parents affected by the stereoisomer cap |

## Validation and pilots

| CSV | Rows | Contents |
| --- | ---: | --- |
| [validation_crossdock](validation_crossdock.csv) | 2 | Transfer between structures |
| [validation_enrichment_metrics](validation_enrichment_metrics.csv) | 18 | Performance by scoring rule and negative set |
| [validation_enrichment_scores](validation_enrichment_scores.csv) | 621 | Scored members of the benchmark |
| [validation_enrichment_set](validation_enrichment_set.csv) | 625 | Proposed benchmark before scoring losses |
| [validation_mmgbsa](validation_mmgbsa.csv) | 45 | Pilot energy estimates for validation poses |
| [validation_posebusters](validation_posebusters.csv) | 144 | Pose-level chemical and geometric checks |
| [validation_redock](validation_redock.csv) | 5 | Recovery of deposited poses in the reference experiment |
| [validation_redock_cnnnone](validation_redock_cnnnone.csv) | 5 | Comparison with CNN scoring disabled |
| [validation_redock_exh64](validation_redock_exh64.csv) | 1 | Higher exhaustiveness comparison |
| [validation_redock_regionM](validation_redock_regionM.csv) | 5 | Merged search region comparison |
| [validation_region_comparison](validation_region_comparison.csv) | 20 | Separate and merged regions on a sample of library forms |
| [validation_scoring_compare](validation_scoring_compare.csv) | 15 | Pose selection by scorer |
| [validation_seed_variance](validation_seed_variance.csv) | 50 | Repeatability sample from an earlier ranking |
| [validation_split_check](validation_split_check.csv) | 26 | Agreement between split and single-pass scoring |
| [future_methods](future_methods.csv) | 2 | Pilot cost projections made before production runs |

## Screening

| CSV | Rows | Contents |
| --- | ---: | --- |
| [screen_plan](screen_plan.csv) | 3 | Planned docking runs and size exclusions by region |
| [screen_progress](screen_progress.csv) | 16 | Returned runs by shard |
| [screen_size_bias](screen_size_bias.csv) | 36 | Correlations between molecular size and scores |
| [screen_ranking](screen_ranking.csv) | 2,066 | Parent ranking before pose and site filters |
| [screen_shortlist](screen_shortlist.csv) | 399 | Parents with plausible poses among the first 400 |
| [screen_site_rule](screen_site_rule.csv) | 399 | Site verdicts, including 369 ranked parents and the top 100 used downstream |
| [screen_ranking_predominant](screen_ranking_predominant.csv) | 1,988 | Sensitivity ranking restricted to predominant charge |
| [screen_shortlist_predominant](screen_shortlist_predominant.csv) | 399 | Plausibility check for that sensitivity ranking |
| [screen_site_rule_predominant](screen_site_rule_predominant.csv) | 399 | Site test for that sensitivity ranking |
| [screen_protonation_sensitivity](screen_protonation_sensitivity.csv) | 1,988 | Paired comparison of charge strategies |
| [screen_consensus_ranking](screen_consensus_ranking.csv) | 2,066 | Historical comparison of scoring rules and rank shifts |
| [screen_orthogonal_signals](screen_orthogonal_signals.csv) | 100 | Additional evidence used in cohort selection |
| [screen_wt_counterdock](screen_wt_counterdock.csv) | 100 | Comparison with the closed wild-type model 1T0L |

## Paediatric evidence

| CSV | Rows | Contents |
| --- | ---: | --- |
| [safety_candidates](safety_candidates.csv) | 100 | Starting shortlist with docking metadata |
| [safety_search_names](safety_search_names.csv) | 464 | Candidate names and synonyms by source |
| [safety_label_fetch](safety_label_fetch.csv) | 100 | Coverage of label retrieval per candidate |
| [safety_label_statements](safety_label_statements.csv) | 374 | Individual section findings, with label identifiers and age text |
| [safety_regulatory_status](safety_regulatory_status.csv) | 100 | Regulatory classification from the label review |
| [safety_ema_status](safety_ema_status.csv) | 100 | European record matching alongside US status |
| [safety_trial_fetch](safety_trial_fetch.csv) | 100 | Search counts and rejection counts by candidate |
| [safety_trial_studies](safety_trial_studies.csv) | 1,122 | Candidate and study pairs with enrolment and age information |
| [safety_g14_age_audit](safety_g14_age_audit.csv) | 26 | Focused audit of the age evidence |
| [safety_exposure](safety_exposure.csv) | 100 | Trial evidence by candidate |
| [safety_axis](safety_axis.csv) | 100 | Combined paediatric evidence for the shortlist |

## Reports

| CSV | Rows | Contents |
| --- | ---: | --- |
| [report_tissue_properties](report_tissue_properties.csv) | 100 | Calculated descriptors, routes and tissue-related classifications |
| [report_three_axes](report_three_axes.csv) | 100 | Docking, tissue properties and paediatric evidence side by side |
| [report_paediatric_sub12_clinical](report_paediatric_sub12_clinical.csv) | 20 | Review of labelled uses below age 12 and chronic-use tiers |
| [report_table43_limitations](report_table43_limitations.csv) | 13 | Original caveats, plain-language explanations and Track A child-use context from the clinical review |

## Boltz-2

| CSV | Rows | Contents |
| --- | ---: | --- |
| [boltz_inputs](boltz_inputs.csv) | 101 | Earlier unsteered input list including enasidenib |
| [boltz_results](boltz_results.csv) | 100 | Returned unsteered predictions, 55 overlapping the final shortlist |
| [boltz_steered_ablation](boltz_steered_ablation.csv) | 23 | Steered results including a weak control, with 20 paired comparisons |

## Molecular dynamics

| CSV | Rows | Contents |
| --- | ---: | --- |
| [phase2_cohort](phase2_cohort.csv) | 22 | Selected compounds and controls for simulation |
| [phase2_md_summary](phase2_md_summary.csv) | 22 | Stability, contacts and energy summary for each trajectory |
| [phase2_md_timeseries](phase2_md_timeseries.csv) | 2,200 | Sampled trajectory measurements by parent and time |
