# 04 · Screen, counter-docking and simulations

[Workflow](../../docs/README.md) · [Compute notes](../../docs/compute.md) · [Docking configuration](../../config/docking.yaml) · [MD thresholds](../../config/md.yaml)

This directory supplies viewer steps 05 and 07. The two parts are separated by a safety review and a first pass through the report.

## From forms to the shortlist

1. [01_plan.py](01_plan.py) combines prepared library forms and receptor boxes. [02_stage_shard.py](02_stage_shard.py) packages jobs for [run_shard.py](run_shard.py) or the [screen notebook](../../notebooks/colab_screen.ipynb). The [plan](../../results/tables/screen_plan.csv) covers 5,036 runs in 6IO0 A, 4,970 in 6U4J A and 5,184 in 8T7O X.
2. [03_collect.py](03_collect.py) verifies returned files. Confirm completion in [screen_progress.csv](../../results/tables/screen_progress.csv) before [04_scores.py](04_scores.py). [05_size_bias.py](05_size_bias.py) evaluates size dependence. The score files also supply decoys for [stage 03](../03_validation/README.md).
3. After enrichment, [05b_add_consensus_score.py](05b_add_consensus_score.py) adds the equal-weight percentile consensus of CNNscore and CNN_VS. [06_rank.py](06_rank.py) ranks parents across forms and regions.
4. [07_plausible.py](07_plausible.py) checks the first 400. [08_site_rule.py](08_site_rule.py) evaluates the 399 with plausible poses. Of 375 allosteric poses, 369 met the contact floor. Use `site_rank` 1–100 for the study pool. Thirteen carry a residue-132 proximity flag. The [predominant-charge analysis](09_protonation_sensitivity.py) is a sensitivity check.
5. Pass those 100 parents into [stage 05](../05_safety/README.md) and [stage 06](../06_report/README.md). [12_orthogonal_signals.py](12_orthogonal_signals.py) uses the three-axis table. [13](13_stage_wt_counterdock.py) and [14](14_collect_wt_counterdock.py) cover the closed 1T0L counter-screen. Collect the results after stage 05 has written `safety_axis.csv`. [15_consensus_rerank.py](15_consensus_rerank.py) compares ranking methods. Its comparison table is separate from the final site ranks.

## Cohorts and external runs

The [unsteered inputs](10_boltz_inputs.py) and [predictions](11_boltz_results.py) belong to an earlier shortlist plus enasidenib. Preserve the submitted IDs. Of the final 100, 56 were submitted and 55 returned predictions. These records remain inputs to the paired analysis.

[16_select_phase2_cohort.py](16_select_phase2_cohort.py) joins the three-axis report, orthogonal signals, site rankings and reference forms. The [locked cohort](../../results/tables/phase2_cohort.csv) contains three approved controls, fifteen oral candidates selected blind to paediatric evidence and four Tier 1 candidates.

- **Steered Boltz-2.** [17](17_stage_boltz_steered.py) and [17b](17b_stage_boltz_steered_8t7o.py) stage the side-pocket and central-axis runs. [18](18_analyze_boltz_steered.py) selects the matched results and [18b](18b_relax_boltz_steered.py) assesses local relaxation. Enasidenib brings the total to 23. Geometry passed for 7 initially and 23 after relaxation. Control ordering limited the interpretation of affinity scores.
- **Molecular dynamics.** [20](20_stage_md_calibration.py) covers calibration. [21](21_stage_md_production.py) stages production. [22](22_analyze_md_production.py) reads returned trajectories and exports summary rows, sampled time series and viewer data. The analysis uses 10–25 ns of one 25 ns trajectory per compound. The [stable group](../../results/tables/phase2_md_summary.csv) has mean ligand RMSD ≤2.5 Å and maximum ≤3.5 Å. A mean above 4 Å is unstable. Remaining trajectories show moderate drift. MM-GBSA uses 30 snapshots per trajectory.

The analysis checks persistence of a proposed binding pose. Experimental activity and clinical benefit remain untested.
