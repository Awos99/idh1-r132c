# Comparison with the 17 December PDF

> The [current audit](../AUDIT.md) covers the corrected 18 December version.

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
