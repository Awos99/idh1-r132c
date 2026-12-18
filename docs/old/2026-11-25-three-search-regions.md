> **Historical record.** This file describes an earlier iteration. See the [current guide](../README.md) before interpreting counts or using commands.

# The screen searches three regions, not twelve

**Decided 25 November 2026, on measurement.** Twelve candidate regions were
built; three are screened. This note states the decision, the evidence, and
what it costs.

The machine-readable version is `config/docking.yaml` under `screen:`, which
is what the pipeline reads. If the two ever disagree, the YAML is what ran.

## The decision

| Entry | Region | Variant | Site |
|---|---|---|---|
| 6IO0 | A | **R132C** | Arg119 sub-pocket |
| 6U4J | A | R132H | Arg119 sub-pocket |
| 8T7O | X | R132H | two-fold axis |

One sub-pocket per structure, all three structures kept. **16,143 site-region
runs**, about 133 GPU-hours at the measured rate, against 64,572 runs if all
twelve were used.

## What was built, and why most of it is not used

Each structure gave three regions plus a fourth that is their union:

- **A** and **B**, the two symmetry-equivalent copies of the Arg119
  sub-pocket, one per subunit of the homodimer;
- **X**, the position ivosidenib occupies on the two-fold axis;
- **M**, the smallest axis-aligned box containing A, B and X.

## Question 1: are the two copies the same?

They are, by more than the method can tell apart.

| Comparison | Pocket Cα RMSD |
|---|---|
| Within a dimer, A against B | **0.78 to 1.07 Å** |
| Same copy, across two structures | **1.16 to 2.66 Å** |
| For scale: redocking accuracy | 0.23 to 1.05 Å |

Measured over 57 pocket-lining residues defined **once on 6IO0**, so the same
residues are compared every time and the definition cannot move with the thing
being measured.

The two copies differ by less than redocking can resolve, so docking both asks
one question twice. The three structures differ by more, so they are not
interchangeable and all three are kept. Both halves matter: the first drops
A or B, the second forbids dropping a structure.

**Confirmed independently by docking.** Given both copies at once in region M,
the search reproduces the crystal pose in whichever copy it lands in, to 0.26
to 0.63 Å, four times out of four. The scoring function cannot tell the copies
apart either.

## Question 2: can one region covering the cleft replace the small boxes?

No. Thresholds were fixed in `config/docking.yaml` before the numbers existed.

| | Measured | Threshold | |
|---|---|---|---|
| Same top pose | **15%** | 80% | fails |
| Median \|Δ Vina\| | 0.64 kcal/mol | 0.5 | fails |
| Rank correlation | 0.177 | 0.8 | fails |

Twenty size-stratified library compounds, docked into 6IO0's box A and into M
under identical settings.

**The five reference ligands said the opposite**, reproducing their crystal
poses in M, and the difference between those two answers is the finding. The
reference ligands bind, so they find the same place in either region. A
library compound mostly does not bind, has no strongly preferred site, and in
six times the volume it settles wherever the search takes it. M discriminates
well exactly where discrimination is not needed and poorly where it is.

Cost does not decide it either way: paired on one machine, M costs 9% more per
compound than A, because the search's cost follows exhaustiveness and
rotatable bonds rather than the volume of the box.

## Why region X is screened in 8T7O only

Its centre in the other two structures is transplanted rather than native,
which puts residue 132 nearer. The box rule shrinks accordingly, and the
resulting regions exclude **15.0%** (6IO0 X) and **31.7%** (6U4J X) of the
library before any docking. A region that excludes a third of the library is a
sieve, not a search region.

## Known limitations, accepted

- **The axis site is sampled in one receptor conformation**, and that
  conformation carries R132H rather than the R132C this work targets.
- Ivosidenib, the ligand that defines the axis site, is **not reproduced** by
  redocking at the screen's settings (4.15 Å). Its correct pose is found at
  exhaustiveness 64 but ranked fifth, at 6.6× the cost, so more search is not
  the remedy.
- Because A and B are treated as equivalent, a pose is assigned to a subunit
  by the contact rule and not by which box it came from.

## Where the evidence lives

| | |
|---|---|
| Decision the pipeline reads | `config/docking.yaml`, `screen:` |
| Superposition and comparison | `pipeline/03_validation/08_region_evidence.py` |
| The 20-compound test | `pipeline/03_validation/07_region_comparison.py` |
| Tables | `results/tables/validation_region_comparison.csv`, `validation_redock_regionM.csv` |
| In the viewer | step 03, *Which regions* |
