> **Historical record.** This file describes an earlier iteration. See the [current guide](../README.md) before interpreting counts or using commands.

# SOTA Upgrade Plan (Phases 1 to 3)

**Date:** 30 November 2026
**Target deadline:** CAA4 memoria submission, 6 January 2027 (37 days remaining)
**Hardware assumptions:**
- **256 CPU cores** for GNINA (`--cnn rescore`, `cpu=1` per job), RDKit 3D shape, ProLIF, PoseBusters, trajectory MM-GBSA, and regulatory/registry parsing.
- **Vast.ai rented GPUs** only for strictly GPU-bound steps: **A100 80 GB** (~$0.75 to $1.10/hr) or **H100 80 GB** (~$2.16/hr) for steered Boltz-2 (avoiding the 48 GB VRAM ceiling hit on the A6000 at 48,508 MiB), and **RTX 5090** (~$0.67/hr on-demand; ~$0.25 to $0.40/hr interruptible) for explicit-solvent MD.

---

## Core Architectural Principle: Keep GO2 and GO3 Strictly Independent

Per Chapters 1 and 2, paediatric safety evidence (GO3) is an **assessment axis**, never a pass/fail gate on binding physics (GO2):

1. **Pre-MD deliverability filter (belongs to GO2, not GO3):** Before spending GPU time on MD, exclude only compounds that cannot serve as a systemic approved-drug repurposing candidate at all:
   - Withdrawn drugs (no longer approved; 11 of the current top 100).
   - Topical-only formulations (cannot reach growth-plate chondrocytes).
   - PoseBusters failures and severe PAINS/aggregator alerts.
2. **Blind MD cohort selection:** Take the top 15 to 20 surviving systemic, currently approved drugs (+ 3 approved controls: olutasidenib, ivosidenib, vorasidenib) into explicit-solvent MD **completely blind to their paediatric safety status**.
   - *Optional secondary cohort:* If 2 to 3 compounds ranked #21 to #50 have established paediatric authorisation below age 12 and strong ProLIF/Boltz-2 support, run MD on them (~$10 to $15) as a clearly labelled **paediatric-authorised secondary set**, keeping the primary top-20 cohort unconfounded.
3. **Parallel GO3 assessment:** Run the regulatory (FDA + EMA) and ClinicalTrials.gov assessment across the full top 100 independently.
4. **Integration at Stage 06 (T7):** Combine Axis 1 (binding physics) and Axis 2 (paediatric safety evidence) only in the final synthesis table.

---

## Phase 1: Foundation, Validation, and Orthogonal CPU Signals

**Timeline:** Days 1 to 5 (1 to 5 December 2026)
**Compute:** 256 CPU cores (**~$0 GPU cost**; <$2 if using a small GPU for ML rescoring/decoy generation)
**Gaps closed:** G6, G7, G10, G11, G12, G13, G14 in `KNOWN_GAPS.md`

### 1.1 Validation and Enrichment Benchmark (closes G6, G7, G10, G11, G12)
- **ChEMBL mutant-IDH1 active set:** Query ChEMBL for published mutant-IDH1 allosteric inhibitors (IC50 <= 1 uM, scaffold-clustered to ~50 to 100 chemically diverse actives, excluding the 3 approved drugs or reporting with/without them).
- **Property-matched decoys:** Build property-matched decoys (MW, cLogP, rotatable bonds, HBD/HBA, formal charge) at ~20 to 30 decoys per active (via DeepCoy or matched ChEMBL/ZINC compounds).
- **Docking on 256 CPU cores:** Dock the active + decoy set through the exact three-region GNINA pipeline (`cpu=1`).
- **Metrics:** Compute **EF1%**, **EF5%**, **BEDROC (alpha=20)**, and **ROC AUC / LogAUC**.
- **Cross-docking (G11):** Run the 2 cross-dockings (AOU into 6U4J, olutasidenib into 6IO0) and record symmetry-corrected RMSD.
- **Seed variance (G12):** Run 50 stratified library compounds x 3 regions x 3 seeds (450 runs; minutes on 256 cores) and quantify score and rank standard deviation.
- **Consensus rescoring:** Using the independent ChEMBL enrichment benchmark (never the 3 approved controls alone), compare `CNNscore`, `CNNaffinity`, `CNN_VS`, Vina, and a **rank-consensus / ML VS potential** (e.g. RTMScore or GenScore) to eliminate the `0.9956 to 0.9434` saturation of raw `CNNscore`.

### 1.2 Orthogonal Ligand, Interaction, and Selectivity Signals (CPU)
- **3D Interaction Fingerprints (ProLIF):** Compute Tanimoto interaction-fingerprint similarity of docked poses against the crystal interaction profiles of 6IO0 (Arg119 bidentate, Ile128/Leu120), 6U4J, and 8T7O (Trp124/Trp267, Gln277/Ser280).
- **3D Shape and Electrostatics:** Compute RDKit 3D ShapeTanimoto (and electrostatic/pharmacophore overlap) of library conformers against the bioactive crystal conformations of ivosidenib, olutasidenib, and vorasidenib.
- **Wild-Type IDH1 Counter-Docking:** Dock the top 100 candidates against a holo WT IDH1 structure (Mg2+/isocitrate-bound, ordered alpha10 helix) to test whether candidates show mutant-pocket preference versus non-specific binding.

### 1.3 Clinical Deliverability and Paediatric Safety Upgrades (closes G13, G14)
- **Deliverability and promiscuity flags:** Annotate every top-100 compound with market status (approved vs. withdrawn), route of administration (systemic oral/parenteral vs. topical-only), and RDKit PAINS / Brenk / aggregator alerts.
- **EMA paediatric regulatory source (closes G13):** Fetch the published EMA human-medicines table, record provenance in `data/raw/ema/PROVENANCE.md`, and reconcile paediatric authorisation status for the 22 non-US approved drugs in the top 100.
- **Continuous-age and custom-band parser (closes G14):** Parse `Age, Continuous` means and map the custom paediatric age bands for the 21 `paediatric_results` compounds in ClinicalTrials.gov.

---

## Phase 2: SOTA Physics and Co-Folding Upgrades

**Timeline:** Days 6 to 12 (6 to 12 December 2026)
**Compute:** Vast.ai rented GPUs (**~$70 to $120 total**) + 256 CPU cores for trajectory analysis

### 2.1 Controlled Boltz-2 Ablation: Steered and Relaxed (addresses G9)
- **Hardware:** 1x **A100 80 GB** (~6 to 8 h, ~$5 to $7) or 1x **H100 80 GB** (~3 to 4 h, ~$7 to $9) on Vast.ai. Do **not** use a 48 GB A6000 (peaked at 48,508 MiB on 1 sample).
- **Inputs:** Cleaned top 50 to 100 candidates (+ 3 approved controls + enasidenib) with:
  - Prepared **6IO0 / 8T7O dimer template**;
  - **Pocket constraint** on `Arg119, Trp124, Trp267`;
  - `diffusion_samples=5` (only repeats the diffusion head, ~1.5 to 2x runtime of 1 sample);
  - Cytosolic pH 7.1 protonation state (matching the docking library).
- **Post-folding relaxation:** Run restrained **OpenMM minimization** (using the Amber14 + OpenFF 2.2.1 + NAGL stack already configured in `config/mmgbsa.yaml`) on the Boltz-2 complexes, then re-evaluate with PoseBusters and `tfm.siterule`.
- **Thesis deliverable:** A direct **unsteered raw** (28 Nov run) vs. **steered + relaxed** ablation quantifying whether template/pocket steering and local minimization resolve the 61% cross-subunit Gln277/Ser280 clash rate and the control-ranking inversion.

### 2.2 Explicit-Solvent MD Stability and Trajectory MM-GBSA
- **Cohort:** Top **15 to 20 systemic, currently approved** candidates from Phase 1 + 2.1, plus the **3 approved IDH1 inhibitors** (ivosidenib, olutasidenib, vorasidenib) as stability controls (20 to 23 complexes total; blind to paediatric status), plus optional 2 to 3 labelled paediatric-authorised rescue candidates.
- **System setup:**
  - Explicit TIP3P water + 0.15 M NaCl around the 6IO0 (or best-scoring receptor) dimer with **parameterised NADPH** (verified against literature Amber/OpenFF parameters before production).
  - OpenMM with **4 fs Hydrogen Mass Repartitioning (HMR)**, checkpointing every 1 ns so interruptible instances can be used safely.
  - Production length: **50 ns per complex** (~1,150 ns total across 23 complexes).
- **Hardware and cost:** 4x **RTX 5090** on Vast.ai (~160 to 180 ns/day per card -> ~1.7 days wall-clock):
  - On-demand median (~$0.67/hr): **~$110**.
  - Interruptible (~$0.35 to $0.40/hr, checkpointed): **~$60 to $75**.
  - *Bandwidth rule:* Strip bulk water molecules on the remote node (retaining protein + NADPH + ligand + waters within 6 A) before downloading trajectories to keep egress cost near $0.
- **Analysis (on 256 CPU cores):**
  - Ligand heavy-atom RMSD time series (aligned on pocket C-alpha) and pocket residence stability.
  - Key H-bond and hydrophobic-contact occupancy across the trajectory (ProLIF over frames).
  - **Trajectory MM-GBSA** over 100 to 200 snapshots from the equilibrated window (e.g. 20 to 50 ns), paired with ligand efficiency to control for enthalpic size scaling.

---

## Phase 3: Memoria Writing, Defence, and Post-TFM Future Work

**Timeline:** Days 13 to 37 (13 December 2026 to 6 January 2027 CAA4 deadline; 13 January 2027 presentation)

### 3.1 Memoria and Presentation Deliverables
- **Update Chapter 3 (`03_materials_and_methods.tex`):** Document the Phase 1 validation/enrichment, ProLIF, 3D shape, WT counter-docking, EMA/G14 updates, Boltz-2 ablation, and Phase 2 explicit-solvent MD protocol.
- **Write Chapter 4 (`04_results.tex`):** Present validation/enrichment results, consensus vs. `CNNscore` comparison, Boltz-2 unsteered vs. steered+relaxed ablation, MD stability + trajectory MM-GBSA survival table, and the integrated GO2 x GO3 hypothesis set.
- **Write Chapter 5 (`05_discussion.tex`) and Chapter 6 (`06_conclusions.tex`):** Discuss all remaining limitations honestly, contextualise the Boltz-2 empirical finding, and lay out the SOTA continuation roadmap.
- **Record PEC4 presentation** (max 20 min, one take, webcam visible) and update Chapter 1 (`§1.6`, `§1.7`, abstract) from planned tense to past tense.

### 3.2 Deliberately Deferred to Discussion / Post-TFM Publication (Do Not Run Before Jan 6)
- **Expanded holo + MD receptor ensemble (Module F):** Cluster 6 to 8 PDB holo conformers + 3 x 200 ns R132C MD on 6IO0 (~$35 to $55 on 3x RTX 5090s) + 3D-RISM/GIST water mapping to resolve the 94% R132H proxy imbalance.
- **Alchemical Absolute Binding Free Energy (Module G):** OpenFE / GROMACS-pmx ABFE on the final 10 to 15 MD-stable, chemically diverse hits + 3 controls (~9,000 ns total; ~$450 to $550 interruptible / ~$840 to $900 on-demand on RTX 5090s; 3 to 5 weeks of convergence diagnostics).
- **Experimental validation cascade:** Biochemical D-2HG enzymatic inhibition assay (IDH1 R132C vs. WT, with and without Mg2+) paired with orthogonal biophysical binding (SPR / DSF / MST) and detergent-sensitivity checks to rule out colloidal aggregation.

---

## Summary Budget and Schedule

| Phase | Dates | Hardware | Estimated Cost | Key Output |
| :--- | :--- | :--- | :--- | :--- |
| **Phase 1** | Dec 1 to Dec 5 | 256 CPU cores | **~$0** (<$2) | G6/G7/G10 to G14 closed; validated consensus rank + ProLIF + 3D shape + WT counter-dock + EMA |
| **Phase 2** | Dec 6 to Dec 12 | Vast.ai (1x A100/H100 + 4x RTX 5090) | **~$70 to $120** | Steered+relaxed Boltz-2 ablation + 50 ns explicit-solvent MD stability & trajectory MM-GBSA on top 15 to 20 systemic hits |
| **Phase 3** | Dec 13 to Jan 6 | Local (LaTeX + figures) | **$0** | Complete memoria (Chapters 1 to 8), updated Chapter 3, PEC4 presentation |
| **Total (before CAA4)** | **37 days** | **256 CPU + Vast.ai** | **~$70 to $120** | **Publishable, MD-validated paediatric repurposing thesis** |
