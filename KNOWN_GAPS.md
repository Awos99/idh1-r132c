# Study limits and reproducibility gaps

[Overview](README.md) · [Historical gap register](docs/old/gaps-2026-12-01.md) · [Viewer audit](app/AUDIT.md)

## Interpreting the results

| Question | Boundary of the evidence |
| --- | --- |
| Does docking establish binding? | The ranking prioritises experiments. Redocking missed the top orientation of ivosidenib and cross-docking failed in both directions. Two structures are R132H proxies. |
| Can adjacent ranks be distinguished? | The three-seed experiment showed large score variation relative to adjacent gaps. Treat the shortlist as a pool. |
| Is the predicted pose allosteric? | Focused regions exclude residue 132 heavy atoms from the box interior. Hydrogens and peripheral ligand atoms can extend across this boundary. Thirteen shortlisted poses were retained with proximity flags. |
| Is inhibition mutant-selective? | The 1T0L counter-screen tests one closed wild-type conformation. Direct comparative activity measurements are missing. |
| Does Boltz-2 confirm the ordering? | The earlier and final shortlists overlap only partly. The steered test still placed ivosidenib last. Known structures may also overlap model training data. |
| How strong is the MD evidence? | One trajectory per complex tests short-term pose persistence. MM-GBSA estimates and ligand efficiency depend on modelling assumptions. |
| Can the compounds reach cartilage? | Charge and molecular descriptors are transport heuristics. Drug concentrations in the target tissue were not measured. |
| Is long-term paediatric use established? | Evidence is indication-, formulation- and duration-specific. Registry summaries can lack age-stratified exposure. Central EMA records omit some national authorisations. The study does not establish a treatment for enchondromatosis. |

## What cannot be regenerated from Git alone

- The raw source snapshots, intermediate pose files and trajectories are excluded. The [viewer guide](app/README.md) explains how to retrieve the published browser exports from `gh-pages`. [Provenance records](data/README.md) document inputs, but database content can change.
- The original mutant PDB fetch script is absent. [Stage 01](pipeline/01_receptors/README.md) lists the required files and manifests.
- The [lockfile](uv.lock) covers the project environment. External executables, GPU environments, model weights and `openmmforcefields` require separate provision. See [environment notes](env/README.md).
- Clinical tier judgements and the candidate-specific limitations include manual review. Updating the cohort requires reviewing those annotations.
- Earlier protocol notes, pilot figures and run histories describe the experiments at the time. The [table catalogue](results/tables/README.md) identifies which tables supply the final claims.

The [snapshot check](tools/check_results.py) verifies the tracked tables without running simulations. A separate [viewer check](pipeline/06_report/06_check_viewer.py) requires the full export tree.
