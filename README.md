# IDH1 R132C screening for enchondromatosis

**[Launch the interactive viewer ↗](https://awos99.github.io/idh1-r132c/)** · [Explore the protein](https://awos99.github.io/idh1-r132c/#receptors) · [Compare final candidates](https://awos99.github.io/idh1-r132c/#report)

**Which approved drugs might bind to IDH1 R132C, and what do we know about their safety in children under 12?**

In enchondromatosis (Ollier disease), cartilage growths often appear in the first decade of life. None of the three mutant-IDH1 inhibitors reviewed had a US-labelled use below age 12. This project screens approved drugs for predicted binding to an allosteric pocket in mutant IDH1. It then examines whether the predicted poses persist in simulations, which molecular properties may affect transport through cartilage, and what drug labels and clinical studies report about paediatric use. Keeping those questions separate makes it possible to see where a promising prediction still lacks supporting evidence.

[Reproduce the study](docs/reproduce.md) · [Study workflow](docs/README.md) · [Results and data dictionary](results/tables/README.md) · [React viewer](app/README.md) · [Limitations](KNOWN_GAPS.md) · [Citation](CITATION.cff) · [MIT licence](LICENSE)

## What the screen found

The study screened **2,066 approved drugs** in three regions of the IDH1 dimer. It assessed predicted binding, properties relevant to cartilage transport and paediatric evidence separately. The shortlist contains 100 compounds. Variation across repeated docking runs makes small differences in rank unreliable.

| Question | Finding | Inspect the evidence |
| --- | --- | --- |
| How well did the ranking recover known inhibitors? | The selected consensus enriched actives 10.92-fold in the top 1% against 496 matched decoys. | [Enrichment benchmark](results/tables/validation_enrichment_metrics.csv) |
| What evidence was available for children? | 20 shortlisted drugs had an FDA-labelled use below age 12. Four met the study’s Tier 1 criteria. | [Under-12 review](results/tables/report_paediatric_sub12_clinical.csv) |
| Did the predicted poses persist? | 15 of 22 complexes met the stability criteria over the final 15 ns of a 25 ns simulation. Two were controls. | [MD summary](results/tables/phase2_md_summary.csv) |
| Which compounds merit follow-up? | Track A contains two paediatric research hypotheses. Track B contains eleven oral candidates selected without using the paediatric assessment. | [Limitations for each candidate](results/tables/report_table43_limitations.csv) |

**Research findings only.** Amlodipine and valacyclovir were the two Track A hypotheses. For valacyclovir, the childhood indication considered in the study was a five-day course. The evidence reviewed for chronic use concerned adults. These calculations cannot establish inhibition, exposure in cartilage, efficacy or long-term safety in children with enchondromatosis. The study makes no treatment recommendation.

## Check the results from a fresh clone

The [62 CSV tables](results/tables/README.md) can be read directly on GitHub. To check how the cohorts fit together, run the following with [uv](https://docs.astral.sh/uv/). Only the pinned Python interpreter and its standard library are needed.

```sh
git clone https://github.com/Awos99/idh1-r132c.git
cd idh1-r132c
uv run --no-project --python 3.13.13 tools/check_results.py
```

The [check](tools/check_results.py) compares parent IDs and ranks across the screen, safety review, simulation cohort and final tables. It prints both tracks and exits with an error on inconsistent joins or changed headline counts. It reads local files only. The first run of uv may download Python.

## Follow the study

| Viewer step | What to inspect | Pipeline guide |
| --- | --- | --- |
| 01 · Protein | Mutant structures, proxy structures and the 12 candidate boxes | [01 Receptors](pipeline/01_receptors/README.md) |
| 02 · Drug library | ChEMBL 37 records, parent compounds and 3D forms | [02 Library](pipeline/02_library/README.md) |
| 03 · Search regions | Dimer symmetry, the merged-box test and 15,190 runs after size checks | [03 Validation](pipeline/03_validation/README.md) |
| 04 · Accuracy | Pose recovery, negative sets and repeatability | [03 Validation](pipeline/03_validation/README.md) |
| 05 · Docking | Consensus scoring, plausibility, contacts and the closed wild-type comparison | [04 Screening](pipeline/04_screening/README.md) |
| 06 · Paediatric evidence | Label statements, trial records and age evidence | [05 Safety](pipeline/05_safety/README.md) |
| 07 · Boltz-2 and MD | Matched comparisons and explicit-solvent simulations | [04 Screening](pipeline/04_screening/README.md) |
| 08 · Final candidates | Three evidence axes and the two research tracks | [06 Report](pipeline/06_report/README.md) |

## What a clone contains

- [Source code](src/tfm), [pipeline scripts](pipeline), [configuration](config), [locked dependencies](uv.lock), [run logs](logs) and [input provenance](data/README.md).
- The [React and 3Dmol viewer](app/README.md) requires generated JSON, PDB and SDF files under `app/public/data/`. The [website branch](https://github.com/Awos99/idh1-r132c/tree/gh-pages) contains the compiled site and its exports. The [viewer guide](app/README.md) explains how to restore them locally. Raw downloads, complete docking outputs, trajectories and model weights stay outside Git.
- For a computational rerun, read the [environment notes](env/README.md) and [execution order](docs/README.md) first. Some stages depend on archived inputs, external executables and GPU outputs. New database queries may return different records.

[Earlier iterations](docs/old/README.md) are kept in separate `old/` folders. The table catalogue identifies historical comparisons still used by the viewer.

## Citation

Wolf, Amos. *IDH1 R132C screening for enchondromatosis*. [Software and research data](https://github.com/Awos99/idh1-r132c). Include the commit ID you used so readers can recover the same version. [Citation metadata](CITATION.cff) is available in machine-readable form.

## Licence

Copyright © 2026 Amos Wolf. The original Python pipeline, analysis scripts, React viewer and associated software documentation are available under the [MIT licence](LICENSE). Keep the copyright and permission notices with copies or substantial portions of the software.

This licence covers the original software and its documentation only. Figures, datasets, result tables and molecular exports are excluded. Consult the [data provenance records](data/README.md) and [third-party software notices](app/public/notices.txt) for their respective terms.

See the [contribution guide](CONTRIBUTING.md) and [private reporting guidance](SECURITY.md).
