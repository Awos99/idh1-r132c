# 05 · Paediatric evidence

[Workflow](../../docs/README.md) · [Settings](../../config/safety.yaml) · [Source records](../../data/README.md) · [Final evidence table](../../results/tables/safety_axis.csv)

Viewer step 06 and thesis §§3.7 and 4.4 cover all 100 shortlisted compounds. The regulatory question concerns the wording of a label. The registry question concerns documented participation in studies. The two are recorded separately.

| Order | Work | Evidence |
| --- | --- | --- |
| [01](01_candidates.py) | Recover the screened parents and ChEMBL metadata, including routes and withdrawal flags. | `safety_candidates.csv` |
| [02](02_fetch_labels.py), [03](03_label_status.py) | Retrieve or verify cached openFDA records, then classify statements before interpreting an age. | [374 statements](../../results/tables/safety_label_statements.csv) and [per-drug status](../../results/tables/safety_regulatory_status.csv) |
| [04](04_fetch_names.py), [05](05_fetch_trials.py) | Collect synonyms and check ClinicalTrials.gov matches against intervention names. | Search names, query logs and confirmed studies |
| [06](06_trial_exposure.py), [07](07_safety_axis.py) | Summarise study evidence and join it to the regulatory assessment. | [1,122 drug–study records](../../results/tables/safety_trial_studies.csv) and the evidence table |
| [09](09_g14_age_audit.py), [10](10_fetch_ema_status.py) | Review age summaries after step 06. Run step 10 after [the three-axis report](../06_report/README.md), which supplies its parent list. | [Age audit](../../results/tables/safety_g14_age_audit.csv) and [EMA status](../../results/tables/safety_ema_status.csv) |
| [08](08_export_app.py), then [supplementary export](../06_report/04_export_phase1_app.py) | Refresh the main viewer records and complementary age and EMA summaries. | `app/public/data/safety/` |

## Interpretation

The study found US labels for 72 parents and use below age 12 for 20. The EMA search matched 44 parents in the central register. Evidence varies by indication, route, formulation, age and treatment duration. Missing coverage or a statement that safety is unestablished cannot establish a contraindication.

Registry eligibility and reported enrolment are separate fields. A study may include several interventions and appear against multiple parents. A reported mean age cannot establish a participant count. Consult the study ID and underlying record before interpreting any count.

[Stage 06](../06_report/README.md) reviews the 20 compounds for the chronic-use scenario. The [28 November analysis](old/2026-11-28.md) documents a superseded shortlist and earlier parsing decisions.
