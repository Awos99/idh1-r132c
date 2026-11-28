# Stage 05 — the paediatric safety assessment

T5 / SO3.1, SO3.2, SO3.3. Written for chapter 3 §3.8 to be drafted from, and
for anyone who has to defend a number in it. Everything quoted here is
reproducible from `logs/2026-11-28_05_safety.log` and the tables named beside
it; the parameters are all in `config/safety.yaml`, which is the one file
Materials and methods should quote.

Run order, eight steps, each writing a table and nothing else:

| Step | What it does | Writes |
|---|---|---|
| `01_candidates.py` | Fixes the 100 and recovers the ChEMBL facts already held | `safety_candidates.csv` |
| `02_fetch_labels.py` | openFDA labels into `data/raw/openfda/` | `safety_label_fetch.csv` |
| `03_label_status.py` | Places each label on the ladder, with its sentence | `safety_label_statements.csv`, `safety_regulatory_status.csv` |
| `04_fetch_names.py` | ChEMBL and openFDA synonyms, each with its source | `safety_search_names.csv` |
| `05_fetch_trials.py` | ClinicalTrials.gov into `data/raw/clinicaltrials/` | `safety_trial_fetch.csv` |
| `06_trial_exposure.py` | Exposure tiers, enrolment, sex disaggregation | `safety_trial_studies.csv`, `safety_exposure.csv` |
| `07_safety_axis.py` | Both axes side by side, cross-tabulated | `safety_axis.csv` |
| `08_export_app.py` | The viewer's data and its `facts.json` key | `app/public/data/safety/*.json` |

## The decision that shaped the stage: all 100 go through

Both tempting cuts fail the control test, which is the test this project uses
on every filter.

- **Cutting to the top 20 by binding** would drop the answer. Ivosidenib is
  itself a flagged pose at rank 7, and on Boltz-2 it ranks 100 of 100.
- **Cutting to the 19 compounds both methods agree on** is not monotone in our
  own ranking: it reaches down to enasidenib at rank 301.

So nothing is excluded, `candidates.exclude` is empty, and `01_candidates.py`
fails if anything is put in it. A filter that would have removed the approved
drugs is a filter that would have removed the result.

## SO3.1, what the label says

A **ladder, not a score**. Each label lands on exactly one rung, and the
molecule-level status is the set of its labels' rungs.

Three things in this step are load-bearing and were each found the hard way.

**Polarity is settled before any age is read.** Oxiconazole's NDA019828 reads
"these indications for which oxiconazole nitrate cream has been shown to be
effective rarely occur in children below the age of 12". A rule that looks for
an age first reads that as "established from 12", the exact reverse. An age is
therefore extracted only from inside a clause already found to establish use.
Oxiconazole is a permanent calibration case for this reason.

**A molecule may disagree with itself, and the disagreement is kept.**
Paediatric establishment attaches to an **indication**, not a molecule.
Celecoxib's CELEBREX and VYSCOXA establish use from age 2 for juvenile
rheumatoid arthritis; its ELYXYB label says paediatric use is not established
for migraine. Both are correct. The status is `mixed_establishing` or
`mixed_not_establishing` depending on whether anything establishes, never
collapsed to one verdict. Keeping them as one `mixed` ranked sitagliptin
(`not_established=23;silent=2`) and chlorpheniramine, whose mix contains a
*contraindication*, one rung below an approved paediatric indication.

**Silence is not an unreadable statement.** No paediatric section is `silent`.
A paediatric section this rule cannot parse is `mentioned_only`, and carries
that section's text so a reader can settle it. The broader sections are still
read for a verdict, because Ecoza's indications clause ("in patients 12 years
of age and older") and Tuxarin's ("contraindicated in pediatric patients under
12") are genuine findings, but a non-paediatric section cannot make a label
`mentioned_only`: that quoted an indications sentence which never mentions
children as the evidence for a paediatric verdict, in 108 of 146 rows.

**The calibration gate runs before anything is written.** Four statuses and
two ages are asserted on every run, and the step stops rather than write a
table if any moves, so a pattern edit cannot silently change a verdict chapter
1 already quotes. The ages are vorasidenib at 12 and amlodipine at 6, the
second being a regression guard described below.

### Result

| Position | n | Position | n |
|---|---|---|---|
| established | 14 | not_established | 28 |
| mixed_establishing | 11 | silent | 4 |
| mentioned_only | 2 | no_label | 33 |
| mixed_not_establishing | 7 | mixed_contraindicated | 1 |

**23 compounds carry an establishing age, 19 of them below 12**: remifentanil
from birth (0.00 y), ritonavir 0.04 y (14 days, combination label), miconazole
0.08 y (4 weeks, combination label), palonosetron 0.08 y (1 month),
brivaracetam 0.08 y (1 month), pantoprazole 0.25 y (3 months), fosaprepitant
0.50 y (6 months), bosutinib 1, carbinoxamine 2, celecoxib 2, articaine 4
(combination label), clemastine 6, amlodipine 6, tenofovir alafenamide 6,
levamlodipine 6, fluoxetine 7, fluvoxamine 8, glycopyrronium 9, ezetimibe 10,
then econazole, sertaconazole, vorasidenib and mavorixafor at 12. Two further
compounds (haloperidol and furosemide) establish paediatric use without stating
a lower age bound.

That last figure is the stage's headline and the thesis's argument in one
number. The age-12 line is **not written down anywhere in the code**: it is
computed in `08_export_app.py` as the minimum establishing age among the three
approved inhibitors in this very data set, and it comes out at exactly 12.0,
independently reproducing what chapter 2 §2.7 asserts from the approvals.

## SO3.2, what the registry documents

**Admitted is not enrolled.** A protocol classified `StdAge: CHILD` proves
what it was allowed to do. Only posted baseline characteristics show that
anyone under 18 joined. Five tiers, three of them kinds of silence:

| Tier | n | Meaning |
|---|---|---|
| `enrolled_children` | 22 | a posted baseline carrying a positive under-18 count |
| `paediatric_results` | 21 | a posted baseline, but no positive under-18 band in it |
| `paediatric_study` | 18 | admits children, nothing posted |
| `adults_only` | 20 | confirmed studies exist, none admitting children |
| `no_registry_record` | 19 | no confirmed study names this molecule |

**The registry's own search is unusable raw, and this is the methodological
finding of the step.** `EXPANSION[None]` is **case-sensitive**: "ivosidenib"
returns 64 studies, "IVOSIDENIB" returns 0, and this stage's name table is
upper-cased. Every case-insensitive operator concept-expands instead, and the
expansion is not a near miss: a diagnostic probe on methyldopa found that of
92 matches only 17 named the drug, the rest being levodopa and carbidopa
trials.

So the query is deliberately generous and **our own matching against each
study's listed intervention names decides**, which rejected **5,160 of
15,006** studies, 34% of everything the registry returned (9,846 confirmed).
Confirmation is a word-boundary match, not a substring: five pairs in this set
have one drug's name inside another's, and a bare substring let amprenavir
claim fosamprenavir studies.

**Enrolment is reported twice and never once.** Posted baseline counts are per
**study**, never per intervention. NCT03155620 is the NCI-COG Pediatric MATCH
basket trial: 1,377 participants, 1,211 in the under-18 band, and ivosidenib
is one of its many arms. So a **ceiling** counts participants in studies that
included the compound, and a **floor** counts only studies where the compound
is the sole registered intervention (requiring at most one active drug/biological
intervention). Ivosidenib's ceiling is 1,213 and its floor is 2. Only **9**
compounds have a positive sole-intervention floor. The memoria may quote either,
named as such, and must never sum ceilings.

Still an upper bound even then: the registry's band is `<=18 years`, which
includes 18-year-olds, who are adults. That cannot be tightened.

**Sex disaggregation is a recorded value, never a blank**, as chapter 1 §1.8
requires: **40** compounds report a breakdown, **21** have paediatric studies
that posted none, and **39** have no paediatric study to disaggregate. Both
all-study and sole-intervention sex totals are recorded.

## SO3.3, the two axes together

**No combined score, and that is the requirement rather than an omission.**
Chapter 1 commits the work to keeping the axes apart "rather than merged into a
single weighted score, since arbitrary weights are the standard failure mode of
multi-criteria screening". `07_safety_axis.py` therefore prints a
cross-tabulation and two independent orders, both **read from the config** so
the ladder a reader finds there is the ladder the step reports.

```
label \ registry        enrolled_ch  paed_results  paed_study  adults_only  no_registry
established                       5             4           2            2            1
mixed_establishing                6             4           1            .            .
mentioned_only                    1             .           1            .            .
mixed_not_establishing            3             .           3            1            .
not_established                   6             9           5            7            1
silent                            1             1           .            2            .
no_label                          .             1           6            9           17
mixed_contraindicated             .             1           .            .            .
total                            22            21          18           20           19
```

**Strict dominance on the safety axis alone leaves 1 compound**: remifentanil
(`established`, `enrolled_children`, establishing age from birth at `0.0 y`).
That is mathematically exact (remifentanil is the unique best across all three
safety-evidence dimensions), and it demonstrates why strict dominance is
unhelpful as a candidate-selection reading here: remifentanil is an
ultra-short-acting parenteral opioid anaesthetic with a black-box warning whose
paediatric establishment is for maintaining general anaesthesia. It sits at the
top of an *evidence-of-review* axis, not a clinical suitability axis for chronic
paediatric enchondromatosis. Consequently, the cross-tabulation does all the
real narrowing work. The step prints the **cumulative** count as cells are taken
in order of evidence strength and **draws no line**: the break at "every
compound where at least one label establishes paediatric use" holds **25** (14
`established` + 11 `mixed_establishing`), of which **9** establish use below age
12 AND have counted under-18 trial enrolment (pantoprazole, miconazole,
fluoxetine, remifentanil, ritonavir, glycopyrronium, ezetimibe, celecoxib,
brivaracetam). Where to stop is an authorial decision that belongs in the
memoria with its justification, not in a script.

**26 compounds have no paediatric evidence from either source**: no US label
and either never studied or studied only in adults.

## Four bugs the audits caught, and what each one teaches

Every one was found by checking output against the source text, never by
re-reading the code. This is the project's "verify anything load-bearing a
second, independent way" rule doing real work, and it is worth saying in the
memoria that it did.

1. **Amlodipine "established from age 10"** was read off **Caduet**, where the
   sentence is about **atorvastatin**. Combination labels are now counted per
   label, single-substance labels are preferred for the age, and amlodipine is
   a calibration case at 6. Only azelastine still takes an age from a
   combination label (Dymista) and it is flagged in its own column.
2. **`aged 6 to 17 years` yielded no age**, because the patterns only matched
   "and older". Ranges now come first, and fixing it surfaced fosaprepitant at
   6 months, which is the youngest age in the set.
3. **Benzyl benzoate appeared in 502 paediatric studies.** Its openFDA label is
   a topical cosmetic whose `substance_name` list supplied WATER, GLYCERIN and
   FD&C YELLOW NO. 5 among 48 "names", and WATER matched hundreds of unrelated
   trials, the first a positron-emission study of oxygen-15 water. openFDA
   names are now taken only from single-substance labels.
4. **Donor sex was counted as participant sex.** NCT02793544 posts "Sex:
   Female, Male", "Donor Sex" and "Donor/recipient sex", all three as
   `COUNT_OF_PARTICIPANTS`. A transplant trial's donors are not its subjects.

The substance-counting rule behind 1 and 3 lives in `src/tfm/labels.py` so the
two steps that need it cannot drift, following the `tfm.siterule` precedent.

## Conventions this stage adds

- **A regex over prose is not evidence.** Every classification carries the
  verbatim sentence it was made from into the per-label table and into the
  viewer, with its application number and effective date. Any label matching
  both a positive and a negative pattern, or neither, is flagged for reading.
- **A measured discovery is recorded beside the value it justifies.** Each
  rule in `config/safety.yaml` carries the case that motivated it, so a later
  reader cannot quietly undo it.
- **A tier must mean what it is named.** `enrolled_children` is asserted, both
  ways, to be exactly the set of compounds with an under-18 count.
- **The raw tier is a filtered snapshot and says what it filtered.** Studies
  the query returned but whose intervention list does not name the molecule are
  counted in `rejected` and discarded, because keeping them would invite their
  reuse as if they were exposure data. The PROVENANCE file says so.

## What is not here

- **G13**: the regulatory axis is US-only and reaches **67 of 100**. The
  registry does not rescue the other 33: 17 appear in no confirmed study and 9
  only in adult ones. The EMA medicine tables would close it and were not
  built.
- **G14**: 21 compounds post paediatric results in a form this pipeline cannot
  count, reporting age as a continuous mean or in custom bands. Children were
  almost certainly enrolled and are not counted.
- **SO2.4**, the properties bearing on reaching the target tissue, is a third
  characterisation this table does not carry.
