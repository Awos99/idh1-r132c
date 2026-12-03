# Stage 06 (Step 07 in the viewer): the three-axis report and hypothesis set

T7 / SO2.4 and SO3.3. Written for chapter 3 §3.9. All parameters and clinical
annotations live in `config/report.yaml`.

Run order, two steps:

| Step | What it does | Writes |
|---|---|---|
| `01_tissue_properties.py` | Computes SO2.4 cartilage-transport heuristics and Cys269 proximity for the top 100 | `report_tissue_properties.csv` |
| `02_hypothesis_set.py` | Joins all three axes without combining them, extracts verbatim FDA sections for all sub-12 compounds, and exports Step 07 | `report_three_axes.csv`, `report_paediatric_sub12_clinical.csv`, `app/public/data/report/report.json` |

## Three axes, kept strictly separate

No combined or weighted score is computed anywhere in this stage:

1. **Binding (SO2.3):** docking rank (`site_rank`), CNNscore, Vina affinity,
   winning structure and region, site verdict (clean allosteric vs flagged),
   and Boltz-2 concordance.
2. **Target tissue (SO2.4):** molecular weight, Crippen cLogP, TPSA, H-bond
   counts, rotatable bonds, net charge at cytosolic pH 7.1, docked charge,
   cartilage-matrix charge class (`neutral`, `cationic`, `strong_cationic`,
   `anionic`, `zwitterionic`), anionic-Arg119 conflict flag, and heavy-atom
   distance to Cys269 SG in the docked pose. These are mechanistic heuristics
   drawn from articular-cartilage transport studies and the 6IO0 pocket
   analysis, not a pharmacokinetic model.
3. **Paediatric safety and chronic daily suitability (SO3.1 to SO3.3):**
   regulatory status, establishing age, ClinicalTrials.gov exposure, and a
   clinical review of every top-100 compound approved below age 12 against the
   specific clinical requirement of Ollier disease: daily administration for 10
   or more years during childhood skeletal growth. Route (oral, parenteral,
   topical) is reported as an attribute, not applied as an exclusion filter.

## Clinical lens: daily therapy for 10+ years

Paediatric establishment below age 12 is necessary to bridge the gap below
vorasidenib's age-12 label, but it is not sufficient. Many drugs approved in
young children are acute surgical anaesthetics, single-dose chemotherapy
antiemetics, procedural dental local anaesthetics, short-term therapies (8
weeks or 6 months), or oncology/antiretroviral agents carrying black-box
warnings or severe systemic toxicity. Route is reported beside each compound
rather than used as a filter.

`02_hypothesis_set.py` separates the sub-12 cohort into transparent tiers
defined in `config/report.yaml` and carries the verbatim FDA label sections
(`indications_and_usage`, `contraindications`, `boxed_warning`,
`dosage_and_administration`, `warnings_and_cautions`, `pediatric_use`) beside
every clinical summary so every judgement can be audited against the primary
regulatory text.

## Scope and limits

- Nothing in this stage is a treatment recommendation. The output is a
  hypothesis set for experimental follow-up (biochemical mutant-IDH1 R132C
  inhibition assays, cellular D-2-HG suppression, and cartilage exposure/PK
  evaluation).
- `SO2.4` descriptors are physicochemical heuristics, not a PK/PD model;
  important ADME barriers (such as rapid intestinal glucuronidation of
  ezetimibe or intracellular prodrug cleavage of tenofovir alafenamide) are
  reported explicitly in the clinical dossier.
- All upstream gaps recorded in `KNOWN_GAPS.md` (G4 through G14) remain in
  force.
