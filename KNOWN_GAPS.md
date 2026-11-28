# Known gaps between this repository and Chapter 3

Chapter 3 (Materials and Methods) is the specification this pipeline implements.
The chapter is **not** copied into this repository: a second copy would drift from
the memoria, and where the two disagree the chapter wins. What is recorded here is
the places where the code is knowingly **behind** the chapter, so that the
difference is visible rather than discovered during a run.

Each entry states what the chapter requires, what the repository currently does,
and what has to change. An entry is deleted only when the code matches, and the
commit that deletes it is the evidence.

Opened 21 November 2026, against the chapter as of 12 November 2026.

---

## G1 — The third search region is missing from the configuration

**Chapter.** §3.3.2, "A third search region", settled 11 November. Ivosidenib
binds centrally on the two-fold axis rather than in either Arg119 sub-pocket, and
its 41 atoms fall inside the union of A501 and B506 but inside neither one
individually (B506 misses a single atom by 0.23 Å, A501 misses nineteen). Since
the search places a whole ligand inside one region or not at all, **without a
third region the screen is structurally incapable of finding a compound that
binds the way an approved IDH1 inhibitor binds.** The region is centred on the
transplanted ivosidenib centroid at (12.52, −33.21, 5.06) with a side of
16.232 Å at the analytic ceiling.

**Repository.** `config/box_orientation.yaml` defines two copies, A501 and B506,
written by `pipeline/01_receptors/06_close_box.py` on 1 November. The third
region post-dates it and was never generated.

**Consequence if left.** Poses per compound are 18, not the 27 the chapter
specifies throughout §3.5 and §3.6. Every pose count, filter count and cost
estimate downstream is computed against the wrong denominator.

**To change.** Generate the third region by the same procedure as the other two,
including the degeneracy tie-break, and record its differing provenance: A501 and
B506 derive from 6IO0's own deposited coordinates, whereas this centre comes from
a C-alpha superposition of 8T7O onto 6IO0 at 2.09 Å RMSD and therefore carries
that alignment error.

---

## G2 — The pose rule lacks its dual-allosteric tie-break

**Chapter.** §3.3.2, "The pose classification rule", addition forced by the test.
Ivosidenib classifies as **both** allosteric-A and allosteric-B, qualifying
through both chains' tryptophan pairs. The resolution: a pose qualifying for both
is assigned to the subunit whose Arg119 is nearer; where neither Arg119 is within
4.5 Å, it is assigned by nearest pocket centroid **and flagged**, since an
axis-straddling pose is a distinct binding mode worth seeing rather than silently
bucketed.

**Repository.** `pipeline/01_receptors/06_close_box.py` implements the rule and
flags the allosteric-plus-catalytic conflict, which is the case the rule was
written to anticipate. The dual-allosteric case is not handled.

**Consequence if left.** A pose binding the way ivosidenib binds is assigned to
one subunit arbitrarily, by whichever branch the code evaluates first, and is not
flagged. The binding mode that motivated G1 would then be invisible in the output.

**To change.** Add the tie-break and the flag, and extend the rule's test to the
ivosidenib copy, which is the reference case that produces it.

---

## G3 — Library protonation uses SMARTS rules at pH 7.4, which §3.2.2 supersedes

**Chapter.** §3.2.2. Protonation is by **Dimorphite-DL at pH 7.2 ± 0.5**,
enumerating states, with all states docked and the best per compound kept. Two
reasons are given, and both matter. RDKit has no pKa model, so a rule-based
assignment "could not honestly be written up as pH-resolved". And the pH is 7.2,
not 7.4, because IDH1 is cytosolic, so binding happens inside the chondrocyte and
cytosolic pH is about 7.2; 7.4 is plasma pH, which would be convention rather
than justification.

**Repository.** `pipeline/02_library/02_standardise.py` applies SMARTS rules at
pH 7.4. Its own module docstring says this is not a pKa prediction and that a
group with a pKa near 7.4 is not resolved by it, so the script is honest about
what it does; the chapter has since replaced the approach.

**Consequence if left.** This is upstream of everything. Enumerating states
changes the number of records entering the screen, so the attrition table of
§3.2.2, the box exceedance fractions of §3.3.2 and every compute estimate are all
computed against a library that the methods chapter no longer describes.

**To change.** Add Dimorphite-DL, re-run stage 02 from `data/raw/`, and report
how many compounds yielded more than one state, which §3.2.2 asks for explicitly.
The existing attrition table is superseded, not corrected: it is the output of a
different procedure.

---

## Not gaps, recorded so they are not mistaken for gaps

- **`config/box_orientation.yaml` carries `applied: false`.** That is correct and
  deliberate. The transform must be applied to receptor, both ligand copies,
  cofactor and poses together or not at all.
- **`pyproject.toml` lists only numpy and rdkit.** Dependencies are added with
  `uv add` as each stage reaches them, so that the toolchain is justified in
  Materials and Methods before it is fixed here. An empty-looking list is the
  convention, not an omission.

---

## G4 — Residue 132's hydrogens protrude into five site regions

**Opened 22 November 2026**, by the verification in
`pipeline/03_validation/01_prepare_receptors.py` rather than by reading.

**Chapter.** §3.3.2 sizes each region as `side = 2 x min over residue-132
HEAVY atoms of ||a - c||`. Heavy atoms, explicitly, which is also what the
pre-registered self-test reproduces.

**What the measurement shows.** The docked receptor is protonated, and
hydrogens sit about 1 A beyond the heavy atoms they hang off. So residue 132's
hydrogens can fall inside a box its heavy atoms are excluded from, and in five
of the nine site regions they do:

| Region | Hydrogens inside | Deepest |
|---|---|---|
| 6U4J A | 1 | 0.01 A |
| 6U4J B | 1 | 0.03 A |
| 6U4J X | 1 | 0.85 A |
| 8T7O B | 2 | 0.90 A |
| 8T7O X | 2 | 0.69 A |

**6IO0, the only R132C entry and the primary receptor, is clean**: zero
hydrogens inside any of its three regions. The protrusions are all in the
R132H proxies, where His132 is a larger residue than Cys132.

**Why it is not being fixed by re-deriving the boxes.** Re-sizing on protonated
coordinates would change a rule the chapter states, invalidate every
pre-registered self-test value, and make the regions depend on which
protonation tool was run. The box was never the guard against a pose reaching
residue 132: the **4.5 A contact rule** applied after docking is, and it
operates on the pose, not on the box.

**Consequence if left.** A pose could in principle make van der Waals contact
with a hydrogen of residue 132 while lying inside a region defined to exclude
that residue. Such a pose would be caught by the contact rule and classified
`catalytic`, so it would not be ranked as allosteric; but the claim "the
region excludes residue 132" is true of heavy atoms only and must be written
that way.

**To change.** Nothing in the geometry. The methods text must say *heavy
atoms* wherever it says the regions exclude residue 132, and quote the
measured hydrogen protrusion. The per-region counts are in
`data/interim/docking/receptors/manifest.json`.

---

## G5 — The scoring cannot rank ivosidenib's binding mode

**Opened 22 November 2026**, by the redocking validation (§3.4).

**What was measured.** Each deposited ligand copy was rebuilt from its
chemical component definition, given a fresh conformer and docked back into
its own structure.

| Copy | Drug | Top pose | First under 2 A |
|---|---|---|---|
| 6IO0 A501 | compound A | 1.05 A | rank 1 |
| 6IO0 B506 | compound A | 0.67 A | rank 1 |
| 6U4J A503 | olutasidenib | 0.23 A | rank 1 |
| 6U4J B504 | olutasidenib | 0.29 A | rank 1 |
| 8T7O A502 | ivosidenib | **4.15 A** | **none** |

**At exhaustiveness 8 this looked like undersampling.** All nine poses lay
between 3.49 and 6.99 A, so the crystal pose was never sampled. Ivosidenib
has 7 rotatable bonds and 41 heavy atoms in a 21.3 A box, against
olutasidenib's 3 and 25 in 18.4 A, and it cost 220.7 s against 68.0 s.

**At exhaustiveness 64 the search finds it, and the scoring rejects it.**
Best of nine improves from 3.49 A to **1.87 A**, which is inside the
criterion. That pose ranks **fifth**. The pose ranked first is the same 4.15 A
pose found at exhaustiveness 8, with identical coordinates and scores, ahead
of the near-native pose by 0.21 kcal/mol of Vina score and 0.025 of CNN score.

**So the failure is discrimination, not sampling**, and more search will not
fix it. The top pose being identical at both settings means this is a stable
preference of the scoring function rather than noise.

**Consequence if left.** Ranking on the top pose alone will miss compounds
that bind the way ivosidenib binds, and will miss them silently: every pose
in that set scores between -9.0 and -10.0 kcal/mol with CNN scores of 0.88 to
0.99, indistinguishable from the four copies that are reproduced correctly.
One of the three approved IDH1 inhibitors binds this way.

**To change.** Carry several poses per compound into the pose classification
rule rather than the top pose only. The poses are already computed, so this
costs nothing in docking time. The number carried is a parameter that belongs
in config and in the methods, and the honest statement of the bound belongs
in the results chapter whatever is chosen.

## The per-molecule conformer timeout does not work

Found 25 November 2026, while re-running `03_conformers.py --retry-failed`.

`_embed_one` sets `signal.alarm(budget)` and treats `_Timeout` as a named
failure. **That cannot interrupt RDKit.** A Python signal handler only runs
between bytecode instructions, and `EmbedMolecule` is a single long C++ call,
so the alarm is delivered and then waits for control to return to the
interpreter. If one embedding call does not return, neither does the handler.

Observed: a retry at the configured 120 s budget was still running after
**94 minutes**, with seven of eight workers idle and one stuck on a single
molecule. Killed.

Why the earlier runs looked fine: with a 1 s budget the alarm fires at the
first return to Python, which happens between the ten conformer attempts, so
it appears to work. The longer the budget, the more likely a run enters a
single call that outlasts it.

**What this does and does not affect.** It does not affect the library:
`library_3d.sdf` has 5,381 records and the 26 failures are real, having also
failed a 900 s run. It affects the *reason text* recorded for those failures,
which currently reads "exceeded 1s" because a throwaway test overwrote a
stronger result, and it means the budget in `config/library.yaml` is not
enforceable as written.

**The fix** is to run each embedding in a child process and kill the process
on timeout, rather than relying on a signal inside it. Not done: the library
is built and correct, and this only matters when records are retried.

Mitigated meanwhile by recording `timeout_s` as its own column in
`results/tables/library_embedding_failures.csv`, so a run at a short budget
can no longer be mistaken for a thorough one.

---

## G6 — The screen has no negative control set

**Chapter.** §3.6 asks the ranking to be assessed, and an assessment of a
virtual screen conventionally rests on enrichment: how far the ranking lifts
known actives above compounds that are not expected to bind. Enrichment needs
a population of the latter.

**Repository.** There is none. The whole control set is the four approved
mutant-IDH1 inhibitors already in the library: three positives
(olutasidenib, ivosidenib, vorasidenib) and enasidenib, which is **not** a
negative (see `config/docking.yaml`, `controls.enasidenib_status`: it inhibits
mutant IDH1 at 48 to 78 µM against 0.1 to 0.32 µM for IDH2 R140Q, roughly 150
to 500 fold weaker, and those numbers are measured on R132H). Of the three
positives, only **vorasidenib** is a prediction rather than recall, the other
two having been docked into their own co-crystals.

So every comparison in stage 04 rests on **one** clean positive and **zero**
negatives. No enrichment factor, ROC AUC or BEDROC appears anywhere in the
stage, and none may be added on this control set.

**The fix** is a property-matched decoy set: for each positive, draw compounds
from the same library matched on heavy-atom count, molecular weight and
calculated logP, and docked through exactly the same pipeline so the
comparison is like for like. Property matching is the point, since an
unmatched decoy set measures the size bias that stage 04 already quantified
(ρ −0.34 to +0.87 depending on the score) rather than the method's
discrimination. Not started.

**Mitigated meanwhile** by stating the absence everywhere a control is shown:
`controls.negative_set_absent` in the config, and in the viewer's screening
page under the control table.

---

## G7 — The primary score was selected on the controls it is then judged by

**Chapter.** §3.6 requires the ranking's score to be chosen and justified.

**Repository.** It is chosen and justified, in `config/docking.yaml` under
`ranking:`, and the justification is sound as far as it goes: of the four
available scores, CNNscore ranks the known inhibitors best, places the one
clean positive at the 0.1st percentile against the weak control's 7.7th, and
gets ivosidenib's sub-pocket right where CNN_VS does not.

**But the deciding measurements are control positions, and those same controls
then appear at the top of the shortlist** (olutasidenib 1st, vorasidenib 6th).
That is selection on the test set. Their positions are therefore not
independent evidence that the method finds unknown binders, and the memoria
must not present them as validation. With one clean positive there is nothing
to hold back as a test set, so the circularity cannot be removed by splitting
the controls.

**The fix** is an orthogonal method that was not tuned here, run on the
shortlist: co-folding, which uses no receptor structure and no docking score,
and can be given the R132C sequence directly rather than an R132H proxy.
Awaiting a go-ahead, since it costs money.

**Mitigated meanwhile** by `controls.selection_on_controls` in the config and
by a named paragraph in the viewer's screening conclusion, so the limitation
travels with the result instead of being discovered by a reader.

---

## G8 — No clean positive control is possible on this target, and ours exists by accident

**Chapter.** §3.6 asks the screening protocol to be validated. Validation of a
virtual screen normally means showing it recovers known actives that the
method had no way of knowing about.

**Repository.** The PDB was surveyed on 27 November 2026 (UniProt O75874, 64
human IDH1 entries, recorded in `config/receptors.yaml` under `pdb_census`).
**Every approved mutant-IDH1 inhibitor is crystallised in this pocket:**

| Drug | Ligand | IDH1 entries | Released |
|---|---|---|---|
| olutasidenib | PWV | 6U4J | 2019 |
| ivosidenib | IV3 | 8T7O | 2023 |
| vorasidenib | 9UO | 6ADG (3.00 Å), 6VEI (2.10 Å) | 2018, 2020 |

So **no method trained on the PDB can have a positive control on this target
that it has not already seen.** That is a property of the target, not a flaw
in this pipeline, and it must be stated in the methods rather than left for a
reader to discover. In particular it means an orthogonal co-folding run can
arbitrate *poses* but cannot *validate* the screen.

**What this screen has, and how nearly it did not.** Vorasidenib's rank is a
prediction only because 6VEI is not in the receptor set. 6VEI is 2.10 Å,
better than 6U4J (2.11) and level with 8T7O (2.05), so there was no quality
reason to exclude it, and **6ADG, 6VEI and 6VG0 appear nowhere in this
repository before 27 November 2026.** The one clean control in the whole
screen was an oversight. It is now recorded as a deliberate hold-out in
`config/receptors.yaml` under `withheld`, with the consequence stated: adding
6VEI gains a fourth receptor and destroys the only control.

**The one compound that cannot be memorised** is enasidenib, whose sole
deposited appearance is 5I96, an IDH2 structure. It binds mutant IDH1 only at
48 to 78 µM, so it tests a low bar, but one no amount of recall can clear.

**The fix** is partly impossible. What can be done, and has not been: state
the limitation in Chapter 3; keep the hold-out; and use enasidenib as the
unmemorisable low-bar control for any PDB-trained method applied later. See
also **G6** (no negative control set) and **G7** (the score was selected on
these same controls).

---

## G9 — A flagged pose has no resolution procedure, and the method that
was to provide one has now been tried and found unfit

**Chapter.** §3.3.2 and the stage 01 pose rule: a pose that is both allosteric
and catalytic is "flagged for inspection, never silently assigned".

**Repository.** The flagging works and the flag travels with the compound.
Since 27 November 2026 a flagged pose stays in the ranking carrying its mark
(`shortlist.flagged_handling: flag_in_place`) instead of being moved to a
parallel list; **16 of the top 100 are flagged**, and 34 more flagged
compounds rank below the cut, 50 in all. **What has never happened is the
inspection.** Nothing decides whether a given flagged pose is an allosteric
binder that reaches or a catalytic-site binder that happens to touch a
tryptophan.

**What the consequence now is.** Under the previous handling the top 100 could
be described as purely allosteric and the ambiguity sat off to one side.
It cannot be described that way any more: **the top 100 contains 16 compounds
that touch residue 132**, and the memoria must say so wherever the list is
presented. That is the honest cost of the change, and it was accepted
deliberately, because the separate list made the flag look like a verdict the
measurement does not support.

**What is known about them**, from the dated run in `logs/`: all 50 contact
residue 132 in the *same* chain as their allosteric anchor, none bridges the
two pockets, and the median pose puts **2 atoms** within 4.5 Å of residue 132
against a median of **56% of the ligand** against the allosteric anchors.
Twenty of the fifty are flagged by a **single atom** and eighteen come no
closer than 4.0 Å. For comparison, **all five deposited ligands have zero
atoms within 4.5 Å of residue 132**, at 5.79 to 6.41 Å.

**Why it cannot simply be thresholded.** The rule discriminates on 1.29 Å of
margin (5.79 Å for the nearest crystal ligand against a 4.5 Å cutoff) while
redocking error across the five references runs 0.23, 0.29, 0.67, 1.05 and
**4.15 Å**. Ivosidenib is the proof: its crystal pose is 6.09 Å from residue
132 with no contact, its docked pose 3.47 Å with three atoms, and that docked
pose is the 4.15 Å redocking failure. **A pose error of the size this method
actually makes is enough to manufacture the contact.** Any relaxed threshold
would be chosen after seeing the numbers above, which is the tuning trap of
G7, and there is no measured anchor for a relaxed rule: the deposited ligands
give zero contacts, which anchors the strict rule and nothing else.

**The fix was to let an independent method arbitrate** rather than a
threshold or an eye. That has now been tried, and it did not work. Boltz-2 ran
on the full top 100 on 27-28 November 2026 (`config/boltz2.yaml` `measured`,
`results/tables/boltz_results.csv`, 8.3 h on a rented RTX A6000) and the same
stage 01 rule was applied to the co-folded complexes through `tfm.siterule`,
so both tracks are judged by one piece of code. Three reasons it does not
settle anything, in order of how fatal they are:

1. **The arbitrator's predictions are mostly not physically valid.** Of the
   15 flagged compounds in this set, **14 fail PoseBusters**, overwhelmingly
   on `minimum_distance_to_protein`: measured heavy-atom contacts down to
   2.10 Å, mostly against Glu277 and Ser280. Across all 100 predictions 61
   fail and 37 pass. The evidence that would resolve the flag is largely
   evidence that cannot be used.
2. **It disagrees with the docking as often as it agrees.** Identical pose
   verdict on **52 of 100**, and the affinity order is statistically
   independent of the docking order (Spearman +0.133, p = 0.189, n = 99). A
   second opinion that correlates with the first at chance level arbitrates
   nothing.
3. **Its own controls fail, which G8 predicted and the run made worse.** The
   three approved R132C inhibitors come out at ranks 1, 64 and 100 of 100
   (vorasidenib, olutasidenib, ivosidenib). A method that puts an approved
   inhibitor of this exact mutant last cannot be trusted to rule on which of
   our poses reaches residue 132.

On the flag itself it reproduces the residue-132 contact for only **2 of 15**
(imidaprilat and ertugliflozin, and those two go deeper than the docking did,
9 and 7 atoms against 2 and 6), calls 7 allosteric-only and 6 neither. Taken
at face value that would clear 13 of the 15, which is exactly the conclusion
points 1 to 3 forbid drawing.

**So G9 stays open, and is now closed to this line of attack.** The gap is no
longer "an independent method has not been tried"; it is "the independent
method available was tried and is not fit to arbitrate on this target". That
is a reportable result rather than an omission, and the memoria should carry
it as one. The flag continues to be carried, the depth behind it is shown per
compound in the viewer, and no flagged compound is presented as a clean
allosteric hit.

---

## G10 — M1's enrichment half was never run, so the go/no-go gate is half-open

**Chapter.** §3.4.4 defines "validated" before any result exists, and it has two
conditions: redocking RMSD ≤ 2 Å in at least two of the three cases, **and** at
least two of the three actives ranking in the top 10% of a combined
active-plus-decoy set. §3.4.3 specifies that set: actives from ChEMBL's
mutant-IDH1 query (the three approved drugs, the three in development, and
published medicinal-chemistry series) against decoys generated with DeepCoy,
property-matched on molecular weight, logP, rotatable bonds, net charge and
hydrogen-bond counts. M1 (20 November 2026) is the milestone this gates.

**Repository.** The redocking half passed: olutasidenib 0.234 and 0.286 Å, AOU
1.048 and 0.668 Å, ivosidenib 4.15 Å, so two of three molecules and four of
five copies. **The enrichment half has never been attempted.** There is no
decoy set, no extended active set and no enrichment figure anywhere in
`results/tables/`. The screen was run with the gate half-open.

**Why it matters more than it sounds.** Redocking validates *pose accuracy*.
Enrichment is the only test that validates *ranking*, and the deliverable of
stage 04 is a ranking. Nothing currently in the repository tests the thing the
top 100 actually is. It would also partly cure **G7**, because the active set
would be larger and different from the four compounds `ranking.primary` was
selected on, making it genuine validation rather than a restatement.

**The fix** is bounded: roughly 1,000 to 1,800 docking runs through the
existing pipeline, perhaps 8 to 15 GPU-hours. **Deliberately deferred on 27
November 2026** in favour of stage 05, which had not been started with M3 due
on 23 December. **The memoria must therefore state that M1 was partially
satisfied, and why**, rather than leaving a reader to assume both halves were
met. That paragraph is not optional.

---

## G11 — Cross-docking was specified and never run

**Chapter.** §3.4.2, reduced by C7 from six runs to two: AOU into 6U4J and
olutasidenib into 6IO0. Ivosidenib is excluded because its site does not
coincide with 6IO0's, so pairing them would measure a site mismatch rather
than the protocol's tolerance of pocket adaptation.

**Repository.** Not run. `results/tables/` holds `validation_redock.csv` and
its three variants, but no cross-docking table and no script for one.

**Why it is worth the two runs.** Redocking returns each ligand to its own
structure, which is the easy case: the pocket was moulded around that exact
molecule. Cross-docking makes each ligand enter a pocket shaped by a different
one, **which is the situation every library compound faces**. It is the
cheapest test in the chapter and the one that most closely resembles what the
screen actually does. §3.1.5 has already measured that this pocket rearranges
3.22 and 3.50 Å across the pocket-lining Cα atoms between chemotypes, so a
poor result is partly expected and is a diagnostic rather than a gate.

**The fix** is two docking runs. Not done.

---

## G12 — Run-to-run variance was specified and never measured

**Chapter.** §3.3.3: dock a sample of around 50 compounds three times with
different seeds and report the standard deviation of the best score per
compound. "If that variance is comparable to the gap between adjacent ranks in
the shortlist, the ranking is less precise than it looks, and that should be
said in the Discussion rather than discovered by a reader."

**Repository.** Not run. The screen used a single fixed seed, recorded, and no
replicate exists.

**Why this one may be damning.** Vina-family search is stochastic, and the
chosen score saturates: the top 100 spans **0.9956 to 0.9434**, so adjacent
ranks differ by roughly 0.0005 and 33 values in the top 200 are shared by more
than one compound. If seed-to-seed scatter exceeds that, the order inside the
top 100 is noise. We now have one comparable measurement and it is not
reassuring: `09_protonation_sensitivity.py` found that restricting to the
predominant protonation state moves the median top-100 entry 20 places, with
18 of 100 moving more than 200. Seed noise has never been measured at all.

**The fix** is about 450 runs (50 compounds × 3 regions × 3 seeds), which is
cheap and needs no new code beyond a seed loop. Not done. Until it is, the
memoria must treat the top 100 as a **set** rather than an order, except at
the head, where `09_protonation_sensitivity.py` showed ranks 1 to 28 are
stable under the one perturbation that has been tested.

## G13 — A third of the shortlist has no FDA label, so SO3.1 cannot reach it

**Measured** 28 November 2026 by `pipeline/05_safety/02_fetch_labels.py`, the
openFDA Drug Product Labeling API, retrieval date recorded per file in
`data/raw/openfda/PROVENANCE.md`.

**Chapter.** SO3.1 is to "extract the regulatory paediatric status of each
shortlisted candidate", and §3.8 makes the FDA prescribing information the
source, following chapter 1 §1.1, which already uses it for the three approved
inhibitors.

**Repository.** 68 of the top 100 returned at least one label. **32 returned
none**, in two kinds:

- **13 are withdrawn** (triparanol, benzbromarone, benziodarone, nialamide,
  glafenine, cloforex, metabromsalan, naftazone, lumiracoxib, veralipride,
  flumexadol, rimonabant, phenformin). For these the absence *is* the
  regulatory status and nothing is missing.
- **19 are approved only outside the United States** (sulpiride, halofantrine,
  bromazepam, fenticonazole, fluspirilene, bromodiphenhydramine, ketanserin,
  enoximone, imidapril, chlorphenoxamine, methyldopate, haloprogin,
  gliclazide, sulfabenzamide, epalrestat, lormetazepam, tofogliflozin,
  amprenavir, isoconazole). For these SO3.1 is **not answered**, only
  unanswerable from this source.

§3.2.1 anticipated the second case exactly, writing that such a compound is
"reported as 'approved elsewhere, no US label' rather than dropped", so the
handling is as specified. What was not anticipated is the **size**: 19% of the
shortlist, and they are not at the bottom of it. Sulpiride is rank 8,
halofantrine 10, bromazepam 11 and fenticonazole 12, so four of the top twelve
have no US regulatory status at all.

**Why it bites.** Four of the nine non-control compounds in the top 12 are in
this set, and the azole cluster that dominates the head of the ranking loses
fenticonazole and isoconazole to it. Any statement of the form "n of the top
100 have paediatric authorisation" therefore has a denominator of 68, not 100,
and the memoria must say so.

**The fix, not done.** A second regulatory source for the 19, the obvious
candidate being the EMA's published medicine tables, which carry a paediatric
indication field. This was considered and not built: it is a second source with
its own retrieval, its own provenance and its own vocabulary to reconcile
against the FDA ladder, and T5 runs to 11 December. Until it exists, the
regulatory axis is a US-only axis and is reported as one.

SO3.2 does not rescue them, and an earlier version of this entry said it did.
The registry half was *searched* for all 100, which is not the same as reaching
them: of the 32 compounds with no US label, **17 appear in no confirmed study
at all and 9 only in adult studies**, so just **6 have any paediatric registry
evidence** (sulpiride, benzbromarone, lumiracoxib, gliclazide and epalrestat at
`paediatric_study`, amprenavir at `paediatric_results`), and **none of the 32
has a counted under-18 enrolment**. For 26 of the 100 both axes are silent, and
that is the finding, not a coverage note.

## G14 — 17 compounds post paediatric results in a form the pipeline cannot count

Found 28 November 2026 by reviewing stage 05 rather than by running it, and
recorded here rather than fixed because fixing it is a parser, not a patch.

The exposure tier `enrolled_children` requires the registry's standard
`<=18 years` baseline category. 17 compounds have posted paediatric baseline
data that carries **no such band**, and they are now their own tier,
`paediatric_results`, instead of being filed with the counted ones. Bosutinib
and vorasidenib are both in it, and both matter: bosutinib is on the
four-compound dominance frontier and vorasidenib is a positive control.

Those studies do report age. They report it as a continuous mean, or in their
own custom bands ("Children (1-11 years)", "6 to 11 years"), neither of which
this pipeline parses, because a custom band has no controlled vocabulary and
each one would have to be read and mapped by hand. So for these 17 the
statement "children were enrolled" is almost certainly true and is not
*counted*, and the memoria must not quote them in any sum of under-18
participants.

**The fix, not done.** Parse `Age, Continuous` means and hand-map the custom
category titles for these 17, which is perhaps 40 baselines to read. It would
move some of them up a tier and change no verdict on the regulatory axis.

**The narrower residue.** Confirmation against intervention names is now a
word-boundary match, which separates amprenavir from fosamprenavir, amlodipine
from levamlodipine and lorazepam from methyllorazepam. It still cannot separate
a name that is a whole word inside a longer phrase: a study naming its
intervention "miconazole 2,6-isomer" (which is isoconazole) would confirm as
miconazole. No study in this set does, so the residue is theoretical, but it is
the limit of the method rather than an oversight.
