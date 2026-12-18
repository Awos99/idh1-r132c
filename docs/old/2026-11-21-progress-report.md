> **Historical record.** This file describes an earlier iteration. See the [current guide](../README.md) before interpreting counts or using commands.

# What was built on 21 November 2026, and why

A plain account of the session: what exists in this repository now, what each
decision was for, what testing found, and what is still open. Written because
the sequence of choices was not obvious from the outside.

Two pipelines were in scope. **The drug library** (Chapter 3 §3.2) is built and
running. **The search regions** (§3.1, §3.3.2) is started and has passed its
first checks. Nothing has been docked.

---

## 1. Why the repository was restarted

The previous `02 - Code` was six investigative runs that argued their way to an
answer: measure the pocket, discover the box cannot be both library-sized and
site-specific, rotate the box, find the analytic ceiling, close the definition.
That was the right shape for *finding* the answer and the wrong shape for
publishing it.

Chapter 3 says so in its own words, in §3.1.3b: the checks are to be rebuilt
"as part of the same scripted pipeline so that every number in the chapter comes
from one reproducible run rather than from several ad-hoc ones".

So the old repository was moved to `02 - Code - archive/` and a fresh one
created. The archive is intact, 11 commits, and remains the provenance record
for the receptor numbers already quoted in Chapters 2 and 3.

**`data/raw/` was carried over rather than re-downloaded.** All twelve files
were hash-checked against their own `PROVENANCE.md` before the copy and again
after. This is not caution for its own sake: ChEMBL issues new releases and PDB
entries are revised, so a re-download would silently change the library
underneath results already reported. The memoria states what was true when the
work ran.

The [repository](https://github.com/Awos99/idh1-r132c) was **private** at the time of this report. Licence
is deliberately not chosen yet; that decision belongs before it goes public, not
before it exists.

---

## 2. Where the screen will actually run

Not settled, deliberately, and this is the one place where the answer is
"measure first".

Gnina, which Chapter 3 §3.3.1 names for the whole docking pipeline, documents
Ubuntu and WSL only, requires CUDA to build, and has no macOS build. Boltz-2
wants a GPU too. This machine is an M3 with 8 cores and no NVIDIA card, so the
whole of §3.3 to §3.6 has nowhere to run locally.

The options were priced:

| Option | Rate | Trade-off |
|---|---|---|
| Colab Pro, L4 | ~$0.17/h | Cheapest GPU; no Docker; sessions die; needs a human to click |
| RunPod RTX 4090 | ~$0.34/h | SSH from this terminal, unattended runs, per-second billing |
| Hetzner CCX33 | ~$0.25/h | Persistent, cheap, CPU only, so no GPU for Boltz-2 |

Whole-project cost is likely under €50 either way, so cost is not the deciding
factor. Attention is: Colab needs someone present to restart dropped sessions,
a rented box does not.

**The decision is deferred to a measurement.** A timing run of about 20
compounds on Colab's free tier turns the estimate into a number, and that run
doubles as the seed-variance check §3.3.3 requires anyway. If the screen is
under four hours, Colab Pro is fine; if it is ten or more, the rented box wins.

The repository is written so this choice does not matter: nothing under
`pipeline/` knows where it is running, and all input and output goes through one
root path passed in at the call.

---

## 3. What the repository contains

```
config/      parameters as YAML, so Materials and Methods quotes a file
env/         how the environment is built, and non-PyPI tool provenance
runtime/     the only place that knows where code runs
src/tfm/     shared helpers: paths, run logging, structure parsing
pipeline/01..06   the six stages, in run order
data/raw/    immutable, hash-recorded, never written to by a stage
data/interim/, data/processed/   rebuildable from raw
results/     tables and figures that reach the memoria
logs/        every run, dated, with its config hash and its counts
app/         one React viewer, a section per stage
```

Two conventions carried over from the archived work because they earned their
place:

- **Coordinate files are parsed in readable Python plus NumPy**, not through a
  structural-biology framework, so every reported number traces to a column in a
  file with a recorded SHA-256.
- **Anything load-bearing is verified a second way.**

---

## 4. The drug library, step by step

Four scripts in `pipeline/02_library/`. Every parameter is in
`config/library.yaml`.

### 4.1 Fetch, and why it does nothing

`01_fetch.py` normally verifies and stops. It re-downloads only if the extract
is absent. Running it today checks all six ChEMBL files against their recorded
hashes and reports a no-op, which is the correct outcome.

### 4.2 Standardise

`02_standardise.py` turns 4,225 ChEMBL records into dockable molecules:

1. **A single discrete organic molecule.** Drops records with no deposited
   structure, inorganic flags, non-`MOL` structure types, proteins and
   oligosaccharides, and isotope-labelled entries.
2. **Salts, counter-ions and mixtures.** Strips to the largest organic fragment;
   drops genuine multi-component mixtures.
3. **Neutralise, then canonical tautomer.**
4. **Deduplicate substances** on the InChIKey of the neutral parent.
5. **Protonation states** by Dimorphite-DL at pH 7.2 ± 0.5.
6. **Stereoisomers** for unassigned centres, capped at 4 isomers.
7. **Drop records that came out structurally identical.**

Two things are worth stating because they are easy to get wrong.

**The pH is 7.2, not 7.4.** IDH1 is cytosolic, so binding happens inside the
chondrocyte, and cytosolic pH is about 7.2. 7.4 is plasma pH, which would be
convention rather than justification.

**Nothing is filtered on drug-likeness.** No Lipinski, Veber, PAINS or size cut.
This is not laziness: the thesis premise is that compounds discarded by
potency-driven oncology development may suit a benign lesion, and filtering on
the descriptors that drove that development would reintroduce the exact bias the
work exists to escape.

### 4.3 Conformers

`03_conformers.py` builds 10 conformers per record with ETKDGv3, minimises with
MMFF94 and keeps the lowest in energy.

One conformer is enough because Vina re-samples every acyclic torsion during
docking. It does **not** re-sample ring puckers, so a ring-flexible compound
enters the screen as a single pucker. That is a declared limitation.

Embedding failures are retried with random coordinates and whatever still fails
is **listed by name**, because the failures are not a random sample: large
macrocycles belong in the size tail and compact bridged polycyclics belong near
the median, so a silently shortened denominator biases the size statistics in
both directions at once.

The step runs in parallel and was verified to give an **identical** geometry
table on 1 worker and on 7, because a result that moved with the core count
would make every downstream distance irreproducible.

### 4.4 Export

`04_export_app.py` reshapes the output for the viewer and registers the stage in
a manifest. It computes nothing.

---

## 5. What testing found

Four defects. Three are fixed. The fourth is open and needs your decision.

### D1. The tautomer canonicaliser was destroying stereochemistry

RDKit's `TautomerEnumerator` strips defined sp3 and double-bond stereochemistry
with its default parameters. On a 150-compound sample the unassigned-centre
count went from **43 to 65**. Tetracycline lost all four of its centres.

Those wiped centres were then re-enumerated by the stereo step into up to four
isomers each, so the library would have contained structures that are *not the
approved drug*, docked under its name.

Fixed with `tautomerRemoveSp3Stereo = False` and `tautomerRemoveBondStereo =
False`, recorded in config. The count becomes 42 and the canonicaliser still
normalises tautomer form, so it is still doing its job.

### D2. Deduplication was discarding the protonation states it had just built

InChI normalises net-neutral zwitterions to their neutral form, so the
zwitterion and the neutral form of an amino-acid-like drug share **one
InChIKey**. Deduplicating after protonation therefore deleted enumerated states,
and which one survived depended on iteration order.

Fixed by deduplicating the *substance* on the neutral parent, before
enumeration. That is what §3.2.2 means by deduplication, and it protects the
states.

A side effect worth knowing: this is why the substance count (2,114) is lower
than the archived run's 2,967. The archived run never deduplicated substances,
so its figure counted salt-form duplicates of the same drug as separate
compounds. Spot-checking confirms the merges are of the right kind: amphetamine
sulfate onto amphetamine, saquinavir mesylate onto saquinavir.

### D3. A size threshold was deciding what counted as organic

A 7-heavy-atom threshold written for *mixture detection* was also being used to
decide whether a record had any organic component. It dropped **hydroxyurea,
cysteamine, glycine and DMSO**, which are approved drugs, on a size criterion
that §3.2.3 explicitly forbids.

Fixed by separating the two tests. Organic is now decided on composition alone;
the size threshold decides only whether a second fragment is a substance or a
counter-ion.

### D4. OPEN: enumerated charge is not the same as reported charge

Dimorphite-DL produces **1,608 anionic records out of 5,407**. The breakdown:

| Group | Records | Substances | pKa | Should be ionised at pH 7.2? |
|---|---|---|---|---|
| Carboxylate | 604 | 343 | ~4 | Yes |
| Phenolate | 479 | 176 | ~10 | No |
| Amide N⁻ | 295 | 151 | ~15-17 | No |
| Sulfonamide N⁻ | 160 | 103 | ~10 | Mostly no |
| Aromatic N⁻ | 135 | 80 | varies | Only tetrazoles |

This is **not a bug in Dimorphite-DL**. It uses broad per-substructure pKa
ranges and enumerates every *plausible* state, not only the dominant one.
Ibuprofen correctly yields only its anion; paracetamol yields both states even
though it is about 99.5% neutral at this pH. Turning its `precision` parameter
off changes nothing, so this is the intended behaviour.

The error is a conflation, and it is mine: **docking every plausible state and
reporting a compound's charge are two different questions.** §3.2.2 asks for the
first. §3.7.1 asks for the second, as one of the three reported axes.

It matters beyond bookkeeping. §3.7.2's argument rests on ivosidenib and
olutasidenib both being **neutral** while both binding this pocket, which is
what makes the Arg119 salt bridge "one binding mode among several rather than a
requirement". Our preparation currently emits an anionic olutasidenib, whose
quinolinone N-H has a pKa around 11 to 12. The pipeline and the chapter would
disagree in print.

**Proposed resolution, not yet applied:** keep enumeration for docking, exactly
as §3.2.2 specifies, and compute the *reported* charge from the dominant state
alone. Both numbers get recorded, and the difference is stated rather than
hidden.

**Also noticed while checking:** §3.7.1 specifies net formal charge at pH 7.4
while §3.2.2 fixes protonation at pH 7.2. One of the two should move.

---

## 6. The library as it stands

| Step | Remaining |
|---|---|
| Raw ChEMBL `max_phase = 4` | 4,225 |
| Single discrete organic molecule | 3,223 |
| After salts, counter-ions and mixtures | 2,973 |
| After tautomer canonicalisation | 2,972 |
| **Distinct substances** | **2,114** |
| Protonation states at pH 7.2 ± 0.5 | 3,852 |
| Stereoisomers enumerated | 5,407 |
| **Final library records** | **5,407** |

The first step reproduces the archived run exactly at 3,223, which is a useful
check that nothing drifted in the parsing.

Conformer generation is still running at the time of writing.

---

## 7. The search regions

Started in parallel. Steps 0 to 2 of the brief are built and passing.

- `src/tfm/structure.py`: a readable mmCIF `atom_site` parser, columns resolved
  by declared name rather than position. Heavy atoms only, all alternate
  locations retained, grouping by (chain, residue number, insertion code) and
  never by residue name.
- `config/receptors.yaml`: the entries, the box rule, the tie-break order, and
  every expected value from the brief **pre-registered as a check** rather than
  assumed.
- `pipeline/01_receptors/02_ligands.py`: identifies the reference ligand without
  assuming a code, and stops on any mismatch.

It reproduces, independently from the coordinates:

| Check | Expected | Derived |
|---|---|---|
| 6IO0 ligand | AOU, 2 copies, 33 atoms | AOU, 2 copies, 33 |
| 8T7O ligand | IV3, 1 copy, 41 atoms | IV3, 1 copy, 41 |
| 6U4J ligand | PWV, 2 copies, 25 atoms | PWV, 2 copies, 25 |
| A501 centre | (13.322, −40.855, −0.782) | identical |
| B506 centre | (15.612, −29.582, 4.582) | identical |
| AOU centroid separation | 12.69 Å | 12.69 Å |
| AOU longest dimension | 12.79 / 13.51 Å | 12.788 / 13.509 Å |

Both known traps are handled: 6U4J's `FLC` citrate is on the discard list, and
its NADP reads as **two** groups rather than three, because grouping is by
residue key rather than by name.

**Settled today:** the merged region M will be sized using the p95 longest
dimension of the *rebuilt* library, not the superseded 19.40 Å. The box has to
be sized to the compounds actually being screened. The old value is recorded
beside it.

Still to build: the dimer superposition with both chain mappings, the analytic
box rule with its two independent SO(3) verifications, the self-test gate, then
the ten remaining boxes, the merged region, and the figures.

**The self-test is a real gate.** It either reproduces the two known 6IO0 boxes
to four decimal places or it does not, and if it does not, none of the ten new
boxes get built.

---

## 8. The viewer

One React application in `app/`, not one per stage. The sidebar lists all six
pipeline stages from the start; a stage becomes selectable only when its export
step has registered it in the manifest, so the shape of the whole pipeline is
visible and the unbuilt parts are visibly unbuilt rather than absent.

The library section has a searchable compound list, the prepared 3D structure in
a viewer, the per-compound properties, and the attrition table. Adding the
search regions later is an export script plus one component.

---

## 9. What needs deciding

1. **D4, the charge question.** Enumerate for docking and report the dominant
   state, as proposed above?
2. **pH 7.2 or 7.4 in §3.7.1**, which currently disagrees with §3.2.2.
3. **The runtime**, after the timing measurement.
4. **The licence**, before the repository goes public.

## 10. What happens next

1. Finish conformers, export, and check the viewer renders.
2. Add the identity check against the two crystal ligands: same graph, same
   stereochemistry, same charge. Report ring RMSD as information, not as a
   threshold, because Vina re-samples torsions but not rings.
3. Superposition, box rule, self-test gate.
4. The ten remaining boxes, M, placeability, outputs.
5. Figures.
