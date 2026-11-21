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
