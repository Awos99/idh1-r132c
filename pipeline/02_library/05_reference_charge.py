"""Stage 02, step 5: the charge each substance is reported as carrying.

This answers a different question from the library protocol, and keeping
the two apart is the whole purpose of the script.

**The two questions.** For docking we ask "which forms might bind?", and the
answer is every plausible one: Dimorphite-DL enumerates them with deliberately
broad pKa ranges, all are docked, and the best is kept. For the physicochemical
axis we ask "what charge does this substance carry?", and the answer has to be
a single predominant form. Using the enumerated set to answer both is what made
our olutasidenib anionic, which contradicts the binding model's argument that the Arg119
salt bridge is one binding mode among several rather than a requirement, an
argument resting on both approved inhibitors being neutral.

**Nothing here changes the docking input.** The enumerated states stay exactly
as they are. This script only decides what a compound is *called*.

**How the dominant form is chosen.** A group is ionised only if its pKa is far
enough from the pH that the outcome is not in doubt. Carboxylic and sulfonic
acids and tetrazoles are deprotonated; aliphatic amines, amidines and
guanidines are protonated. Phenols, amides, sulfonamides, alcohols and lactam
N-H are left neutral, because their pKa values sit two or more units above the
pH and the deprotonated form is a small minority.

**On the obvious objection.** the library protocol rejected SMARTS rules for protonation, on
the grounds that RDKit has no pKa model so a rule-based assignment "could not
honestly be written up as pH-resolved". That rejection was about generating
docking input, where the whole equilibrium matters and missing a form is
costly. Labelling the predominant form is a weaker claim, and the ambiguity
flag below is what keeps it honest: any compound carrying a group whose pKa
could plausibly sit near the physiological window is flagged rather than
resolved. The methods text must state this distinction, or a reader will think
the rejected approach was quietly reinstated.

**On compartments.** An earlier draft of this script computed two charges, one
at cytosolic pH and one at cartilage-matrix pH. That was dropped. The matrix
figure is a cited range (pH 7.2 to 6.9) rather than a measurement, it overlaps
the cytosolic value, and a shift that small changes the ionised fraction only
for groups with pKa between about 6 and 8. Two columns identical for all but a
handful of compounds would claim a precision the evidence does not support.
Cartilage excludes anions through the fixed negative charge of its sulfated
glycosaminoglycans, not through its pH. So one charge is reported, and the
compounds for which a compartment difference could matter are flagged instead.

Usage::

    uv run python pipeline/02_library/05_reference_charge.py
"""

from __future__ import annotations

import csv
import sys
from collections import Counter
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "src"))

from rdkit import Chem, RDLogger  # noqa: E402
from rdkit.Chem.MolStandardize import rdMolStandardize  # noqa: E402

from tfm import paths  # noqa: E402
from tfm.run import Run, fail  # noqa: E402

RDLogger.DisableLog("rdApp.*")

STAGE = "02_library"
LIB_DIR = paths.PROCESSED / "library"

#: Groups deprotonated at physiological pH. Each carries the typical pKa that
#: justifies it, which is what the methods text cites rather than the SMARTS.
ACIDIC = [
    # (label, SMARTS, pKa, charge per centre, index of the CENTRE atom)
    # The centre atom is what gets claimed, so two hydroxyls on one phosphorus
    # or two SMARTS that overlap cannot each contribute a charge.
    ("carboxylic acid", "[CX3](=O)[OX2H1]", 4.5, -1, (0,)),
    ("sulfonic acid", "[SX4](=O)(=O)[OX2H1]", 0.5, -1, (0,)),
    ("sulfinic acid", "[SX3](=O)[OX2H1]", 2.0, -1, (0,)),
    # Only the FIRST proton. The second has pKa ~6.8 and is flagged below
    # rather than assigned, which is why a bisphosphonate comes out at -2 and
    # not -4.
    ("phosphonic/phosphoric acid (first proton)", "[PX4](=O)[OX2H1]", 2.0, -1, (0,)),
    ("tetrazole (1H)", "c1nnn[nH]1", 4.9, -1, (0,)),
    ("tetrazole (2H)", "c1nn[nH]n1", 4.9, -1, (0,)),
]

#: Groups protonated at physiological pH.
BASIC = [
    # Priority order matters and is top-down: the first rule to claim a centre
    # atom wins. Biguanide must precede guanidine and amidine, because a
    # biguanide is ONE conjugated system that protonates once. Counting its
    # two carbons separately is what made metformin +4 instead of +1 and
    # chlorhexidine +8 instead of +2.
    # Bond orders are written with ~ because the biguanide tautomer varies:
    # metformin deposits as CN(C)C(=N)N=C(N)N, where the bridging nitrogen is
    # doubly bonded, so a pattern fixing NX3 there silently misses it. Both
    # carbons are claimed, which is what stops guanidine and amidine from
    # firing on the remainder of the same conjugated system.
    ("biguanide", "[#7]~[CX3](~[#7])~[#7]~[CX3](~[#7])~[#7]", 12.4, +1, (1, 4)),
    ("guanidine", "[NX3;!$(N[OX2]);!$(N[SX4]);!$(N[CX3]=O)]~[CX3;!$([c])](=[NX2;!$(N[OX2]);!$(N[SX4]);!$([n])])~[NX3;!$(N[OX2]);!$(N[SX4]);!$(N[CX3]=O)]", 12.5, +1, (1,)),
    ("amidine", "[NX3;!$(N[SX4]);!$(Nc);!$(N[OX2]);!$(N[CX3]=O)]-[CX3;!$(C[OX2]);!$(C(=O));!$([c])]=[NX2;!$(N[OX2]);!$(N[SX4]);!$([n]);!$(Nc)]", 11.5, +1, (1,)),
    ("aliphatic primary amine", "[NX3;H2;!$(NC=[O,S,N]);!$(Nc);!$(N[SX4])]", 10.6, +1, (0,)),
    ("aliphatic secondary amine", "[NX3;H1;!$(NC=[O,S,N]);!$(Nc);!$(N[SX4])]", 10.8, +1, (0,)),
    ("aliphatic tertiary amine",
     "[NX3;H0;!$(NC=[O,S,N]);!$(Nc);!$(N=*);!$(N[SX4]);!$([N+])]", 9.8, +1, (0,)),
]

#: Groups whose pKa lies close enough to the physiological window that the
#: dominant form is genuinely uncertain, or that a 0.3-unit compartment shift
#: could move. Flagged, never silently resolved.
AMBIGUOUS = [
    ("imide", "[NX3;H1]([CX3]=O)[CX3]=O", 8.3, 0, 0),
    ("phosphate second proton", "[PX4](=O)([OX2H1])[OX2H1]", 6.8, 0, 0),
    ("thiol", "[SX2H1][#6]", 8.5, 0, 0),
    ("N-hydroxy / hydroxamic acid", "[CX3](=O)[NX3][OX2H1]", 8.8, 0, 0),
    ("activated phenol (nitro para)",
     "[OX2H1]c1ccc([NX3](=O)=O)cc1", 7.1, 0, 0),
]

#: Left neutral deliberately. Listed so the decision is visible and auditable
#: rather than implied by the absence of a rule.
LEFT_NEUTRAL = [
    ("phenol", 9.9), ("alcohol", 16.0), ("amide N-H", 16.0),
    ("sulfonamide N-H", 10.1), ("lactam / quinolinone N-H", 11.5),
    ("aromatic amine (aniline)", 4.6), ("pyridine-type N", 5.2),
]


def compile_rules(rules):
    out = []
    for label, smarts, pka, charge, centre in rules:
        patt = Chem.MolFromSmarts(smarts)
        if patt is None:
            raise ValueError(f"bad SMARTS for {label}: {smarts}")
        out.append((label, patt, pka, charge, centre))
    return out


def apply_rules(mol, rules, claimed: set[int]):
    """Apply rules in priority order, one charge per unclaimed centre atom.

    Counting SMARTS matches rather than ionisation centres over-counts
    wherever patterns overlap: two hydroxyls on one phosphorus, or an amidine
    pattern firing inside a guanidine. Each match therefore claims its centre
    atom, and a later rule cannot claim it again.
    """
    total = 0
    found: list[str] = []
    for label, patt, _pka, charge, centres in rules:
        n = 0
        for match in mol.GetSubstructMatches(patt):
            atoms = {match[i] for i in centres}
            if atoms & claimed:
                continue
            claimed |= atoms
            n += 1
        if n:
            total += charge * n
            found.append(f"{charge * n:+d} {label}" if n == 1
                         else f"{charge * n:+d} {label} (x{n})")
    return total, found


def neutralise_preserving_permanent(mol, uncharger):
    """Neutralise ionisable sites without creating unphysical zwitterions on
    permanent quaternary cations.

    RDKit's Uncharger attempts to reduce overall net charge toward zero by
    deprotonating neutral carbamates or phenols whenever a permanent [N+] is
    present (e.g. carbachol, edrophonium). When a molecule carries a permanent
    cation (quaternary ammonium, N-alkyl pyridinium, etc.), we instead only
    re-protonate removable anionic atoms and deprotonate removable protonated
    bases, leaving permanent charges intact.
    """
    has_perm_cat = any(
        a.GetFormalCharge() > 0 and a.GetTotalNumHs() == 0
        and not any(nb.GetFormalCharge() < 0 for nb in a.GetNeighbors())
        for a in mol.GetAtoms()
    )
    if not has_perm_cat:
        try:
            return uncharger.uncharge(mol)
        except Exception:
            return mol

    rw = Chem.RWMol(mol)
    for atom in rw.GetAtoms():
        q = atom.GetFormalCharge()
        if q < 0:
            # Skip dipolar pairs like nitro [N+](=O)[O-] or N-oxides
            if any(nb.GetFormalCharge() > 0 for nb in atom.GetNeighbors()):
                continue
            if atom.GetAtomicNum() in (7, 8, 16):
                atom.SetFormalCharge(0)
                atom.SetNumExplicitHs(atom.GetTotalNumHs() + (-q))
        elif q > 0 and atom.GetTotalNumHs() > 0:
            if atom.GetAtomicNum() == 7:
                atom.SetFormalCharge(0)
                atom.SetNumExplicitHs(max(0, atom.GetTotalNumHs() - q))
    out = rw.GetMol()
    try:
        Chem.SanitizeMol(out)
        return out
    except Exception:
        return mol


def main() -> None:
    with Run(STAGE, "05_reference_charge", config="library") as run:
        standardised = LIB_DIR / "library_standardised.csv"
        if not standardised.exists():
            fail(f"no standardised library at {standardised}.")

        ph = run.config["standardisation"]["protonation"]["ph"]
        run.say(f"reference state at pH {ph}, the chondrocyte cytosol, where "
                f"IDH1 sits and binding happens")
        run.say("docking input is unchanged: all enumerated states are still "
                "built and still docked")
        run.say("")

        acidic = compile_rules(ACIDIC)
        basic = compile_rules(BASIC)
        ambiguous = compile_rules(AMBIGUOUS)

        with standardised.open("r", encoding="utf-8") as fh:
            rows = list(csv.DictReader(fh))

        # One reference state per SUBSTANCE, derived from its NEUTRAL form.
        #
        # protonation_index 0 is NOT the neutral form. Dimorphite-DL returns
        # states in its own order, and for olutasidenib p0 is the anion. An
        # earlier version of this script assumed otherwise and consequently
        # found zero carboxylic acids in the whole library, because the rules
        # were looking for COOH in molecules already written as COO-. The
        # molecule is therefore explicitly neutralised here before any rule is
        # applied, so the rules see the protonated parent they are written for.
        uncharger = rdMolStandardize.Uncharger()
        parents: dict[str, dict] = {}
        for row in rows:
            cid = row["parent_chembl_id"]
            if cid not in parents:
                parents[cid] = row

        results: list[dict] = []
        group_tally: Counter[str] = Counter()
        flagged = 0

        for cid, row in parents.items():
            parsed = Chem.MolFromSmiles(row["smiles"])
            if parsed is None:
                continue
            mol = neutralise_preserving_permanent(parsed, uncharger)
            neutral_smiles = Chem.MolToSmiles(mol)

            base_charge = int(Chem.GetFormalCharge(mol))
            claimed: set[int] = set()
            neg, neg_groups = apply_rules(mol, acidic, claimed)
            pos, pos_groups = apply_rules(mol, basic, claimed)
            charge = base_charge + neg + pos
            perm_groups = ([f"{base_charge:+d} permanent formal charge"]
                           if base_charge != 0 else [])
            groups = perm_groups + neg_groups + pos_groups
            for g in groups:
                group_tally[g.split(" ", 1)[1].split(" (x")[0]] += 1

            flags: list[str] = []
            for label, patt, pka, _c, _i in ambiguous:
                if mol.HasSubstructMatch(patt):
                    flags.append(f"{label} (pKa ~{pka})")
                    group_tally[f"FLAG {label}"] += 1
            if flags:
                flagged += 1

            # The charge the enumeration produced for this same substance, so
            # the difference between the two questions is visible in the table
            # rather than argued about in prose.
            enumerated = sorted({
                int(r["formal_charge"]) for r in rows
                if r["parent_chembl_id"] == cid
            })

            results.append({
                "parent_chembl_id": cid,
                "pref_name": row["pref_name"],
                "reference_smiles": neutral_smiles,
                "reference_charge": charge,
                "ionisable_groups": "; ".join(groups),
                "compartment_sensitive": int(bool(flags)),
                "flags": "; ".join(flags),
                "enumerated_charges": ";".join(str(c) for c in enumerated),
                "enumeration_disagrees": int(charge not in enumerated),
            })

        out = paths.TABLES / "library_reference_charge.csv"
        with out.open("w", newline="", encoding="utf-8") as fh:
            w = csv.DictWriter(fh, fieldnames=list(results[0].keys()))
            w.writeheader()
            w.writerows(results)

        dist = Counter(r["reference_charge"] for r in results)
        run.say("reported charge distribution")
        for c in sorted(dist):
            run.say(f"  {c:+d}  {dist[c]:>6,} substances")

        run.say("")
        run.count("substances", len(results))
        run.count("neutral as reported", dist.get(0, 0))
        run.count("flagged compartment-sensitive (pKa 6-8)", flagged)
        run.count("where enumeration never produced the reference charge",
                  sum(r["enumeration_disagrees"] for r in results))

        run.say("\ngroups driving the assignment")
        for label, n in group_tally.most_common(14):
            run.say(f"  {n:>6,}  {label}")

        # Pre-registered self-test. Fails the run rather than warning: a
        # silently wrong charge column would propagate into the
        # physicochemical axis and into the binding model's argument about the salt
        # bridge, where it would be very hard to notice.
        expected = run.config.get("reference_charge_selftest", {})
        if expected:
            by_name = {(r["pref_name"] or "").upper(): r for r in results}
            wrong = []
            missing = []
            for name, want in expected.items():
                row = by_name.get(name.upper())
                if row is None:
                    missing.append(name)
                elif row["reference_charge"] != want:
                    wrong.append(f"{name}: expected {want:+d}, got "
                                 f"{row['reference_charge']:+d}")
            run.say("")
            run.say(f"self-test: {len(expected) - len(wrong) - len(missing)}"
                    f"/{len(expected)} known charges reproduced")
            for m in missing:
                run.say(f"  not in library: {m}")
            if wrong:
                for w in wrong:
                    run.say(f"  MISMATCH  {w}")
                fail("the reported-charge rules no longer reproduce known "
                     "chemistry. Fix the rules, do not edit the expectations.")

        run.say(f"\nwritten  {out}")


if __name__ == "__main__":
    main()
