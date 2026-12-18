"""Stage 04, step 10: build the Boltz-2 co-folding inputs for the shortlist.

Boltz-2 does not rescore a docked pose. It predicts the complex from sequence
and SMILES and reads an affinity off that prediction, so it bypasses every
decision stages 01 and 03 made: which deposited structure, which search
region, how big a box. That is the point of running it. It is a SECOND SCREEN
with different training, different failure modes, and one output this pipeline
does not otherwise have.

**Why it is worth the money, stated so the claim stays bounded.** Boltz-2
emits two numbers. ``affinity_pred_value`` is a predicted log10(IC50) in uM,
lower being tighter, and its own documentation says it is for comparing active
molecules and NOT for separating actives from inactives.
``affinity_probability_binary`` is the binder-versus-decoy score, and that is
the one this screen needs: CNNscore is a pose-geometry classifier read as a
binding signal, and CNNaffinity was measured in 05_size_bias.py to rank the
clean positive control below a 50 uM compound. A trained binder/non-binder
discriminator answers the question neither of them does.

**What it still cannot do.** It cannot validate anything. All three approved
inhibitors are crystallised with IDH1 (6U4J, 8T7O, and 6ADG/6VEI for
vorasidenib), and its affinity head was trained on measured affinities, so a
good result on them may be recall. That is KNOWN_GAPS G8 and no amount of
compute removes it. The same objection applies to the docking ranking, whose
own enrichment test was never run (G10), so this is a limitation shared by
both tracks rather than a reason to prefer one.

FOUR DECISIONS, each departing from a default and so stated here.

**The dimer is submitted**, as two protein entities carrying the same
sequence. The allosteric site spans the subunit interface with cross-subunit
contributions from Gln277, Ser280, Val281, Gly284 and Tyr285, so a single
chain has no pocket to find.

**The sequence is 6IO0's own SEQRES, which already carries R132C.** The model
is given a sequence rather than a structure and would otherwise fold the wild
type. The original protocol says to substitute R132C into a canonical sequence; taking the
deposited construct instead means the substitution is not something this
script performs and could get wrong. It is CHECKED rather than assumed: the
run stops unless SEQRES position 132 is CYS in both chains and agrees with the
author numbering in the ATOM records.

**NADPH is included**, CCD code NDP, one copy per chain, matching decision C4
which retained it. The purpose of this check is to vary the receptor
conformation; dropping the cofactor as well would change two things at once
and leave any disagreement uninterpretable.

**The ligand is submitted in its REFERENCE (predominant) form, not the state
that won the docking.** This reverses the original protocol, which asks for the
same charged species both tracks used, and the reason is a measurement made
after that was written: 09_protonation_sensitivity.py found that 15 of the top
100 won on a state whose ionisable group the reference-charge rules do not even
recognise, 14 of them anionic, and 49 of 100 are docked in a state that is not
their predominant one. Boltz-2 has no pH model and learned from structures
deposited without explicit hydrogens. Feeding it our enumeration's artefact
would make the independent method inherit the dependent one's bias, which
defeats the purpose of running it. The docked state is recorded in the
manifest beside the submitted one, so the substitution is visible.

**And the run is UNSTEERED**: no pocket constraint, no template, although the
input format offers both and stage 01's anchors would map straight onto them.
Whether an independent method puts these compounds at the dimer interface at
all is the informative result. Constraining it there would throw that away and
leave only an affinity number.

Enasidenib is added regardless of its rank. It is the only compound with
measured mutant-IDH1 activity (48 to 78 uM) and no deposited IDH1 structure,
its sole PDB appearance being the IDH2 complex 5I96, so the structural half of
its prediction cannot be recall. One weak calibration point, and the only one
this target permits.

Usage::

    uv run python pipeline/04_screening/10_boltz_inputs.py --top 100
    uv run python pipeline/04_screening/10_boltz_inputs.py --top 100 --overwrite
"""

from __future__ import annotations

import argparse
import csv
import json
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "src"))

from rdkit import Chem, RDLogger  # noqa: E402

from tfm import paths  # noqa: E402
from tfm.run import Run, fail  # noqa: E402

RDLogger.DisableLog("rdApp.*")

STAGE = "04_screening"
OUT = paths.INTERIM / "boltz" / "inputs"
ENTRY = "6io0"
#: Chain ids inside each generated YAML. The protein is one entity with two
#: copies, the cofactor likewise, and the drug is the single affinity binder.
PROTEIN_IDS = ["A", "B"]
COFACTOR_IDS = ["C", "D"]
BINDER_ID = "E"
#: The documented ligand limits, counted as heavy atoms plus the hydrogens
#: RDKit's RemoveHs keeps. 128 is the hard ceiling; past 56 the affinity
#: module is outside the range it was trained on.
MAX_ATOMS = 128
RECOMMENDED_MAX_ATOMS = 56

AA3 = {
    "ALA": "A", "ARG": "R", "ASN": "N", "ASP": "D", "CYS": "C", "GLN": "Q",
    "GLU": "E", "GLY": "G", "HIS": "H", "ILE": "I", "LEU": "L", "LYS": "K",
    "MET": "M", "PHE": "F", "PRO": "P", "SER": "S", "THR": "T", "TRP": "W",
    "TYR": "Y", "VAL": "V", "SEC": "U", "PYL": "O",
}


def sequence_from_pdb(pdb: Path) -> tuple[dict[str, str], dict[str, str]]:
    """SEQRES per chain as one-letter, plus the ATOM residue name at 132.

    Parsed from the fixed columns in plain Python, per the stage 01
    convention, so the sequence that goes to a rented GPU traces to a column
    range in a file with a recorded SHA-256 rather than to a web lookup.
    """
    seqres: dict[str, list[str]] = {}
    at132: dict[str, str] = {}
    with pdb.open(encoding="utf-8") as fh:
        for line in fh:
            if line.startswith("SEQRES"):
                seqres.setdefault(line[11:12], []).extend(line[19:70].split())
            elif line.startswith("ATOM") and int(line[22:26]) == 132:
                at132.setdefault(line[21:22], line[17:20].strip())
    out = {}
    for ch, three in seqres.items():
        unknown = sorted({t for t in three if t not in AA3})
        if unknown:
            fail(f"chain {ch} has residues this script cannot encode: "
                 f"{', '.join(unknown)}")
        out[ch] = "".join(AA3[t] for t in three)
    return out, at132


def atom_count(smiles: str) -> int | None:
    """Atoms as Boltz counts them: heavy plus the H RDKit's RemoveHs keeps."""
    m = Chem.MolFromSmiles(smiles)
    if m is None:
        return None
    return Chem.RemoveHs(Chem.AddHs(m)).GetNumAtoms()


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--top", type=int, default=None,
                    help="how many of the shortlist to submit "
                         "(default: costing.shortlist_size from config/boltz2.yaml)")
    ap.add_argument("--calibrators", default="ENASIDENIB",
                    help="comma-separated extra compounds to include "
                         "whatever their rank")
    ap.add_argument("--overwrite", action="store_true",
                    help="explicitly allow replacing existing staged YAMLs and "
                         "boltz_inputs.csv (refused by default once predictions exist)")
    args = ap.parse_args()

    with Run(STAGE, "10_boltz_inputs", config="boltz2") as run:
        top_n = (args.top if args.top is not None
                 else int((run.config.get("costing") or {}).get("shortlist_size", 100)))
        mpath = paths.TABLES / "boltz_inputs.csv"
        preds_dir = OUT.parent / "predictions"
        has_existing = (
            mpath.exists()
            or (OUT.exists() and any(OUT.glob("*.yaml")))
            or (preds_dir.exists() and any(preds_dir.iterdir()))
        )
        if has_existing and not args.overwrite:
            fail(
                "Staged Boltz-2 inputs, boltz_inputs.csv, or predictions already "
                "exist. Rewriting them would overwrite the submitted manifest and "
                "break the join to data/interim/boltz/predictions/. Pass --overwrite "
                "explicitly only if you intend to stage a brand-new Boltz-2 run."
            )
        # ---- the receptor, checked rather than assumed ------------------
        pdb = paths.RAW / "pdb" / f"{ENTRY}.pdb"
        if not pdb.exists():
            fail(f"no {pdb}")
        seqs, at132 = sequence_from_pdb(pdb)
        for ch in PROTEIN_IDS:
            if ch not in seqs:
                fail(f"{ENTRY}.pdb has no SEQRES for chain {ch}")
        if seqs["A"] != seqs["B"]:
            fail("chains A and B differ; they cannot be submitted as one "
                 "entity with two copies.")
        seq = seqs["A"]
        # The substitution this whole screen is about. If it is not here, the
        # prediction is of the wrong protein and nothing downstream means
        # anything, so it is a gate and not a warning.
        if len(seq) < 132 or seq[131] != "C":
            fail(f"SEQRES position 132 is {seq[131:132]!r}, not C. The "
                 "submitted sequence would not carry R132C.")
        for ch in PROTEIN_IDS:
            if at132.get(ch) != "CYS":
                fail(f"ATOM residue 132 of chain {ch} is {at132.get(ch)}, "
                     "not CYS; SEQRES and author numbering disagree.")
        run.say(f"\nreceptor  {ENTRY.upper()} SEQRES, {len(seq)} residues, "
                "identical in both chains")
        run.say(f"          residue 132 is CYS in SEQRES and in both chains' "
                "ATOM records (R132C confirmed)")
        run.say(f"          sha256 {paths.sha256(pdb)[:16]}")

        # ---- which compounds --------------------------------------------
        site = paths.TABLES / "screen_site_rule.csv"
        refc = paths.TABLES / "library_reference_charge.csv"
        for f in (site, refc):
            if not f.exists():
                fail(f"no {f}")
        rows = list(csv.DictReader(site.open(encoding="utf-8")))
        ref = {r["parent_chembl_id"]: r
               for r in csv.DictReader(refc.open(encoding="utf-8"))}

        chosen = [r for r in rows
                  if r.get("site_rank") and int(r["site_rank"]) <= top_n]
        chosen.sort(key=lambda r: int(r["site_rank"]))
        have = {r["parent_chembl_id"] for r in chosen}
        extra = [c.strip().upper() for c in args.calibrators.split(",") if c.strip()]
        for name in extra:
            hit = next((r for r in rows
                        if (r["pref_name"] or "").upper() == name
                        and r["parent_chembl_id"] not in have), None)
            if hit:
                chosen.append(hit)
                have.add(hit["parent_chembl_id"])
                run.say(f"  calibrator added: {name} "
                        f"(site rank {hit.get('site_rank') or 'below the cut'})")
            else:
                run.say(f"  calibrator NOT FOUND in the classified set: {name}")

        # ---- write one YAML per compound --------------------------------
        if OUT.exists():
            for f in OUT.glob("*.yaml"):
                f.unlink()
        paths.ensure(OUT)
        manifest, skipped = [], []
        for r in chosen:
            sub = r["parent_chembl_id"]
            e = ref.get(sub)
            if e is None or not e["reference_smiles"]:
                skipped.append((r["pref_name"], "no reference SMILES"))
                continue
            smiles = e["reference_smiles"]
            n = atom_count(smiles)
            if n is None:
                skipped.append((r["pref_name"], "RDKit could not parse"))
                continue
            if n > MAX_ATOMS:
                skipped.append((r["pref_name"],
                                f"{n} atoms exceeds the {MAX_ATOMS} ceiling"))
                continue
            name = (r["pref_name"] or sub).replace(" ", "_")
            # Keyed by immutable parent_chembl_id rather than site_rank so a
            # downstream re-rank cannot rename files and break the join to
            # predictions/. (The completed 27-28 Nov 2026 run predates this
            # change and used rank-prefixed stems recorded in boltz_inputs.csv.)
            stem = f"{sub}_{name}"
            # Written by hand rather than through a YAML library: the file is
            # six keys, and a literal here is auditable against the schema in
            # the Boltz docs without knowing how a dumper quotes things.
            yaml = (
                "version: 1\n"
                "sequences:\n"
                "  - protein:\n"
                f"      id: [{', '.join(PROTEIN_IDS)}]\n"
                f"      sequence: {seq}\n"
                "  - ligand:\n"
                f"      id: [{', '.join(COFACTOR_IDS)}]\n"
                "      ccd: NDP\n"
                "  - ligand:\n"
                f"      id: {BINDER_ID}\n"
                f"      smiles: '{smiles}'\n"
                "properties:\n"
                "  - affinity:\n"
                f"      binder: {BINDER_ID}\n"
            )
            (OUT / f"{stem}.yaml").write_text(yaml, encoding="utf-8")
            manifest.append({
                "file": f"{stem}.yaml",
                "site_rank": r.get("site_rank") or "",
                "parent_chembl_id": sub,
                "pref_name": r["pref_name"],
                "site_verdict": r["site_verdict"],
                "n_heavy_atoms": r["n_heavy_atoms"],
                "boltz_atom_count": n,
                "over_recommended": int(n > RECOMMENDED_MAX_ATOMS),
                "submitted_smiles": smiles,
                "reference_charge": e["reference_charge"],
                "docked_library_id": r["valid_library_id"],
                "cnn_score": r["valid_cnn_score"],
            })

        if not manifest:
            fail("no inputs were written.")
        mpath = paths.TABLES / "boltz_inputs.csv"
        with mpath.open("w", newline="", encoding="utf-8") as fh:
            w = csv.DictWriter(fh, fieldnames=list(manifest[0].keys()))
            w.writeheader()
            w.writerows(manifest)
        (OUT.parent / "receptor.json").write_text(json.dumps({
            "entry": ENTRY, "sha256": paths.sha256(pdb),
            "residues": len(seq), "chains": PROTEIN_IDS,
            "residue132": "CYS", "cofactor": "NDP",
            "steering": "none: no pocket constraint, no template",
        }, indent=2) + "\n", encoding="utf-8")

        over = [m for m in manifest if m["over_recommended"]]
        run.say(f"\n{len(manifest)} input(s) written to {OUT}")
        if over:
            run.say(f"  {len(over)} exceed the recommended {RECOMMENDED_MAX_ATOMS} "
                    "atoms and are outside the affinity module's training "
                    "range:")
            for m in sorted(over, key=lambda x: -x["boltz_atom_count"])[:8]:
                run.say(f"    {m['pref_name'][:28]:<28}{m['boltz_atom_count']:>4} atoms")
        if skipped:
            run.say(f"\n  {len(skipped)} compound(s) NOT submitted:")
            for n, why in skipped:
                run.say(f"    {n}: {why}")

        run.count("inputs written", len(manifest))
        run.count("over the recommended atom count", len(over))
        run.count("not submitted", len(skipped))
        run.say(f"\nwritten  {mpath}")
        run.say(f"""
WHAT TO DO NEXT, on a rented GPU with at least 48 GB
----------------------------------------------------
    pip install boltz -U
    boltz predict <inputs>/ --use_msa_server --out_dir <results>/

--use_msa_server sends the SEQUENCE ONLY to the public MSA server. It is a
deposited human sequence from a published structure, so nothing private
leaves the machine, but the call is named here rather than buried.

The MSA is computed once per unique sequence and reused, so the per-complex
cost is the prediction itself: about 39 s on an H100 at the published
benchmark, which is a floor rather than an expectation.
""")


if __name__ == "__main__":
    main()
