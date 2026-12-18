"""Stage 02, step 2: standardise the ChEMBL extract into a docking library.

Reads ``data/raw/chembl/`` and writes
``data/processed/library/library_standardised.csv`` plus the attrition table.

The attrition table is the point of this script as much as the library is. It
is the reproducibility claim in concrete form: a reader should be able to see
where every lost compound went, step by step, rather than being handed a start
count and an end count and asked to trust the gap.

Two decisions here differ from the obvious ones and are worth stating.

**Protonation is Dimorphite-DL at pH 7.2, not a SMARTS rule at 7.4.** RDKit has
no pKa model, so a rule-based assignment cannot honestly be written up as
pH-resolved. The pH is 7.2 because IDH1 is cytosolic, so binding happens inside
the chondrocyte; 7.4 is plasma pH and would be convention rather than
justification. All states in the window are kept and docked, and the best per
compound is taken later, following the same logic already used for poses.

**Nothing is filtered on drug-likeness.** No Lipinski, Veber, PAINS or size
cut, per the inclusion protocol. The only exclusions are structural: things that are not a
single discrete organic molecule and so cannot be docked at all.

Usage::

    uv run python pipeline/02_library/02_standardise.py
    uv run python pipeline/02_library/02_standardise.py --limit 200   # testing
"""

from __future__ import annotations

import argparse
import csv
import json
import sys
from collections import Counter
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "src"))

from rdkit import Chem, RDLogger  # noqa: E402
from rdkit.Chem import Descriptors  # noqa: E402
from rdkit.Chem.EnumerateStereoisomers import (  # noqa: E402
    EnumerateStereoisomers,
    StereoEnumerationOptions,
)
from rdkit.Chem.MolStandardize import rdMolStandardize  # noqa: E402

from tfm import paths  # noqa: E402
from tfm.run import Run, fail  # noqa: E402

RDLogger.DisableLog("rdApp.*")

STAGE = "02_library"
RAW = paths.RAW / "chembl"
OUT_DIR = paths.PROCESSED / "library"

#: Molecule types that are not a single small organic molecule, so cannot be
#: prepared for docking. Not a drug-likeness judgement: a structural one.
NON_SMALL_MOLECULE_TYPES = {
    "Protein",
    "Antibody",
    "Oligosaccharide",
    "Oligonucleotide",
    "Enzyme",
    "Cell",
    "Gene",
    "Unknown",
}

#: Fragments with at least this many heavy atoms and containing carbon count as
#: a component when deciding whether a record is a mixture rather than a salt.
#: Below it, a carbon-containing fragment is a counter-ion (acetate, citrate,
#: mesylate and so on) rather than a second active substance.
MIXTURE_MIN_HEAVY = 7


def load_records(limit: int | None) -> list[dict]:
    combined = RAW / "molecule_max_phase_4_combined.json"
    if not combined.exists():
        fail(f"no extract at {combined}. Run 01_fetch.py first.")
    with combined.open("r", encoding="utf-8") as fh:
        payload = json.load(fh)
    # The 2026-11-01 extract was written as a bare list; 01_fetch.py writes the
    # API's own {"molecules": [...]} envelope. Accept either rather than
    # rewriting a file in data/raw/, which is immutable.
    if isinstance(payload, dict):
        molecules = payload.get("molecules", [])
    elif isinstance(payload, list):
        molecules = payload
    else:
        fail(f"unexpected JSON structure in {combined.name}: {type(payload).__name__}")
    return molecules[:limit] if limit else molecules


def canonical_smiles(mol: Chem.Mol) -> str:
    return Chem.MolToSmiles(mol, canonical=True)


def has_carbon(mol: Chem.Mol) -> bool:
    """Whether a fragment is organic at all. No size judgement."""
    return any(a.GetSymbol() == "C" for a in mol.GetAtoms())


def substance_fragments(mol: Chem.Mol) -> list[Chem.Mol]:
    """Fragments big enough to be a second substance rather than a counter-ion.

    Used **only** to decide whether a record is a mixture. It must never decide
    whether a record is organic: the size threshold here would otherwise throw
    out hydroxyurea, cysteamine, glycine and DMSO, which are approved drugs,
    and the inclusion protocol forbids excluding anything on size.
    """
    return [
        frag
        for frag in Chem.GetMolFrags(mol, asMols=True, sanitizeFrags=False)
        if has_carbon(frag) and frag.GetNumHeavyAtoms() >= MIXTURE_MIN_HEAVY
    ]


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--limit", type=int, default=None,
                        help="process only the first N records (for testing)")
    args = parser.parse_args()

    with Run(STAGE, "02_standardise", config="library") as run:
        cfg = run.config["standardisation"]
        ph = cfg["protonation"]["ph"]
        window = cfg["protonation"]["ph_window"]
        max_variants = cfg["protonation"]["max_variants"]

        from dimorphite_dl import protonate_smiles

        paths.ensure(OUT_DIR, paths.TABLES)
        records = load_records(args.limit)
        run.say(f"pH {ph} +/- {window}, "
                f"stereo cap {cfg['stereochemistry']['max_isomers']}, "
                f"tautomer {cfg['tautomers']['mode']}")
        if args.limit:
            run.say(f"LIMIT {args.limit}: this is a test run, not a library")
        run.say("")

        steps: list[tuple[str, int]] = []
        losses: list[tuple[str, str, str]] = []  # step, chembl_id, reason
        tally: Counter[str] = Counter()

        steps.append(("raw ChEMBL max_phase = 4", len(records)))

        # ---- step 1: a single discrete organic molecule -------------------
        stage1: list[tuple[str, str, str]] = []  # id, name, smiles
        for rec in records:
            cid = rec.get("molecule_chembl_id", "?")
            name = (rec.get("pref_name") or "").strip()
            structures = rec.get("molecule_structures") or {}
            smiles = (structures.get("canonical_smiles") or "").strip()

            if not smiles:
                losses.append(("single molecule", cid, "no structure deposited"))
                tally["no structure deposited"] += 1
                continue
            if rec.get("inorganic_flag") == 1:
                losses.append(("single molecule", cid, "inorganic_flag"))
                tally["inorganic_flag"] += 1
                continue
            if rec.get("structure_type") not in (None, "MOL"):
                reason = f"structure_type {rec.get('structure_type')}"
                losses.append(("single molecule", cid, reason))
                tally[reason] += 1
                continue
            if rec.get("polymer_flag"):
                losses.append(("single molecule", cid, "polymer_flag"))
                tally["polymer_flag"] += 1
                continue
            if rec.get("molecule_type") in NON_SMALL_MOLECULE_TYPES:
                reason = f"molecule_type {rec.get('molecule_type')}"
                losses.append(("single molecule", cid, reason))
                tally[reason] += 1
                continue

            mol = Chem.MolFromSmiles(smiles)
            if mol is None:
                losses.append(("single molecule", cid, "RDKit cannot parse"))
                tally["RDKit cannot parse"] += 1
                continue
            if any(a.GetIsotope() for a in mol.GetAtoms()):
                losses.append(("single molecule", cid, "isotope-labelled"))
                tally["isotope-labelled"] += 1
                continue

            stage1.append((cid, name, smiles))
        steps.append(("single discrete organic molecule", len(stage1)))

        # ---- step 2: salts, counter-ions, mixtures ------------------------
        chooser = rdMolStandardize.LargestFragmentChooser()
        uncharger = rdMolStandardize.Uncharger()
        stage2: list[tuple[str, str, Chem.Mol]] = []
        for cid, name, smiles in stage1:
            mol = Chem.MolFromSmiles(smiles)
            if mol is None:
                losses.append(("salts", cid, "RDKit cannot parse"))
                continue

            components = substance_fragments(mol)
            if len(components) > 1:
                distinct = {canonical_smiles(f) for f in components}
                if len(distinct) > 1:
                    losses.append(("salts", cid, "multi-component mixture"))
                    tally["multi-component mixture"] += 1
                    continue

            n_frags = len(Chem.GetMolFrags(mol))
            parent = chooser.choose(mol)
            if parent is None:
                losses.append(("salts", cid, "no parent fragment"))
                continue

            # Organic or not is decided on composition, never on size. A purely
            # inorganic substance (nitrogen, hydrogen peroxide, phosphoric acid)
            # cannot be prepared as an organic ligand and leaves here; a very
            # small organic one stays and is annotated later, not excluded.
            if not has_carbon(parent):
                losses.append(("salts", cid, "inorganic: no carbon"))
                tally["inorganic: no carbon"] += 1
                continue
            if n_frags > 1:
                tally["stripped to largest organic fragment"] += 1

            try:
                parent = rdMolStandardize.Cleanup(parent)
            except Exception:
                losses.append(("salts", cid, "cleanup failed"))
                continue
            stage2.append((cid, name, parent))
        steps.append(("salts, counter-ions, mixtures removed", len(stage2)))

        # ---- step 3: neutralise, then canonical tautomer ------------------
        # The stereo-preserving parameters are not RDKit's defaults and are not
        # optional here. See config/library.yaml: with the defaults the
        # canonicaliser strips defined stereochemistry, and the stereo step
        # below would then enumerate the wiped centres back into isomers that
        # are not the approved drug.
        if cfg["tautomers"].get("preserve_stereo", True):
            taut_params = rdMolStandardize.CleanupParameters()
            taut_params.tautomerRemoveSp3Stereo = False
            taut_params.tautomerRemoveBondStereo = False
            enumerator = rdMolStandardize.TautomerEnumerator(taut_params)
        else:
            enumerator = rdMolStandardize.TautomerEnumerator()
        stage3: list[tuple[str, str, Chem.Mol]] = []
        for i, (cid, name, mol) in enumerate(stage2, 1):
            if i % 500 == 0:
                run.say(f"    tautomer {i}/{len(stage2)}")
            try:
                neutral = uncharger.uncharge(mol)
                before = canonical_smiles(neutral)
                canon = enumerator.Canonicalize(neutral)
                if canonical_smiles(canon) != before:
                    tally["tautomer form changed"] += 1
                stage3.append((cid, name, canon))
            except Exception:
                losses.append(("tautomer", cid, "tautomer canonicalisation failed"))
                tally["tautomer canonicalisation failed"] += 1
        steps.append(("neutralised, canonical tautomer", len(stage3)))

        # ---- step 4: deduplicate substances --------------------------------
        # Deliberately here, on the neutral parent, and NOT after enumeration.
        #
        # InChI normalises net-neutral zwitterions to their neutral form, so
        # the zwitterion and the neutral form of an amino-acid-like drug share
        # one InChIKey. Deduplicating after protonation would therefore discard
        # states this stage exists to generate, and which state survived would
        # depend on iteration order. Here the key identifies the substance,
        # which is what the library protocol means by deduplication, and the enumerated
        # states are protected from it.
        seen_substance: dict[str, int] = {}  # InChIKey -> index into stage4
        merged: dict[str, list[str]] = {}    # retained id -> ids merged into it
        stage4: list[list] = []              # [cid, name, mol, key]
        for cid, name, mol in stage3:
            key = Chem.MolToInchiKey(mol)
            if not key:
                losses.append(("deduplicate", cid, "no InChIKey"))
                tally["no InChIKey"] += 1
                continue
            if key in seen_substance:
                kept = stage4[seen_substance[key]]
                losses.append(
                    ("deduplicate", cid, f"same structure as {kept[0]}")
                )
                merged.setdefault(kept[0], []).append(cid)
                tally["duplicate substance (InChIKey)"] += 1
                # Prefer the parent name over the salt name. The structure is
                # the salt-stripped parent either way, so labelling it
                # "VALPROATE SODIUM" rather than "VALPROIC ACID" would describe
                # a substance that is not what was prepared. The shorter name
                # is the parent in essentially every such pair.
                if name and (not kept[1] or len(name) < len(kept[1])):
                    kept[1] = name
                continue
            seen_substance[key] = len(stage4)
            stage4.append([cid, name, mol, key])
        steps.append(("distinct substances after InChIKey deduplication",
                      len(stage4)))

        # ---- step 5: protonation states at the cytosolic pH ----------------
        stage5: list[tuple[str, str, str, int]] = []  # id, name, smiles, p_index
        multi_state = 0
        for i, (cid, name, mol, _key) in enumerate(stage4, 1):
            if i % 250 == 0:
                run.say(f"    protonation {i}/{len(stage4)}")
            neutral_smiles = canonical_smiles(mol)
            try:
                states = protonate_smiles(
                    neutral_smiles,
                    ph_min=ph - window,
                    ph_max=ph + window,
                    max_variants=max_variants,
                )
            except Exception:
                states = []
            if not states:
                states = [neutral_smiles]
                tally["protonation fell back to neutral form"] += 1
            unique = list(dict.fromkeys(states))
            if len(unique) > 1:
                multi_state += 1
            for p_index, smi in enumerate(unique):
                stage5.append((cid, name, smi, p_index))
        tally["compounds yielding more than one protonation state"] = multi_state
        steps.append((f"protonation states at pH {ph} +/- {window}", len(stage5)))

        # ---- step 6: stereoisomer enumeration ------------------------------
        max_isomers = int(cfg["stereochemistry"]["max_isomers"])
        probe_opts = StereoEnumerationOptions(
            onlyUnassigned=True,
            unique=True,
            maxIsomers=max_isomers + 1,
        )
        stage6: list[dict] = []
        flagged_beyond_cap: set[str] = set()
        with_unassigned: set[str] = set()
        for cid, name, smi, p_index in stage5:
            mol = Chem.MolFromSmiles(smi)
            if mol is None:
                losses.append(("stereo", cid, "RDKit cannot parse state"))
                continue
            unassigned = sum(
                1 for c in Chem.FindMolChiralCenters(
                    mol, includeUnassigned=True, useLegacyImplementation=False
                ) if c[1] == "?"
            )
            try:
                enumerated = list(EnumerateStereoisomers(mol, options=probe_opts))
            except Exception:
                enumerated = [mol]
            beyond_cap = len(enumerated) > max_isomers
            if beyond_cap:
                flagged_beyond_cap.add(cid)
                isomers = [enumerated[0]]
            else:
                isomers = enumerated
            if unassigned or len(enumerated) > 1:
                with_unassigned.add(cid)
            for s_index, iso in enumerate(isomers):
                stage6.append({
                    "parent_chembl_id": cid,
                    "pref_name": name,
                    "smiles": canonical_smiles(iso),
                    "protonation_index": p_index,
                    "stereo_index": s_index,
                    "unassigned_stereocentres": unassigned,
                    "stereo_beyond_cap": int(beyond_cap),
                    "merged_chembl_ids": ";".join(merged.get(cid, [])),
                })
        tally["compounds with unspecified stereocentres"] = len(with_unassigned)
        tally["flagged: more stereocentres than the cap allows"] = len(
            flagged_beyond_cap
        )
        steps.append(("stereoisomers enumerated", len(stage6)))

        # ---- step 7: drop identical records within a substance -------------
        # Not a second substance-level deduplication: that happened at step 4
        # and must not be repeated here, or the protonation states collapse.
        # This only removes records that came out structurally identical, which
        # happens when two protonation states enumerate to the same isomer.
        seen_record: set[tuple[str, str]] = set()
        final: list[dict] = []
        for row in stage6:
            mol = Chem.MolFromSmiles(row["smiles"])
            if mol is None:
                continue
            record_key = (row["parent_chembl_id"], row["smiles"])
            if record_key in seen_record:
                tally["identical record within the same substance"] += 1
                continue
            seen_record.add(record_key)
            row["inchikey"] = Chem.MolToInchiKey(mol)
            row["formal_charge"] = Chem.GetFormalCharge(mol)
            row["n_heavy_atoms"] = mol.GetNumHeavyAtoms()
            row["molecular_weight"] = round(Descriptors.MolWt(mol), 3)
            row["library_id"] = (
                f"{row['parent_chembl_id']}"
                f"_p{row['protonation_index']}"
                f"_s{row['stereo_index']}"
            )
            final.append(row)
        steps.append(("standardised library records", len(final)))

        # ---- outputs --------------------------------------------------------
        columns = [
            "library_id", "parent_chembl_id", "pref_name", "smiles", "inchikey",
            "formal_charge", "n_heavy_atoms", "molecular_weight",
            "protonation_index", "stereo_index", "unassigned_stereocentres",
            "stereo_beyond_cap", "merged_chembl_ids",
        ]
        out_csv = OUT_DIR / "library_standardised.csv"
        with out_csv.open("w", newline="", encoding="utf-8") as fh:
            writer = csv.DictWriter(fh, fieldnames=columns)
            writer.writeheader()
            for row in final:
                writer.writerow({k: row.get(k, "") for k in columns})

        attrition = paths.TABLES / "library_attrition.csv"
        with attrition.open("w", newline="", encoding="utf-8") as fh:
            writer = csv.writer(fh)
            writer.writerow(["step", "remaining"])
            writer.writerows(steps)

        detail = paths.TABLES / "library_attrition_detail.csv"
        with detail.open("w", newline="", encoding="utf-8") as fh:
            writer = csv.writer(fh)
            writer.writerow(["reason", "count"])
            writer.writerows(sorted(tally.items(), key=lambda kv: -kv[1]))

        lost = paths.TABLES / "library_excluded.csv"
        with lost.open("w", newline="", encoding="utf-8") as fh:
            writer = csv.writer(fh)
            writer.writerow(["step", "molecule_chembl_id", "reason"])
            writer.writerows(losses)

        run.say("\nattrition")
        for label, n in steps:
            run.count(label, n)

        run.say("\nwhere compounds went, and what changed")
        for reason, n in sorted(tally.items(), key=lambda kv: -kv[1]):
            run.say(f"  {n:>8,}  {reason}")

        parents = len({r["parent_chembl_id"] for r in final})
        run.say("")
        run.count("distinct approved substances", parents)
        run.count("library records (states x isomers)", len(final))
        run.say(f"\nwritten  {out_csv}")
        run.say(f"         {attrition}")
        run.say(f"         {detail}")
        run.say(f"         {lost}")


if __name__ == "__main__":
    main()
