"""Stage 02, step 6: check our prepared drugs against the deposited ones.

Two approved drugs in this library also sit in crystal structures we use:
ivosidenib in 8T7O and olutasidenib in 6U4J. They are the only compounds in
3,000-odd where there is a measured answer to compare against, so they are
worth checking explicitly.

**Two comparisons, and only one of them is a test.**

*Identity is a test.* Is the molecule we built from a ChEMBL SMILES the same
molecule the crystallographers put in the protein: same heavy-atom graph, same
stereochemistry? If our ivosidenib has a stereocentre the deposited one does
not, the library is wrong and every pose built from it is wrong. Given that
tautomer canonicalisation was silently erasing stereocentres earlier in this
stage, this check earns its place.

*Conformer similarity is NOT a test.* Our conformer is an MMFF-minimised
gas-phase geometry; the crystal one is the bound, bioactive conformation. They
differ, routinely by 1-3 A on a flexible drug, and that is not a failure of
anything. The library protocol is explicit that Vina re-samples every acyclic torsion, so the
input conformer is not a starting geometry in any meaningful sense. Reporting
this RMSD with a pass/fail threshold would invent a criterion the protocol
deliberately does not have.

*Ring geometry is the part that matters.* Vina does NOT re-sample ring
conformations, so whatever pucker a compound enters the screen with is the one
it keeps. A ring RMSD is therefore the one piece of this comparison that bears
on a real limitation, and it is reported separately for that reason.

Bond orders are not in the coordinate file, so they are taken from the PDB
chemical component definition and mapped onto the deposited coordinates. The
component file is downloaded once, hashed and recorded, like every other
external input.

Usage::

    uv run python pipeline/02_library/06_crystal_check.py
"""

from __future__ import annotations

import csv
import json
import sys
import urllib.request
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "src"))

from rdkit import Chem, RDLogger  # noqa: E402
from rdkit.Chem import AllChem, rdMolAlign, rdMolTransforms  # noqa: E402
from rdkit.Chem.MolStandardize import rdMolStandardize  # noqa: E402

from tfm import paths  # noqa: E402
from tfm.run import Run, fail  # noqa: E402
from tfm.structure import group_by_residue, read_cif_atoms  # noqa: E402

RDLogger.DisableLog("rdApp.*")

STAGE = "02_library"
LIB_DIR = paths.PROCESSED / "library"
CCD_DIR = paths.RAW / "ccd"
OUT = paths.APP_DATA / "library" / "crystal_check"

#: RDKit's strict rotatable-bond definition (excludes amide/ester/thioamide
#: resonance bonds that Vina holds rigid, as well as terminal/triple bonds).
ROTATABLE = Chem.MolFromSmarts(
    "[!$(*#*)&!D1&!$(C(F)(F)F)&!$(C(Cl)(Cl)Cl)&!$(C(Br)(Br)Br)"
    "&!$(C([CH3])([CH3])[CH3])"
    "&!$([CD3](=[N,O,S])-!@[#7,O,S!D1])&!$([#7,O,S!D1]-!@[CD3]=[N,O,S])"
    "&!$([CD3](=[N+])-!@[#7!D1])&!$([#7!D1]-!@[CD3]=[N+])]"
    "-!@[!$(*#*)&!D1&!$(C(F)(F)F)&!$(C(Cl)(Cl)Cl)&!$(C(Br)(Br)Br)"
    "&!$(C([CH3])([CH3])[CH3])]"
)


def held_bond_deviation(crystal, ours, match) -> tuple[float, int, int]:
    """Worst dihedral deviation over non-terminal, non-linear acyclic single
    bonds Vina holds rigid (e.g. acyclic amide C-N bonds).

    Returns (worst degrees, number of non-terminal held bonds, number of
    rotatable bonds). Both endpoints and their dihedral reference neighbours
    are mapped through ``match`` so the same four atoms are measured in both
    structures.
    """
    rotatable = {tuple(sorted(m)) for m in crystal.GetSubstructMatches(ROTATABLE)}
    held = []
    for bond in crystal.GetBonds():
        if bond.IsInRing() or bond.GetBondType() != Chem.BondType.SINGLE:
            continue
        a_atom, b_atom = bond.GetBeginAtom(), bond.GetEndAtom()
        # Terminal atoms (D1) and linear sp atoms (e.g. Ar-C#N) have no
        # well-defined torsion angle.
        if a_atom.GetDegree() <= 1 or b_atom.GetDegree() <= 1:
            continue
        if (a_atom.GetHybridization() == Chem.HybridizationType.SP
                or b_atom.GetHybridization() == Chem.HybridizationType.SP):
            continue
        key = tuple(sorted((a_atom.GetIdx(), b_atom.GetIdx())))
        if key not in rotatable:
            held.append(key)

    worst = 0.0
    cconf, oconf = crystal.GetConformer(), ours.GetConformer()
    for a, b in held:
        na = [x.GetIdx() for x in crystal.GetAtomWithIdx(a).GetNeighbors()
              if x.GetIdx() != b]
        nb = [x.GetIdx() for x in crystal.GetAtomWithIdx(b).GetNeighbors()
              if x.GetIdx() != a]
        if not na or not nb:
            continue
        i, j = na[0], nb[0]
        # Skip nearly-collinear bonds where the dihedral is ill-conditioned.
        ang1 = rdMolTransforms.GetAngleDeg(cconf, i, a, b)
        ang2 = rdMolTransforms.GetAngleDeg(cconf, a, b, j)
        if ang1 > 165.0 or ang2 > 165.0:
            continue
        dc = rdMolTransforms.GetDihedralDeg(cconf, i, a, b, j)
        do = rdMolTransforms.GetDihedralDeg(oconf, match[i], match[a], match[b], match[j])
        worst = max(worst, abs(((dc - do + 180) % 360) - 180))
    return worst, len(held), len(rotatable)


#: entry -> (ligand code, the drug it is, the ChEMBL preferred name to match)
PAIRS = [
    ("8t7o", "IV3", "ivosidenib", "IVOSIDENIB"),
    ("6u4j", "PWV", "olutasidenib", "OLUTASIDENIB"),
]

USER_AGENT = "tfm-idh1-pipeline/0.1 (academic research; python-urllib)"


def fetch_component(code: str, run: Run) -> Path:
    """Download the chemical component definition, once, with provenance."""
    paths.ensure(CCD_DIR)
    path = CCD_DIR / f"{code}_ideal.sdf"
    if path.exists():
        run.say(f"  {code}: component definition already present")
        return path
    url = f"https://files.rcsb.org/ligands/download/{code}_ideal.sdf"
    request = urllib.request.Request(url, headers={"User-Agent": USER_AGENT})
    with urllib.request.urlopen(request, timeout=60) as response:
        path.write_bytes(response.read())
    run.say(f"  {code}: downloaded  sha256 {paths.sha256(path)[:16]}")
    return path


def crystal_molecule(entry: str, code: str, run: Run):
    """Deposited coordinates with bond orders from the component definition."""
    atoms = [
        a for a in read_cif_atoms(paths.RAW / "pdb" / f"{entry}.cif")
        if a.resname == code
    ]
    if not atoms:
        fail(f"no atoms for ligand {code} in {entry}")

    # Take the first copy. Copies are compared to each other separately; this
    # comparison is against our single generated conformer.
    groups = group_by_residue(atoms)
    key = sorted(groups)[0]
    members = groups[key]

    # PDB is a fixed-column format and RDKit reads it strictly. Getting this
    # wrong is silent: an off-by-one puts the residue name in the altLoc column
    # and the parser returns a molecule with zero atoms rather than an error.
    # Columns: 1-6 record, 7-11 serial, 13-16 name, 17 altLoc, 18-20 resName,
    # 22 chain, 23-26 resSeq, 31-38/39-46/47-54 xyz, 77-78 element.
    pdb_lines = []
    for i, a in enumerate(members, 1):
        name = a.name if len(a.name) >= 4 else f" {a.name:<3s}"
        pdb_lines.append(
            f"HETATM{i:5d} {name:<4s}{' ':1s}{code:>3s} {a.chain:1s}"
            f"{a.resseq:4d}{' ':1s}   "
            f"{a.x:8.3f}{a.y:8.3f}{a.z:8.3f}"
            f"{1.00:6.2f}{a.bfactor:6.2f}          {a.element:>2s}"
        )
    pdb_lines.append("END")
    raw = Chem.MolFromPDBBlock("\n".join(pdb_lines), removeHs=False, sanitize=False)
    if raw is None:
        fail(f"could not read deposited coordinates for {code}")

    template = Chem.MolFromMolFile(str(fetch_component(code, run)), removeHs=True)
    if template is None:
        fail(f"could not read the component definition for {code}")

    try:
        mol = AllChem.AssignBondOrdersFromTemplate(template, raw)
    except Exception as exc:
        fail(f"could not map bond orders onto {code}: {exc}")
    Chem.AssignStereochemistryFrom3D(mol)
    return mol, f"{key[0]}{key[1]}", len(members)


def neutral_key(mol) -> tuple[str, str]:
    """InChIKey and canonical SMILES of the neutral parent, for comparison.

    Both sides are neutralised first. The crystal has no hydrogens and records
    no charge, so a charge comparison between the two would be comparing our
    assignment against nothing at all.
    """
    uncharger = rdMolStandardize.Uncharger()
    flat = Chem.MolFromSmiles(Chem.MolToSmiles(mol))
    if flat is None:
        return "", ""
    try:
        flat = uncharger.uncharge(flat)
    except Exception:
        pass
    return Chem.MolToInchiKey(flat), Chem.MolToSmiles(flat)


def main() -> None:
    with Run(STAGE, "06_crystal_check", config="library") as run:
        cfg = run.config["conformers"]
        standardised = LIB_DIR / "library_standardised.csv"
        if not standardised.exists():
            fail("no standardised library; run 02_standardise.py first.")
        with standardised.open("r", encoding="utf-8") as fh:
            rows = list(csv.DictReader(fh))

        paths.ensure(OUT, paths.TABLES)
        results = []

        for entry, code, drug, pref in PAIRS:
            run.say("")
            run.say(f"{drug} / {code} in {entry.upper()}")

            crystal, copy_label, n_atoms = crystal_molecule(entry, code, run)
            c_key, c_smiles = neutral_key(crystal)

            ours = [r for r in rows if (r["pref_name"] or "").upper() == pref]
            if not ours:
                run.say(f"  NOT IN LIBRARY: no record named {pref}")
                continue
            row = ours[0]
            our_mol = Chem.MolFromSmiles(row["smiles"])
            o_key, o_smiles = neutral_key(our_mol)

            same_graph = c_key[:14] == o_key[:14]      # skeleton block
            same_stereo = c_key[:25] == o_key[:25]     # skeleton + stereo block

            run.say(f"  deposited : {n_atoms} heavy atoms, copy {copy_label}")
            run.say(f"  ours      : {row['n_heavy_atoms']} heavy atoms, "
                    f"{row['library_id']}")
            run.say(f"  InChIKey deposited {c_key}")
            run.say(f"           ours      {o_key}")
            run.say(f"  same heavy-atom graph : {'YES' if same_graph else 'NO'}")
            run.say(f"  same stereochemistry  : {'YES' if same_stereo else 'NO'}")

            # Build from the NEUTRAL parent, not from the stored record.
            # protonation_index 0 can be an ionised state (olutasidenib's is
            # the anion), and the crystal carries no charge at all, so
            # comparing them directly fails the substructure match. Comparing
            # like with like is also the only honest comparison: the
            # experiment says nothing about protonation.
            our_mol = Chem.MolFromSmiles(o_smiles)
            params = AllChem.ETKDGv3()
            params.randomSeed = cfg["seed"]
            params.pruneRmsThresh = cfg["prune_rms"]
            molh = Chem.AddHs(our_mol)
            ids = AllChem.EmbedMultipleConfs(molh, numConfs=cfg["n_conformers"],
                                             params=params)
            energies = [e for _c, e in AllChem.MMFFOptimizeMoleculeConfs(
                molh, maxIters=cfg["max_iterations"])]
            order = sorted(range(len(ids)), key=energies.__getitem__)
            heavy_all = Chem.RemoveHs(molh)

            def conformer(rank: int):
                single = Chem.Mol(heavy_all)
                single.RemoveAllConformers()
                single.AddConformer(heavy_all.GetConformer(ids[order[rank]]),
                                    assignId=True)
                return single

            ours3d = conformer(0)          # what the pipeline keeps

            # Ensemble coverage: does the conformer set we generate CONTAIN the
            # bound conformation? That is the question "can we build this
            # molecule" actually asks. The kept conformer answers a different
            # one, since it is chosen on MMFF energy, and for ivosidenib the
            # gap between the kept conformer and the closest one is 0.16
            # kcal/mol, which is below the force field's accuracy.
            closest = None
            closest_rmsd = None
            closest_rank = None
            closest_dE = None
            for rank in range(len(order)):
                cand = conformer(rank)
                try:
                    r = rdMolAlign.GetBestRMS(cand, Chem.Mol(crystal))
                except Exception:
                    continue
                if closest_rmsd is None or r < closest_rmsd:
                    closest_rmsd, closest_rank = r, rank
                    closest_dE = energies[order[rank]] - energies[order[0]]
                    closest = cand

            rmsd = ring_rmsd = None
            ring_rmsds: list[float] = []
            held_dev = n_held = n_rot = None
            if same_graph:
                try:
                    # Symmetry-aware: GetBestRMS enumerates automorphisms, so a
                    # symmetric ring cannot inflate the number by atom labelling.
                    #
                    # Called on ours3d itself, not on a copy: GetBestRMS leaves
                    # the probe in the aligned state, and that aligned geometry
                    # is what gets exported. Passing a copy computes the right
                    # number but exports an unaligned structure, which renders
                    # as two molecules sitting side by side instead of an
                    # overlay.
                    rmsd = rdMolAlign.GetBestRMS(ours3d, Chem.Mol(crystal))
                except Exception as exc:
                    run.say(f"  RMSD unavailable: {exc}")

                # Pucker is measured PER RING, each aligned on its own atoms.
                #
                # Aligning all ring atoms together measures something else
                # entirely: the relative orientation of the rings, which is
                # torsional and which docking re-samples. For ivosidenib that
                # read 3.94 A, larger than the whole-molecule RMSD, while every
                # individual ring was within 0.25 A. Only the per-ring number
                # bears on the limitation, because a ring pucker is what Vina
                # does NOT re-sample.
                match = ours3d.GetSubstructMatch(crystal)
                if match:
                    held_dev, n_held, n_rot = held_bond_deviation(
                        crystal, ours3d, match)
                    for ring in crystal.GetRingInfo().AtomRings():
                        try:
                            amap = [(match[i], i) for i in ring]
                            r = rdMolAlign.AlignMol(
                                Chem.Mol(ours3d), Chem.Mol(crystal), atomMap=amap)
                            ring_rmsds.append(round(r, 3))
                        except Exception:
                            pass
                    if ring_rmsds:
                        ring_rmsd = max(ring_rmsds)

            if rmsd is not None:
                run.say(f"  kept conformer, RMSD to crystal     : {rmsd:.2f} A"
                        f"   (lowest MMFF energy)")
            if closest_rmsd is not None:
                run.say(f"  CLOSEST conformer in our ensemble   : "
                        f"{closest_rmsd:.2f} A   (energy rank "
                        f"{closest_rank + 1} of {len(order)}, "
                        f"{closest_dE:+.2f} kcal/mol)")
            if ring_rmsd is not None:
                run.say(f"  worst single-ring pucker RMSD       : {ring_rmsd:.3f} A"
                        f"   (the part Vina cannot re-sample)")
                run.say(f"  per ring                            : "
                        + ", ".join(f"{r:.3f}" for r in ring_rmsds))
            if held_dev is not None:
                run.say(f"  {n_rot} rotatable bonds are re-sampled by docking; "
                        f"{n_held} acyclic single bonds are held")
                run.say(f"  worst HELD-bond deviation           : {held_dev:.1f} deg"
                        f"   (this one does reach the pose)")

            # Both structures go to the viewer so the comparison can be seen.
            (OUT / f"{drug}_crystal.sdf").write_text(
                Chem.MolToMolBlock(crystal), encoding="utf-8")
            (OUT / f"{drug}_generated.sdf").write_text(
                Chem.MolToMolBlock(ours3d), encoding="utf-8")
            if closest is not None:
                # Aligned the same way, so all three overlay in the viewer.
                rdMolAlign.GetBestRMS(closest, Chem.Mol(crystal))
                (OUT / f"{drug}_closest.sdf").write_text(
                    Chem.MolToMolBlock(closest), encoding="utf-8")

            results.append({
                "drug": drug, "entry": entry.upper(), "ligand_code": code,
                "copy": copy_label,
                "deposited_heavy_atoms": n_atoms,
                "our_heavy_atoms": int(row["n_heavy_atoms"]),
                "library_id": row["library_id"],
                "deposited_inchikey": c_key,
                "our_inchikey": o_key,
                "same_graph": int(same_graph),
                "same_stereochemistry": int(same_stereo),
                "rmsd_A": round(rmsd, 3) if rmsd is not None else "",
                "worst_ring_pucker_rmsd_A": round(ring_rmsd, 3) if ring_rmsd is not None else "",
                "per_ring_pucker_rmsd_A": ";".join(str(r) for r in ring_rmsds),
                "n_rotatable_bonds": n_rot if n_rot is not None else "",
                "n_held_bonds": n_held if n_held is not None else "",
                "worst_held_bond_deviation_deg": (round(held_dev, 1)
                                                  if held_dev is not None else ""),
                "n_conformers": len(order),
                "closest_rmsd_A": round(closest_rmsd, 3) if closest_rmsd is not None else "",
                "closest_energy_rank": (closest_rank + 1) if closest_rank is not None else "",
                "closest_delta_energy_kcal": round(closest_dE, 3) if closest_dE is not None else "",
            })

        with (paths.TABLES / "library_crystal_check.csv").open(
                "w", newline="", encoding="utf-8") as fh:
            w = csv.DictWriter(fh, fieldnames=list(results[0].keys()))
            w.writeheader()
            w.writerows(results)
        (OUT / "crystal_check.json").write_text(
            json.dumps(results, indent=2) + "\n", encoding="utf-8")

        run.say("")
        passed = sum(r["same_graph"] and r["same_stereochemistry"] for r in results)
        run.count("comparisons", len(results))
        run.count("identical molecule and stereochemistry", passed)
        if passed != len(results):
            fail("a prepared drug does not match the deposited one. The library "
                 "is wrong, not the crystal.")
        run.say("\nIdentity confirmed for both. The RMSD values above are "
                "reported for information:\nan MMFF-minimised conformer is not "
                "expected to reproduce a bound pose, and\nthe library protocol does not ask "
                "it to.")
        run.say(f"\nwritten  {paths.TABLES / 'library_crystal_check.csv'}")
        run.say(f"         {OUT}")


if __name__ == "__main__":
    main()
