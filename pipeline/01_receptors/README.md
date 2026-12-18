# 01 · Receptors and search regions

[Workflow](../../docs/README.md) · [Configuration](../../config/receptors.yaml) · [Source checksums](../../data/raw/pdb/PROVENANCE.md) · [Region table](../../results/tables/receptor_regions.csv)

Viewer step 01 uses these files to show the three deposited structures. Viewer step 03 compares their search regions.

| PDB | Variant | Deposited ligand | Region retained |
| --- | --- | --- | --- |
| 6IO0 | R132C | Compound A, AOU | A |
| 6U4J | R132H proxy | Olutasidenib, PWV | A |
| 8T7O | R132H proxy | Ivosidenib, IV3 | X |

## Inputs and order

The original download script named in the provenance file is absent from this checkout. Obtain both PDB and mmCIF snapshots from the recorded sources and compare their SHA-256 digests with the manifest. The six filenames are lowercase, for example `data/raw/pdb/6io0.cif` and `data/raw/pdb/6io0.pdb`. Record a different revision as a new input.

Run from the repository root in a separate analysis copy with the [environment](../../env/README.md) prepared.

```sh
uv run --frozen python pipeline/01_receptors/02_ligands.py
uv run --frozen python pipeline/01_receptors/03_superpose.py
uv run --frozen python pipeline/01_receptors/04_selftest_boxes.py
uv run --frozen python pipeline/01_receptors/06_regions.py
uv run --frozen python pipeline/01_receptors/05_export_app.py
```

The ligand inventory identifies each organic group from coordinates and metadata. Superposition evaluates both chain assignments on the dimer. The self-test must recover both reference boxes before region construction. Export last so the viewer receives all twelve regions, ligand markers and structure files.

A and B refer to symmetry-related side pockets. X is the central axis position. M covers all three for a comparison experiment. The side-length rule for focused cubes excludes residue 132 heavy atoms from the interior. Individual poses still need contact checks in [stage 04](../04_screening/README.md). Coordinates, distances and box lengths are in ångströms.

The exported whole-dimer alignments and the chain-pair comparison in [stage 03](../03_validation/README.md) use different fits. Always specify which fit a pocket RMSD refers to.
