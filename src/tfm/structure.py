"""Minimal, auditable mmCIF reading and the geometry the receptor stage needs.

Deliberately not a structural-biology framework. Every number this project
reports about a structure has to trace to a column in a file with a recorded
SHA-256, and that is only checkable if the parsing is short enough to read.
What is here is the ``atom_site`` loop and nothing else.

mmCIF's ``atom_site`` is a ``loop_`` whose column order is declared by name, so
fields are looked up by name rather than by position. That is the one thing a
fixed-column PDB parser cannot do safely, and the reason the ``.cif`` is treated
as authoritative while the ``.pdb`` is kept only for convenience.

Conventions, which hold everywhere in this project:

- **Heavy atoms only.** These are 2.0 to 2.2 Angstrom structures with no
  hydrogens, so a hydrogen in the file would itself be suspicious.
- **Alternate locations are all retained.** Discarding them silently changes
  atom counts; a caller that needs one copy selects it explicitly.
- **Grouping is by (chain, residue number, insertion code)**, never by residue
  name, because a ligand code must never be assumed.
"""

from __future__ import annotations

import math
from dataclasses import dataclass
from pathlib import Path

import numpy as np

#: Solvent, cryoprotectant and buffer components. FLC is on this list
#: deliberately: it is a citrate anion present in 6U4J and absent from most
#: published discard lists, and leaving it off makes a naive ligand filter
#: return a buffer component as the reference ligand.
SOLVENT_AND_BUFFER = {
    "HOH", "DOD", "WAT", "GOL", "EDO", "PEG", "PGE", "MPD", "DMS",
    "SO4", "PO4", "CL", "NA", "K", "MG", "CA", "ZN", "MN", "ACT",
    "CIT", "FLC", "TRS", "EPE", "FMT", "IOD", "BR",
}

#: Cofactors. Not solvent, and not the reference ligand either.
COFACTORS = {"NDP", "NAP", "NAD", "NAI", "FAD", "FMN", "ATP", "ADP"}


@dataclass(frozen=True, slots=True)
class Atom:
    group: str          # ATOM or HETATM
    serial: int
    name: str           # atom name, e.g. "SG", "CA"
    altloc: str
    resname: str
    chain: str          # auth_asym_id: the chain as the depositors label it
    resseq: int         # auth_seq_id
    icode: str
    x: float
    y: float
    z: float
    occupancy: float
    bfactor: float
    element: str

    @property
    def xyz(self) -> np.ndarray:
        return np.array([self.x, self.y, self.z])

    @property
    def key(self) -> tuple[str, int, str]:
        """Grouping key: chain, residue number, insertion code."""
        return (self.chain, self.resseq, self.icode)


def _clean(value: str) -> str:
    return "" if value in (".", "?") else value


def read_cif_atoms(path: Path) -> list[Atom]:
    """Read the ``atom_site`` loop of an mmCIF file. Heavy atoms only.

    Columns are resolved by their declared names, so a file that orders them
    differently still reads correctly.
    """
    text = path.read_text(encoding="utf-8", errors="replace").splitlines()

    columns: list[str] = []
    atoms: list[Atom] = []
    in_loop = False
    in_header = False

    for line in text:
        stripped = line.strip()

        if stripped == "loop_":
            in_loop, in_header, columns = True, False, []
            continue

        if in_loop and stripped.startswith("_atom_site."):
            in_header = True
            columns.append(stripped.split(".", 1)[1].split()[0])
            continue

        if in_header and not stripped.startswith("_atom_site."):
            # The header has ended; data rows run until the next loop or stop.
            if not stripped or stripped.startswith(("#", "loop_", "_", "data_")):
                in_loop = in_header = False
                columns = []
                continue

            fields = stripped.split()
            if len(fields) != len(columns):
                continue
            row = dict(zip(columns, fields))

            element = _clean(row.get("type_symbol", "")).upper()
            if element == "H" or element == "D":
                continue

            try:
                atoms.append(Atom(
                    group=row.get("group_PDB", "ATOM"),
                    serial=int(row.get("id", 0)),
                    name=_clean(row.get("label_atom_id", "")).strip('"'),
                    altloc=_clean(row.get("label_alt_id", "")),
                    resname=_clean(row.get("auth_comp_id") or row.get("label_comp_id", "")),
                    chain=_clean(row.get("auth_asym_id") or row.get("label_asym_id", "")),
                    resseq=int(row.get("auth_seq_id") or row.get("label_seq_id") or 0),
                    icode=_clean(row.get("pdbx_PDB_ins_code", "")),
                    x=float(row["Cartn_x"]),
                    y=float(row["Cartn_y"]),
                    z=float(row["Cartn_z"]),
                    occupancy=float(row.get("occupancy", 1.0) or 1.0),
                    bfactor=float(row.get("B_iso_or_equiv", 0.0) or 0.0),
                    element=element,
                ))
            except (KeyError, ValueError):
                continue

    return atoms


def cif_entry_metadata(path: Path) -> dict[str, str]:
    """Entry title and the latest revision date, read from the file itself."""
    meta: dict[str, str] = {}
    lines = path.read_text(encoding="utf-8", errors="replace").splitlines()
    for i, line in enumerate(lines):
        s = line.strip()
        if s.startswith("_struct.title"):
            value = s[len("_struct.title"):].strip()
            if not value and i + 1 < len(lines):
                value = lines[i + 1].strip()
            meta["title"] = value.strip("';\"")
        if s.startswith("_pdbx_audit_revision_history.revision_date"):
            meta.setdefault("revision_date", s.split()[-1])
        if s.startswith("_citation.pdbx_database_id_DOI"):
            meta.setdefault("doi", s.split()[-1].strip("'\""))
    # Revision history is usually a loop; take the last date-looking token.
    dates = [
        tok for line in lines for tok in line.split()
        if len(tok) == 10 and tok[4] == "-" and tok[7] == "-"
    ]
    if dates:
        meta["revision_date"] = max(dates)
    return meta


def coords(atoms: list[Atom]) -> np.ndarray:
    return np.array([[a.x, a.y, a.z] for a in atoms], dtype=float)


def centroid(atoms: list[Atom]) -> np.ndarray:
    return coords(atoms).mean(axis=0)


def longest_dimension(atoms: list[Atom]) -> float:
    """Largest atom-to-atom separation, in Angstrom."""
    xyz = coords(atoms)
    if len(xyz) < 2:
        return 0.0
    diff = xyz[:, None, :] - xyz[None, :, :]
    return float(np.sqrt((diff ** 2).sum(-1)).max())


def min_distance(a: list[Atom], b: list[Atom]) -> float:
    """Minimum heavy-atom to heavy-atom separation between two groups."""
    xa, xb = coords(a), coords(b)
    diff = xa[:, None, :] - xb[None, :, :]
    return float(np.sqrt((diff ** 2).sum(-1)).min())


def group_by_residue(atoms: list[Atom]) -> dict[tuple[str, int, str], list[Atom]]:
    """Group atoms by (chain, resseq, icode). Never by residue name."""
    groups: dict[tuple[str, int, str], list[Atom]] = {}
    for atom in atoms:
        groups.setdefault(atom.key, []).append(atom)
    return groups


def quaternion_to_matrix(q: np.ndarray) -> np.ndarray:
    """Rotation matrix from a (w, x, y, z) quaternion."""
    w, x, y, z = q / np.linalg.norm(q)
    return np.array([
        [1 - 2 * (y * y + z * z), 2 * (x * y - w * z), 2 * (x * z + w * y)],
        [2 * (x * y + w * z), 1 - 2 * (x * x + z * z), 2 * (y * z - w * x)],
        [2 * (x * z - w * y), 2 * (y * z + w * x), 1 - 2 * (x * x + y * y)],
    ])


def matrix_to_quaternion(R: np.ndarray) -> np.ndarray:
    """(w, x, y, z) quaternion from a rotation matrix, w >= 0."""
    trace = np.trace(R)
    if trace > 0:
        s = math.sqrt(trace + 1.0) * 2
        w, x, y, z = 0.25 * s, (R[2, 1] - R[1, 2]) / s, (R[0, 2] - R[2, 0]) / s, (R[1, 0] - R[0, 1]) / s
    elif R[0, 0] > R[1, 1] and R[0, 0] > R[2, 2]:
        s = math.sqrt(1.0 + R[0, 0] - R[1, 1] - R[2, 2]) * 2
        w, x, y, z = (R[2, 1] - R[1, 2]) / s, 0.25 * s, (R[0, 1] + R[1, 0]) / s, (R[0, 2] + R[2, 0]) / s
    elif R[1, 1] > R[2, 2]:
        s = math.sqrt(1.0 + R[1, 1] - R[0, 0] - R[2, 2]) * 2
        w, x, y, z = (R[0, 2] - R[2, 0]) / s, (R[0, 1] + R[1, 0]) / s, 0.25 * s, (R[1, 2] + R[2, 1]) / s
    else:
        s = math.sqrt(1.0 + R[2, 2] - R[0, 0] - R[1, 1]) * 2
        w, x, y, z = (R[1, 0] - R[0, 1]) / s, (R[0, 2] + R[2, 0]) / s, (R[1, 2] + R[2, 1]) / s, 0.25 * s
    q = np.array([w, x, y, z])
    return q if q[0] >= 0 else -q
