"""Search-region geometry: the analytic box rule and its verification.

The rule, settled in Chapter 3 §3.3.2 and implemented here rather than
redesigned:

    side = 2 x min over residue-132 heavy atoms (both chains) of ||a_j - c||

**Why that is the answer.** A cube can be rotated, and whether an atom falls
inside depends on orientation, so size and orientation are one problem, not
two. For a cube centred at ``c`` with half-side ``h`` and orientation ``R``, an
atom ``a`` is strictly outside exactly when ``||R(a - c)||_inf >= h``. The
largest cube excluding every atom of a set is therefore

    h* = max over R of ( min over j of ||R(a_j - c)||_inf )

and because the Chebyshev norm never exceeds the Euclidean one, that is bounded
above by ``min_j ||a_j - c||_2``. The bound is attained by rotating so the
nearest atom points straight out of a face. No rotation can do better.

**The supremum lies on the boundary**, so containment is tested **strictly**.
The limiting atom sits exactly on a face of the optimal cube; testing with
``<=`` reports the optimum itself as a failure.

**The optimum is degenerate.** One constraint is active, so every rotation
carrying that atom onto a coordinate axis attains the same side. The family is
parameterised here by a spin about that axis, and members differ not in size
but in what else they enclose.
"""

from __future__ import annotations

import numpy as np

from tfm.structure import quaternion_to_matrix


def analytic_half_side(centre: np.ndarray, excluded: np.ndarray) -> tuple[float, int]:
    """Largest half-side excluding every point in ``excluded``, and which one binds."""
    d = np.sqrt(((excluded - centre) ** 2).sum(axis=1))
    i = int(np.argmin(d))
    return float(d[i]), i


def rotation_to_axis(u: np.ndarray, axis: np.ndarray | None = None) -> np.ndarray:
    """A rotation taking unit vector ``u`` onto ``axis`` (default +x)."""
    axis = np.array([1.0, 0.0, 0.0]) if axis is None else axis
    u = u / np.linalg.norm(u)
    axis = axis / np.linalg.norm(axis)
    v = np.cross(u, axis)
    c = float(np.dot(u, axis))
    if np.linalg.norm(v) < 1e-12:
        if c > 0:
            return np.eye(3)
        # 180-degree rotation about any axis orthogonal to `axis` (det = +1)
        ref = np.array([0.0, 1.0, 0.0]) if abs(axis[1]) < 0.9 else np.array([0.0, 0.0, 1.0])
        perp = np.cross(axis, ref)
        perp = perp / np.linalg.norm(perp)
        return 2.0 * np.outer(perp, perp) - np.eye(3)
    vx = np.array([[0, -v[2], v[1]], [v[2], 0, -v[0]], [-v[1], v[0], 0]])
    return np.eye(3) + vx + vx @ vx * ((1 - c) / (np.linalg.norm(v) ** 2))


def spin_about_x(theta_deg: float) -> np.ndarray:
    t = np.radians(theta_deg)
    return np.array([[1, 0, 0],
                     [0, np.cos(t), -np.sin(t)],
                     [0, np.sin(t), np.cos(t)]])


def degenerate_family(centre: np.ndarray, limiting: np.ndarray,
                      step_deg: float = 0.1) -> list[tuple[float, np.ndarray]]:
    """Rotations attaining the analytic optimum, indexed by spin angle.

    The cube maps onto itself under a quarter turn about a face normal, so the
    family is covered by spins over [0, 90).
    """
    u = limiting - centre
    R0 = rotation_to_axis(u)
    return [(float(t), spin_about_x(t) @ R0)
            for t in np.arange(0.0, 90.0, step_deg)]


#: Tolerance on the face, in Angstrom. Chosen from measurement, not taste: at
#: the optimum the limiting atom's Chebyshev distance equals the half-side to
#: about 1e-15 A, and whether the comparison lands inside or outside is decided
#: by rounding. For 6IO0 it rounded outside; for 6U4J B it rounded inside and
#: reported residue 132 enclosed by a box defined to exclude it. The next
#: nearest atom in that case is 0.49 A clear, so anything far below atomic
#: scale separates the boundary from a real containment.
FACE_TOLERANCE_A = 1e-9


def inside_strict(points: np.ndarray, centre: np.ndarray, R: np.ndarray,
                  half: float, tol: float = FACE_TOLERANCE_A) -> np.ndarray:
    """Boolean mask of points strictly inside the oriented cube.

    STRICT, deliberately, because the supremum lies on the boundary: the
    limiting atom sits exactly on a face at the optimum. An earlier pass used
    ``<=`` and reported the optimal box as violating its own constraint.

    The tolerance exists for the same reason in the opposite direction. "On the
    face" is exact in the mathematics and approximate in floating point, so a
    bare ``<`` classifies the limiting atom by rounding noise.

    ``half`` is a scalar for a cube, or three half-sides for a rectangular
    box. The two agree where both apply: a scalar broadcasts to all axes.
    """
    local = (points - centre) @ R.T
    return np.all(np.abs(local) < np.asarray(half, float) - tol, axis=1)


def corners(centre: np.ndarray, R: np.ndarray, half: float) -> list[list[float]]:
    """The eight corners. ``half`` is a scalar, or three half-sides."""
    signs = np.array([[sx, sy, sz] for sx in (-1, 1) for sy in (-1, 1)
                      for sz in (-1, 1)], dtype=float)
    return [(centre + (s * half) @ R).tolist() for s in signs]


# ---------------------------------------------------------------------------
# Confirmatory search over SO(3)
# ---------------------------------------------------------------------------

def _van_der_corput(n: int, base: int) -> np.ndarray:
    out = np.zeros(n)
    for i in range(n):
        f, r, k = 1.0 / base, 0.0, i + 1
        while k:
            r += f * (k % base)
            k //= base
            f /= base
        out[i] = r
    return out


def hammersley(n: int) -> np.ndarray:
    """n points in the unit cube, deterministic, no seed."""
    return np.column_stack([
        (np.arange(n) + 0.5) / n,
        _van_der_corput(n, 2),
        _van_der_corput(n, 3),
    ])


def sobol(n: int, seed: int) -> np.ndarray:
    from scipy.stats import qmc
    return qmc.Sobol(d=3, scramble=True, seed=seed).random(n)


def shoemake(u: np.ndarray) -> np.ndarray:
    """Haar-uniform quaternions from points in the unit cube (Shoemake 1992)."""
    u1, u2, u3 = u[:, 0], u[:, 1], u[:, 2]
    s1, s2 = np.sqrt(1 - u1), np.sqrt(u1)
    t1, t2 = 2 * np.pi * u2, 2 * np.pi * u3
    return np.column_stack([s2 * np.cos(t2), s1 * np.sin(t1),
                            s1 * np.cos(t1), s2 * np.sin(t2)])


def search_best_half_side(centre: np.ndarray, excluded: np.ndarray,
                          samples: int, sequence: str, seed: int) -> float:
    """Largest half-side found by sampling SO(3). Confirmatory, not definitive.

    If this exceeds the analytic ceiling the implementation is wrong, and if it
    falls well short the search is too sparse. Either way it is a check on the
    formula rather than a substitute for it.
    """
    u = hammersley(samples) if sequence == "hammersley" else sobol(samples, seed)
    quats = shoemake(u)
    rel = excluded - centre
    best = 0.0
    chunk = 20000
    for start in range(0, len(quats), chunk):
        for q in quats[start:start + chunk]:
            R = quaternion_to_matrix(q)
            value = np.max(np.abs(rel @ R.T), axis=1).min()
            if value > best:
                best = float(value)
    return best
