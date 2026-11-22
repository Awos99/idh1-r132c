"""Moving coordinates between the deposited frame and a region's own frame.

gnina's search box is axis-aligned: a centre and three side lengths, nothing
else. Nine of the twelve regions are rotated cubes, so they cannot be given to
gnina in the deposited frame. The receptor is written once per region, rotated
so that the box becomes axis-aligned and centred on the origin, and poses come
back in that same frame.

The convention, stated once here and nowhere else:

    region frame:     a' = R (a - c)
    deposited frame:  a  = R^T a' + c

with ``R`` from the region's quaternion and ``c`` its centre in the deposited
frame.

**Both directions live here together, deliberately.** The failure this guards
against is a pose measured in one frame against a reference in the other,
which produces a number that is entirely plausible and entirely wrong. Two
implementations in two scripts is how the inverse drifts from the forward.
``02_selftest_frames.py`` is the gate.
"""

from __future__ import annotations

import numpy as np

from tfm.structure import quaternion_to_matrix


def region_transform(region: dict) -> tuple[np.ndarray, np.ndarray]:
    """``(R, c)`` for a region, as exported by the region pipeline."""
    R = quaternion_to_matrix(np.asarray(region["quaternion"], float))
    c = np.asarray(region["centre"], float)
    return R, c


def to_region(points: np.ndarray, region: dict) -> np.ndarray:
    """Deposited frame to region frame: ``a' = R (a - c)``."""
    R, c = region_transform(region)
    return (np.atleast_2d(points) - c) @ R.T


def from_region(points: np.ndarray, region: dict) -> np.ndarray:
    """Region frame to deposited frame: ``a = R^T a' + c``.

    This is the one every pose goes through before it is measured against
    anything.
    """
    R, c = region_transform(region)
    return np.atleast_2d(points) @ R + c


def box_for_gnina(region: dict) -> dict:
    """The search box as gnina takes it, in the region's own frame.

    Centred on the origin by construction, because that is what the frame
    change is for.
    """
    sides = np.asarray(region.get("sides") or [region["side"]] * 3, float)
    return {
        "center_x": 0.0, "center_y": 0.0, "center_z": 0.0,
        "size_x": float(sides[0]),
        "size_y": float(sides[1]),
        "size_z": float(sides[2]),
    }
