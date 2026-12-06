"""Circular T-junction adapter for the geometry-agnostic multi-plane cutter."""
from __future__ import annotations


def build_circular_tee_cut_planes() -> list[dict]:
    """Trim the three terminal ports slightly inside the source STL caps.

    The source shell is extended 0.12 m beyond the nominal three terminal
    planes. The cutter therefore reconstructs caps at the exact benchmark
    envelope instead of shortening the geometry or relabeling source caps.
    """
    return [
        {
            "name": "main_left",
            "point": [-2.0, 0.0, 0.0],
            "normal": [1.0, 0.0, 0.0],
            "keep_positive": True,
        },
        {
            "name": "main_right",
            "point": [2.0, 0.0, 0.0],
            "normal": [1.0, 0.0, 0.0],
            "keep_positive": False,
        },
        {
            "name": "branch",
            "point": [0.0, 0.0, 2.5],
            "normal": [0.0, 0.0, 1.0],
            "keep_positive": False,
        },
    ]
