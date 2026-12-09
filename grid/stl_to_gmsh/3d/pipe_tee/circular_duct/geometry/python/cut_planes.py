"""Circular T-junction adapter for the geometry-agnostic multi-plane cutter."""
from __future__ import annotations


def build_circular_tee_cut_planes() -> list[dict]:
    """Cut the three terminal ports at the canonical benchmark envelope.

    The OCC-to-STL source retains its original terminal caps. The cutter treats
    the STL as blind input and reuses complete coplanar caps at the three
    nominal terminal planes.
    """
    return [
        {
            "name": "main_left",
            "point": [-30.0, 0.0, 0.0],
            "normal": [1.0, 0.0, 0.0],
            "keep_positive": True,
        },
        {
            "name": "main_right",
            "point": [30.0, 0.0, 0.0],
            "normal": [1.0, 0.0, 0.0],
            "keep_positive": False,
        },
        {
            "name": "branch",
            "point": [0.0, 0.0, 40.0],
            "normal": [0.0, 0.0, 1.0],
            "keep_positive": False,
        },
    ]
