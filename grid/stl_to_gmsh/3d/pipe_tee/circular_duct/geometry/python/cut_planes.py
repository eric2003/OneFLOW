"""Circular T-junction adapter for the geometry-agnostic multi-plane cutter."""
from __future__ import annotations


def build_circular_tee_cut_planes() -> list[dict]:
    """Cut the three terminal ports at the canonical benchmark envelope.

    The OCC source shell is extended 0.12 mm beyond the nominal terminal
    planes. Cutting at the nominal locations therefore removes only the short
    terminal extensions and reconstructs the three intended port caps.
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
