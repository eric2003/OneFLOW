"""Straight-diffuser-specific construction of generic planar-cut inputs."""
from __future__ import annotations

import math
from collections.abc import Mapping


def build_diffuser_cut_planes(parameters: Mapping) -> dict:
    """Return two transverse planes just inside the straight terminal sections.

    The generic cutter receives only points, normals and retained half-spaces;
    it has no knowledge of the diffuser profile or dimensions.
    """
    required = (
        "inlet_length", "diffuser_length", "outlet_length",
        "inlet_divisions", "outlet_divisions",
    )
    missing = [name for name in required if name not in parameters]
    if missing:
        raise ValueError(f"Missing diffuser cut-plane parameters: {missing}")
    dimensions = [float(parameters[name]) for name in required[:3]]
    if not all(math.isfinite(value) and value > 0 for value in dimensions):
        raise ValueError("Diffuser cut-plane lengths must be finite and positive")
    divisions = []
    for name in ("inlet_divisions", "outlet_divisions"):
        value = parameters[name]
        if isinstance(value, bool) or not isinstance(value, int) or value < 1:
            raise ValueError(f"{name} must be a positive integer")
        divisions.append(value)

    inlet_length, diffuser_length, outlet_length = dimensions
    inlet_divisions, outlet_divisions = divisions
    inlet_x = -inlet_length + inlet_length / inlet_divisions
    outlet_x = diffuser_length + outlet_length - outlet_length / outlet_divisions
    if inlet_x >= outlet_x:
        raise ValueError("Diffuser inlet and outlet cut planes must be ordered")
    return {
        "inlet": {
            "point": [inlet_x, 0.0, 0.0],
            "normal": [1.0, 0.0, 0.0],
            "keep_positive": True,
        },
        "outlet": {
            "point": [outlet_x, 0.0, 0.0],
            "normal": [1.0, 0.0, 0.0],
            "keep_positive": False,
        },
    }
