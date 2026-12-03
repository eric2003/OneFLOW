"""S-bend-specific construction of the two generic planar-cut inputs.

This module knows the S-bend centerline convention. The shared cutter does
not: it receives only the resulting points, normals and retained half-spaces.
"""
from __future__ import annotations

import math
from collections.abc import Mapping
from typing import Any


def build_s_bend_cut_planes(parameters: Mapping[str, Any]) -> dict[str, dict[str, Any]]:
    """Return inlet/outlet planes for the straight terminal portions.

    The S-bend centerline lies in the XY plane, starts along +X and finishes
    along +X. The outlet's Y offset follows the two equal-radius arcs.
    """
    required = (
        "centerline_radius", "inlet_length", "outlet_length",
        "arc_angle_degrees", "inlet_divisions", "outlet_divisions",
    )
    missing = [name for name in required if name not in parameters]
    if missing:
        raise ValueError(f"Missing S-bend cut-plane parameters: {missing}")
    values = {name: float(parameters[name]) for name in required[:4]}
    if not all(math.isfinite(value) for value in values.values()):
        raise ValueError("S-bend cut-plane dimensions and angle must be finite")
    if values["centerline_radius"] <= 0 or values["inlet_length"] <= 0 or values["outlet_length"] <= 0:
        raise ValueError("S-bend centerline radius and straight lengths must be positive")
    if not 0.0 < values["arc_angle_degrees"] < 90.0:
        raise ValueError("S-bend arc angle must be between 0 and 90 degrees")
    inlet_divisions = int(parameters["inlet_divisions"])
    outlet_divisions = int(parameters["outlet_divisions"])
    if inlet_divisions < 1 or outlet_divisions < 1:
        raise ValueError("S-bend straight sections require at least one division")

    radius = values["centerline_radius"]
    angle = math.radians(values["arc_angle_degrees"])
    inlet_x = -values["inlet_length"] + values["inlet_length"] / inlet_divisions
    outlet_x = 2.0 * radius * math.sin(angle) + values["outlet_length"] - values["outlet_length"] / outlet_divisions
    outlet_y = 2.0 * radius * (1.0 - math.cos(angle))
    return {
        "inlet": {
            "point": [inlet_x, 0.0, 0.0],
            "normal": [1.0, 0.0, 0.0],
            "keep_positive": True,
        },
        "outlet": {
            "point": [outlet_x, outlet_y, 0.0],
            "normal": [1.0, 0.0, 0.0],
            "keep_positive": False,
        },
    }
