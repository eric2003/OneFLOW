"""Construct geometry-specific planar-cut inputs from a rectangular diffuser config."""
from __future__ import annotations

import math
from collections.abc import Mapping


def build_cut_planes(config: Mapping) -> dict:
    """Place transverse cuts inside the two terminal station intervals.

    The generic cutter receives only plane points, normals and retained
    half-spaces. It does not inspect this configuration or any geometry sidecar.
    """
    stations = config.get("geometry", {}).get("stations")
    if not isinstance(stations, list) or len(stations) < 2:
        raise ValueError("At least two configured stations are required")
    first, second = stations[0], stations[1]
    penultimate, last = stations[-2], stations[-1]
    inlet_divisions = first.get("divisions_to_next", 1)
    outlet_divisions = penultimate.get("divisions_to_next", 1)
    for label, value in (("inlet divisions", inlet_divisions), ("outlet divisions", outlet_divisions)):
        if isinstance(value, bool) or not isinstance(value, int) or value < 1:
            raise ValueError(f"{label} must be a positive integer")
    x0, x1 = float(first["x"]), float(second["x"])
    x2, x3 = float(penultimate["x"]), float(last["x"])
    if not all(math.isfinite(value) for value in (x0, x1, x2, x3)):
        raise ValueError("Terminal station coordinates must be finite")
    # Keep both cuts strictly inside a sampled sweep interval. Cutting exactly
    # on a station ring makes the cap perimeter coincide with existing STL
    # edges and can create non-manifold edges when the cap is added.
    inlet_step = (x1 - x0) / inlet_divisions
    outlet_step = (x3 - x2) / outlet_divisions
    inlet_x = x0 + 0.5 * inlet_step
    outlet_x = x3 - 0.5 * outlet_step
    if not inlet_x < outlet_x:
        raise ValueError("Inlet and outlet cut planes must be strictly ordered")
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
