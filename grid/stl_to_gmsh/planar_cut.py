"""Shared argument construction for planar cuts across straight ducts."""
from __future__ import annotations

import json
import math
from pathlib import Path


def linear_duct_cut_arguments(
    source_stl: Path,
    output_directory: Path,
    stage_config: Path,
    *,
    geometry_name: str,
) -> list[str]:
    """Build two opposed end-cut arguments from a duct stage configuration."""
    document = json.loads(stage_config.read_text(encoding="utf-8"))
    parameters = document.get("generator", {}).get("parameters", {})
    try:
        length = float(parameters["length"])
        cut = document.get("surface_cut", {})
        inlet_fraction = float(cut.get("inlet_offset_fraction", 0.0125))
        outlet_fraction = float(cut.get("outlet_offset_fraction", 0.0125))
    except (KeyError, TypeError, ValueError) as error:
        raise ValueError(f"{geometry_name} planar-cut configuration is invalid") from error

    if (
        not math.isfinite(length)
        or length <= 0.0
        or not math.isfinite(inlet_fraction)
        or not math.isfinite(outlet_fraction)
        or not 0.0 < inlet_fraction < 0.5
        or not 0.0 < outlet_fraction < 0.5
    ):
        raise ValueError(
            f"{geometry_name} planar-cut length must be positive and fractions must lie in (0, 0.5)"
        )

    inlet_x = length * inlet_fraction
    outlet_x = length * (1.0 - outlet_fraction)
    if inlet_x >= outlet_x:
        raise ValueError(f"{geometry_name} inlet/outlet cut planes overlap")

    return [
        "--input", str(source_stl), "--output-directory", str(output_directory),
        "--inlet-point", format(inlet_x, ".12g"), "0", "0",
        "--inlet-normal", "1", "0", "0",
        "--outlet-point", format(outlet_x, ".12g"), "0", "0",
        "--outlet-normal", "1", "0", "0",
        "--inlet-keep", "positive", "--outlet-keep", "negative",
    ]
