"""Canonical JSON construction for generic STL multi-plane cut requests."""
from __future__ import annotations

import json
import math
from pathlib import Path
from typing import Mapping, Sequence


SCHEMA = "oneflow.generic-multi-plane-cut-request"
VERSION = 1


def build_multi_plane_cut_request(
    planes: Sequence[Mapping],
    region_assignments: Mapping[str, tuple[str, str]] | None = None,
    tolerance: float = 1.0e-8,
    *,
    generate_caps: bool = True,
) -> dict:
    """Build a validated request with boundary semantics nested in each plane.

    Boundary assignments are optional. When supplied, they must cover every
    plane exactly once and are serialized into each plane's boundary object.
    """
    if not math.isfinite(tolerance) or tolerance <= 0.0:
        raise ValueError("cut tolerance must be positive and finite")
    if not isinstance(generate_caps, bool):
        raise ValueError("generate_caps must be a boolean")

    normalized_planes = []
    names = set()
    for plane in planes:
        if not isinstance(plane, Mapping):
            raise ValueError("every cutting plane must be a mapping")
        name = plane.get("name")
        point = plane.get("point")
        normal = plane.get("normal")
        keep_positive = plane.get("keep_positive", True)
        if not isinstance(name, str) or not name.strip() or name in names:
            raise ValueError("cutting-plane names must be non-empty and unique")
        if not isinstance(point, (list, tuple)) or len(point) != 3:
            raise ValueError(f"cutting plane {name!r} requires a three-coordinate point")
        if not isinstance(normal, (list, tuple)) or len(normal) != 3:
            raise ValueError(f"cutting plane {name!r} requires a three-coordinate normal")
        if any(not isinstance(value, (int, float)) or not math.isfinite(value)
               for value in (*point, *normal)):
            raise ValueError(f"cutting plane {name!r} coordinates must be finite numbers")
        if sum(float(value) ** 2 for value in normal) <= 1.0e-30:
            raise ValueError(f"cutting plane {name!r} normal must be non-zero")
        if not isinstance(keep_positive, bool):
            raise ValueError(f"cutting plane {name!r} keep_positive must be boolean")
        names.add(name)
        normalized_planes.append({
            "name": name,
            "point": [float(value) for value in point],
            "normal": [float(value) for value in normal],
            "keep_positive": keep_positive,
        })

    if not normalized_planes:
        raise ValueError("multi-plane cut request requires at least one plane")
    if region_assignments is None:
        region_assignments = {}
    if not isinstance(region_assignments, Mapping):
        raise ValueError("region_assignments must be a mapping when provided")
    if region_assignments and set(region_assignments) != names:
        missing = sorted(names - set(region_assignments))
        unknown = sorted(set(region_assignments) - names)
        raise ValueError(
            f"region assignments must cover every plane exactly once; missing={missing}, unknown={unknown}"
        )
    if not region_assignments:
        return {
            "schema": SCHEMA, "version": VERSION, "planes": normalized_planes,
            "tolerance": float(tolerance), "generate_caps": generate_caps,
        }

    subregions = set()
    for plane in normalized_planes:
        plane_name = plane["name"]
        value = region_assignments[plane_name]
        if not isinstance(value, (list, tuple)) or len(value) != 2:
            raise ValueError(f"region assignment for {plane_name!r} must be (subregion, parent_region)")
        subregion, parent = value
        if not isinstance(subregion, str) or not subregion.strip():
            raise ValueError(f"region assignment for {plane_name!r} needs a subregion name")
        if not isinstance(parent, str) or not parent.strip():
            raise ValueError(f"region assignment for {plane_name!r} needs a parent region")
        if subregion in subregions:
            raise ValueError(f"duplicate cut subregion name: {subregion}")
        subregions.add(subregion)
        plane["boundary"] = {
            "subregion_name": subregion,
            "parent_region": parent,
        }

    return {
        "schema": SCHEMA,
        "version": VERSION,
        "planes": normalized_planes,
        "tolerance": float(tolerance),
        "generate_caps": generate_caps,
    }


def write_multi_plane_cut_request(
    path: Path,
    planes: Sequence[Mapping],
    region_assignments: Mapping[str, tuple[str, str]] | None = None,
    tolerance: float = 1.0e-8,
    *,
    generate_caps: bool = True,
) -> dict:
    """Write the canonical request document and return the exact document."""
    document = build_multi_plane_cut_request(
        planes, region_assignments, tolerance, generate_caps=generate_caps,
    )
    target = Path(path)
    target.parent.mkdir(parents=True, exist_ok=True)
    target.write_text(json.dumps(document, indent=2, sort_keys=True) + "\n", encoding="utf-8")
    return document
