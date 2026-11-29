"""Reusable, format-neutral contract for parameterized 3-D pipe geometries."""
from __future__ import annotations
import math
from collections.abc import Mapping
from typing import Any

SCHEMA = "oneflow.pipe-geometry"
ROUTES = {"occ_native", "occ_to_stl", "manual_stl", "generic_circular_cut"}
STAGES = ("geometry", "surface", "gmsh", "cgns", "oneflow", "cfd_smoke")
CENTERLINES = {"straight", "planar_circular_arcs", "polyline", "parametric"}


class PipeGeometryContractError(ValueError):
    """A pipe geometry definition violates the shared contract."""


def _need(ok: bool, message: str) -> None:
    if not ok:
        raise PipeGeometryContractError(message)


def _number(value: Any, name: str, positive: bool = False) -> float:
    _need(isinstance(value, (int, float)) and not isinstance(value, bool)
          and math.isfinite(value), f"{name} must be a finite number")
    result = float(value)
    if positive:
        _need(result > 0, f"{name} must be positive")
    return result


def _vector(value: Any, name: str) -> None:
    _need(isinstance(value, (list, tuple)) and len(value) == 3,
          f"{name} must contain three coordinates")
    values = [_number(v, f"{name}[{i}]") for i, v in enumerate(value)]
    _need(math.sqrt(sum(v*v for v in values)) > 1e-14, f"{name} must be non-zero")


def validate_pipe_geometry_definition(definition: Mapping[str, Any]) -> dict[str, Any]:
    """Validate common metadata; geometry-specific values remain declarative."""
    _need(isinstance(definition, Mapping), "definition must be an object")
    _need(definition.get("schema") == SCHEMA, f"schema must be {SCHEMA!r}")
    _need(definition.get("version") == 1, "unsupported pipe geometry version")
    gid = definition.get("id")
    _need(isinstance(gid, str) and gid and all(c.isalnum() or c in "_-" for c in gid),
          "id must be a non-empty stable identifier")
    _need(isinstance(definition.get("title"), str) and definition["title"].strip(),
          "title must be a non-empty string")
    _need(definition.get("dimension") == 3, "pipe geometry dimension must be 3")
    _need(isinstance(definition.get("units"), str) and definition["units"].strip(),
          "units must be explicit")

    geometry = definition.get("geometry")
    _need(isinstance(geometry, Mapping), "geometry must be an object")
    centerline = geometry.get("centerline")
    _need(isinstance(centerline, Mapping), "geometry.centerline must be an object")
    _need(centerline.get("kind") in CENTERLINES,
          f"unsupported centerline kind: {centerline.get('kind')!r}")
    _need(isinstance(centerline.get("parameters", {}), Mapping),
          "centerline.parameters must be an object")

    section = geometry.get("cross_section")
    _need(isinstance(section, Mapping), "geometry.cross_section must be an object")
    _need(section.get("kind") == "circular", "version 1 requires a circular cross-section")
    params = section.get("parameters")
    _need(isinstance(params, Mapping), "cross_section.parameters must be an object")
    profile = params.get("profile", "constant")
    if profile == "constant":
        _number(params.get("radius"), "cross_section.radius", positive=True)
    elif profile == "piecewise_linear":
        pairs = params.get("station_radius_pairs")
        _need(isinstance(pairs, list) and len(pairs) >= 2,
              "piecewise_linear profile needs at least two station_radius_pairs")
        previous = -math.inf
        for i, pair in enumerate(pairs):
            _need(isinstance(pair, (list, tuple)) and len(pair) == 2,
                  f"station_radius_pairs[{i}] must be [station, radius]")
            station = _number(pair[0], f"station_radius_pairs[{i}][0]")
            _number(pair[1], f"station_radius_pairs[{i}][1]", positive=True)
            _need(station > previous, "profile stations must be strictly increasing")
            previous = station
    else:
        raise PipeGeometryContractError(f"unsupported circular cross-section profile: {profile!r}")

    ports = definition.get("ports")
    _need(isinstance(ports, list) and len(ports) >= 2,
          "ports must contain at least inlet and outlet")
    roles = set()
    for i, port in enumerate(ports):
        _need(isinstance(port, Mapping), f"ports[{i}] must be an object")
        role = port.get("role")
        _need(isinstance(role, str) and role, f"ports[{i}].role is required")
        _need(role not in roles, f"duplicate port role: {role}")
        roles.add(role)
        _vector(port.get("point"), f"ports[{i}].point")
        _vector(port.get("normal"), f"ports[{i}].normal")
    _need({"inlet", "outlet"}.issubset(roles), "ports must define both inlet and outlet roles")

    boundaries = definition.get("boundaries")
    _need(isinstance(boundaries, Mapping), "boundaries must be an object")
    for name in ("wall", "inflow", "outflow"):
        _need(isinstance(boundaries.get(name), str) and boundaries[name].strip(),
              f"boundaries.{name} must be a non-empty region name")
    routes = definition.get("routes")
    _need(isinstance(routes, list) and routes, "routes must be a non-empty list")
    _need(len(routes) == len(set(routes)), "routes must not contain duplicates")
    unknown = set(routes) - ROUTES
    _need(not unknown, f"unknown route identifiers: {sorted(unknown)}")
    _need(isinstance(definition.get("stages"), list)
          and tuple(definition["stages"]) == STAGES,
          f"stages must follow the shared order: {', '.join(STAGES)}")
    return dict(definition)


__all__ = ["PipeGeometryContractError", "validate_pipe_geometry_definition", "ROUTES", "STAGES"]
