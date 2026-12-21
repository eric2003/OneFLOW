"""Reusable, format-neutral contract for parameterized 3-D pipe geometries."""
from __future__ import annotations

import math
from collections.abc import Mapping
from typing import Any

SCHEMA = "oneflow.pipe-geometry"
GEOMETRY_ROUTES = {
    "occ_native",
    "occ_to_stl",
    "manual_stl",
    "generic_planar_cut",
}
SURFACE_OPERATIONS = {"generic_planar_cut", "planar_cut"}
ROUTES = GEOMETRY_ROUTES
STAGES = ("geometry", "surface", "gmsh", "cgns", "oneflow", "cfd_smoke")
CENTERLINES = {"straight", "planar_circular_arcs", "polyline", "parametric"}
CROSS_SECTIONS = {"circular", "rectangular"}


class PipeGeometryContractError(ValueError):
    """A pipe geometry definition violates the shared contract."""


def _need(ok: bool, message: str) -> None:
    if not ok:
        raise PipeGeometryContractError(message)


def _number(value: Any, name: str, positive: bool = False) -> float:
    _need(
        isinstance(value, (int, float)) and not isinstance(value, bool)
        and math.isfinite(value),
        f"{name} must be a finite number",
    )
    result = float(value)
    if positive:
        _need(result > 0, f"{name} must be positive")
    return result


def _vector(value: Any, name: str, *, nonzero: bool = False) -> tuple[float, float, float]:
    _need(
        isinstance(value, (list, tuple)) and len(value) == 3,
        f"{name} must contain three coordinates",
    )
    values = tuple(_number(v, f"{name}[{i}]") for i, v in enumerate(value))
    if nonzero:
        _need(math.sqrt(sum(v * v for v in values)) > 1e-14,
              f"{name} must be non-zero")
    return values


def _validate_centerline(centerline: Mapping[str, Any]) -> float | None:
    """Validate a centerline and return its physical arc length when defined."""
    kind = centerline.get("kind")
    _need(kind in CENTERLINES, f"unsupported centerline kind: {kind!r}")
    params = centerline.get("parameters")
    _need(isinstance(params, Mapping), "centerline.parameters must be an object")

    if kind == "straight":
        length = _number(params.get("length"), "centerline.length", positive=True)
        _vector(params.get("direction"), "centerline.direction", nonzero=True)
        return length

    if kind == "planar_circular_arcs":
        radius = _number(params.get("centerline_radius"),
                         "centerline.centerline_radius", positive=True)
        angles = params.get("arc_angles_degrees")
        _need(isinstance(angles, list) and len(angles) >= 1,
              "centerline.arc_angles_degrees must contain at least one angle")
        total_angle = 0.0
        for i, angle in enumerate(angles):
            value = _number(angle, f"centerline.arc_angles_degrees[{i}]")
            _need(abs(value) > 1e-12,
                  f"centerline.arc_angles_degrees[{i}] must be non-zero")
            total_angle += abs(math.radians(value))
        inlet = _number(params.get("inlet_length"), "centerline.inlet_length")
        outlet = _number(params.get("outlet_length"), "centerline.outlet_length")
        _need(inlet >= 0, "centerline.inlet_length must be non-negative")
        _need(outlet >= 0, "centerline.outlet_length must be non-negative")
        return inlet + radius * total_angle + outlet

    if kind == "polyline":
        points = params.get("points")
        _need(isinstance(points, list) and len(points) >= 2,
              "centerline.points must contain at least two points")
        coordinates = [_vector(point, f"centerline.points[{i}]")
                       for i, point in enumerate(points)]
        lengths = [
            math.dist(coordinates[i], coordinates[i + 1])
            for i in range(len(coordinates) - 1)
        ]
        _need(all(length > 1e-14 for length in lengths),
              "polyline consecutive points must be distinct")
        return sum(lengths)

    # Parametric curves may have a length supplied by their future adapter.
    return None


def _validate_profile_stations(pairs: Any, name: str, dimensions: int,
                               centerline_length: float | None) -> None:
    _need(isinstance(pairs, list) and len(pairs) >= 2,
          f"{name} needs at least two station entries")
    stations = []
    for i, pair in enumerate(pairs):
        _need(isinstance(pair, (list, tuple)) and len(pair) == dimensions + 1,
              f"{name}[{i}] must contain station and {dimensions} dimensions")
        station = _number(pair[0], f"{name}[{i}][0]")
        for j in range(dimensions):
            _number(pair[j + 1], f"{name}[{i}][{j + 1}]", positive=True)
        _need(not stations or station > stations[-1],
              "profile stations must be strictly increasing")
        stations.append(station)
    if centerline_length is not None:
        _need(
            math.isclose(stations[0], 0.0, abs_tol=1e-9)
            and math.isclose(stations[-1], centerline_length, abs_tol=1e-9),
            "profile stations must span the full centerline arc length",
        )


def _validate_cross_section(section: Mapping[str, Any],
                            centerline_length: float | None) -> None:
    kind = section.get("kind")
    _need(kind in CROSS_SECTIONS,
          f"unsupported cross-section kind: {kind!r}")
    params = section.get("parameters")
    _need(isinstance(params, Mapping), "cross_section.parameters must be an object")
    profile = params.get("profile", "constant")

    if kind == "circular":
        if profile == "constant":
            _number(params.get("radius"), "cross_section.radius", positive=True)
        elif profile == "piecewise_linear":
            # Retained for existing v1 definitions while new profiles use the
            # dimension-oriented representation below.
            pairs = params.get("station_radius_pairs")
            _validate_profile_stations(
                pairs, "station_radius_pairs", 1, centerline_length
            )
        else:
            raise PipeGeometryContractError(
                f"unsupported circular cross-section profile: {profile!r}"
            )
        return

    if profile == "constant":
        _number(params.get("width"), "cross_section.width", positive=True)
        _number(params.get("height"), "cross_section.height", positive=True)
    elif profile == "piecewise_linear":
        _validate_profile_stations(
            params.get("station_width_height_pairs"),
            "station_width_height_pairs", 2, centerline_length,
        )
    else:
        raise PipeGeometryContractError(
            f"unsupported rectangular cross-section profile: {profile!r}"
        )


def validate_pipe_geometry_definition(definition: Mapping[str, Any]) -> dict[str, Any]:
    """Validate a shared pipe definition without constructing or mutating geometry."""
    _need(isinstance(definition, Mapping), "definition must be an object")
    _need(definition.get("schema") == SCHEMA, f"schema must be {SCHEMA!r}")
    _need(definition.get("version") == 1, "unsupported pipe geometry version")
    gid = definition.get("id")
    _need(
        isinstance(gid, str) and gid
        and all(c.isalnum() or c in "_-" for c in gid),
        "id must be a non-empty stable identifier",
    )
    _need(
        isinstance(definition.get("title"), str) and definition["title"].strip(),
        "title must be a non-empty string",
    )
    _need(definition.get("dimension") == 3, "pipe geometry dimension must be 3")
    _need(
        isinstance(definition.get("units"), str) and definition["units"].strip(),
        "units must be explicit",
    )

    geometry = definition.get("geometry")
    _need(isinstance(geometry, Mapping), "geometry must be an object")
    centerline = geometry.get("centerline")
    _need(isinstance(centerline, Mapping), "geometry.centerline must be an object")
    centerline_length = _validate_centerline(centerline)

    section = geometry.get("cross_section")
    _need(isinstance(section, Mapping), "geometry.cross_section must be an object")
    _validate_cross_section(section, centerline_length)

    ports = definition.get("ports")
    _need(isinstance(ports, list), "ports must be a list")
    roles = set()
    for i, port in enumerate(ports):
        _need(isinstance(port, Mapping), f"ports[{i}] must be an object")
        role = port.get("role")
        _need(isinstance(role, str) and role, f"ports[{i}].role is required")
        _need(role not in roles, f"duplicate port role: {role}")
        roles.add(role)
        _vector(port.get("point"), f"ports[{i}].point")
        _vector(port.get("normal"), f"ports[{i}].normal", nonzero=True)
    _need({"inlet", "outlet"}.issubset(roles),
          "ports must define both inlet and outlet roles")

    boundaries = definition.get("boundaries")
    _need(isinstance(boundaries, Mapping), "boundaries must be an object")
    for name in ("wall", "inflow", "outflow"):
        _need(isinstance(boundaries.get(name), str) and boundaries[name].strip(),
              f"boundaries.{name} must be a non-empty region name")

    routes = definition.get("routes")
    _need(isinstance(routes, list) and routes, "routes must be a non-empty list")
    _need(len(routes) == len(set(routes)), "routes must not contain duplicates")
    unknown_routes = set(routes) - GEOMETRY_ROUTES
    _need(not unknown_routes,
          f"unknown geometry route identifiers: {sorted(unknown_routes)}")

    operations = definition.get("surface_operations", [])
    _need(isinstance(operations, list), "surface_operations must be a list")
    _need(len(operations) == len(set(operations)),
          "surface_operations must not contain duplicates")
    unknown_operations = set(operations) - SURFACE_OPERATIONS
    _need(not unknown_operations,
          f"unknown surface operation identifiers: {sorted(unknown_operations)}")

    stages = definition.get("stages")
    _need(isinstance(stages, list) and tuple(stages) == STAGES,
          f"stages must follow the shared order: {', '.join(STAGES)}")
    return dict(definition)


__all__ = [
    "PipeGeometryContractError", "validate_pipe_geometry_definition",
    "GEOMETRY_ROUTES", "SURFACE_OPERATIONS", "ROUTES", "STAGES",
]
