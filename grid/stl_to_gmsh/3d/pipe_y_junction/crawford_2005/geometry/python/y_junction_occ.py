"""OpenCASCADE model for Crawford's equal-diameter 60-degree Y-junction.

Geometric port identity is stable (leg_1/leg_2/leg_3). Flow direction and
50D/70D extents are selected separately from the benchmark configuration.
"""
from __future__ import annotations

import json
import math
from pathlib import Path
from typing import Any

CASE_ROOT = Path(__file__).resolve().parents[2]
DEFAULT_BENCHMARK = CASE_ROOT / "automatic_tetrahedra" / "benchmark.json"
LEG_IDS = ("leg_1", "leg_2", "leg_3")
FLOW_CONFIGURATIONS = ("dividing", "combining")


def _geo_number(value: float) -> str:
    """Format OCC coordinates without negative zero or unstable long decimals."""
    value = float(value)
    return "0" if abs(value) < 1.0e-12 else f"{value:.12g}"


# The common junction core is the intersection of three full circular bores.
# Four diameters in each axial direction safely contain that bounded
# intersection; this is construction extent, not a physical pipe length.
OCC_JUNCTION_CORE_HALF_LENGTH_DIAMETERS = 4.0


def load_benchmark(path: Path | None = None) -> dict[str, Any]:
    """Load the case-owned benchmark document (the single source of geometry data)."""
    source = Path(path) if path is not None else DEFAULT_BENCHMARK
    data = json.loads(source.read_text(encoding="utf-8"))
    if data.get("schema") != "oneflow.pipe-y-junction-benchmark":
        raise ValueError(f"Unsupported Y-junction benchmark schema in {source}")
    return data


def build_junction_geometry_model(benchmark: dict[str, Any]) -> dict[str, Any]:
    """Resolve only the flow-independent physical Y-junction geometry."""
    geometry = benchmark.get("geometry", {})
    diameter = float(geometry.get("diameter_mm", 0.0))
    angle = float(geometry.get("included_angle_degrees", 0.0))
    if not math.isfinite(diameter) or diameter <= 0.0:
        raise ValueError("Y-junction diameter_mm must be positive and finite")
    if not math.isfinite(angle) or not 0.0 < angle < 180.0:
        raise ValueError("Y-junction included_angle_degrees must be between 0 and 180")
    if geometry.get("leg_diameters_equal") is not True:
        raise ValueError("This OCC model requires equal leg diameters")
    if geometry.get("symmetric_about_bisector") is not True:
        raise ValueError("This OCC model requires symmetric branch legs")
    if float(geometry.get("junction_corner_radius_mm", -1.0)) != 0.0:
        raise ValueError("Crawford Y-junction must retain sharp, zero-radius junction edges")
    if tuple(geometry.get("port_identities", ())) != LEG_IDS:
        raise ValueError("The benchmark geometric port identities must be leg_1, leg_2, leg_3")

    orientation = geometry.get("centerline_orientation", {})
    if orientation.get("reference_leg") != "leg_3" or orientation.get("reference_direction") != "+X":
        raise ValueError("The Crawford Y-junction orientation must use leg_3 as the +X reference")
    if orientation.get("branch_legs") != ["leg_1", "leg_2"]:
        raise ValueError("The Crawford Y-junction branch identities must be leg_1 and leg_2")
    if orientation.get("branch_direction_rule") != (
        "leg_1 and leg_2 extend into the -X half-plane at +included_angle_degrees/2 "
        "and -included_angle_degrees/2 from the -X direction"
    ):
        raise ValueError("The benchmark branch direction rule does not match this OCC model")
    if orientation.get("angle_definition") != "included angle between the leg_1 and leg_2 centerlines":
        raise ValueError("The benchmark must define the included angle between leg_1 and leg_2")
    if orientation.get("geometry_plane") != "XY" or orientation.get("symmetry_plane") != "XZ":
        raise ValueError("The Y-junction centerlines must lie in XY and mirror across XZ")

    half_angle = math.radians(angle * 0.5)
    directions = {
        "leg_1": (-math.cos(half_angle), math.sin(half_angle), 0.0),
        "leg_2": (-math.cos(half_angle), -math.sin(half_angle), 0.0),
        "leg_3": (1.0, 0.0, 0.0),
    }
    return {
        "benchmark_id": benchmark.get("benchmark_id"),
        "units": "mm",
        "diameter_mm": diameter,
        "radius_mm": diameter * 0.5,
        "included_angle_degrees": angle,
        "geometry_plane": orientation["geometry_plane"],
        "symmetry_plane": orientation["symmetry_plane"],
        "junction_corner_radius_mm": 0.0,
        "junction_core_half_length_mm": diameter * OCC_JUNCTION_CORE_HALF_LENGTH_DIAMETERS,
        "junction_core_policy": "common intersection of the three full circular bores; construction-only core, with sharp cylindrical intersection edges",
        "legs": {leg_id: {"direction": directions[leg_id]} for leg_id in LEG_IDS},
    }


def build_flow_domain_model(
    benchmark: dict[str, Any],
    flow_configuration: str,
    junction_geometry: dict[str, Any] | None = None,
) -> dict[str, Any]:
    """Resolve benchmark CFD extents and boundary roles for one flow case."""
    if flow_configuration not in FLOW_CONFIGURATIONS:
        raise ValueError(f"Unsupported Y-junction flow configuration: {flow_configuration}")
    junction = junction_geometry or build_junction_geometry_model(benchmark)
    length_data = benchmark.get("geometry", {}).get("computational_leg_lengths", {})
    if length_data.get("status") != "source_documented_cfd_domain_lengths":
        raise ValueError("CFD leg lengths are not documented in the benchmark")
    mapping = length_data.get("configuration_mapping", {}).get(flow_configuration)
    if not isinstance(mapping, dict) or set(mapping) != set(LEG_IDS):
        raise ValueError(f"Invalid {flow_configuration} leg-length mapping")
    if set(mapping.values()) != {"upstream", "downstream"}:
        raise ValueError(f"{flow_configuration} must map every leg to upstream/downstream")
    upstream_diameters = float(length_data.get("upstream_legs", 0.0))
    downstream_diameters = float(length_data.get("downstream_legs", 0.0))
    if (not math.isfinite(upstream_diameters) or not math.isfinite(downstream_diameters)
            or min(upstream_diameters, downstream_diameters) <= 0.0):
        raise ValueError("Upstream and downstream CFD lengths must be positive and finite")

    legs = {}
    for leg_id in LEG_IDS:
        role = mapping[leg_id]
        length_diameters = upstream_diameters if role == "upstream" else downstream_diameters
        length_mm = float(junction["diameter_mm"]) * length_diameters
        direction = junction["legs"][leg_id]["direction"]
        legs[leg_id] = {
            "direction": direction,
            "flow_domain_role": role,
            "length_diameters": length_diameters,
            "length_mm": length_mm,
            "endpoint_mm": tuple(component * length_mm for component in direction),
        }

    return {
        "benchmark_id": benchmark.get("benchmark_id"),
        "flow_configuration": flow_configuration,
        "units": junction["units"],
        "domain_length_policy": benchmark.get("geometry", {}).get("domain_length_policy", {}),
        "length_source": length_data.get("source"),
        "upstream_length_diameters": upstream_diameters,
        "downstream_length_diameters": downstream_diameters,
        "legs": legs,
    }



def build_flow_boundary_mapping(
    benchmark: dict[str, Any],
    flow_configuration: str,
    flow_domain: dict[str, Any] | None = None,
) -> dict[str, Any]:
    """Map stable geometric port identities to physical CFD boundary roles."""
    if flow_configuration not in FLOW_CONFIGURATIONS:
        raise ValueError(f"Unsupported Y-junction flow configuration: {flow_configuration}")
    domain = flow_domain or build_flow_domain_model(benchmark, flow_configuration)
    if domain.get("flow_configuration") != flow_configuration:
        raise ValueError("Boundary mapping and flow-domain configuration must match")
    mapping = benchmark.get("flow_configurations", {}).get(flow_configuration, {}).get("oneflow_roles")
    if not isinstance(mapping, dict):
        raise ValueError(f"Missing OneFLOW boundary roles for {flow_configuration}")
    if flow_configuration == "dividing":
        expected = {"inlet": "leg_3", "outlet_1": "leg_1", "outlet_2": "leg_2"}
        if mapping != expected:
            raise ValueError("Dividing flow must have leg_3 as inlet and legs 1/2 as outlets")
        roles = {"leg_3": "inflow", "leg_1": "outflow", "leg_2": "outflow"}
    else:
        expected = {"inlet": ["leg_1", "leg_2"], "outlet": "leg_3"}
        if mapping != expected:
            raise ValueError("Combining flow must have legs 1/2 as inlets and leg_3 as outlet")
        roles = {"leg_1": "inflow", "leg_2": "inflow", "leg_3": "outflow"}
    if set(roles) != set(domain.get("legs", {})):
        raise ValueError("Every geometric port must have exactly one CFD boundary role")
    if sum(role == "inflow" for role in roles.values()) != 1 and flow_configuration == "dividing":
        raise ValueError("Dividing flow requires exactly one inlet and two outlets")
    if sum(role == "outflow" for role in roles.values()) != 1 and flow_configuration == "combining":
        raise ValueError("Combining flow requires exactly one outlet and two inlets")
    if sorted(roles.values()).count("inflow") + sorted(roles.values()).count("outflow") != 3:
        raise ValueError("Every port must map to inflow or outflow exactly once")
    return {
        "flow_configuration": flow_configuration,
        "port_boundary_roles": roles,
        "inflow_ports": [port for port in LEG_IDS if roles[port] == "inflow"],
        "outflow_ports": [port for port in LEG_IDS if roles[port] == "outflow"],
    }

def build_geo_text(
    benchmark: dict[str, Any],
    flow_configuration: str,
    mesh_size_mm: float,
) -> str:
    """Return a Gmsh GEO script that builds and meshes one connected fluid volume."""
    if not math.isfinite(mesh_size_mm) or mesh_size_mm <= 0.0:
        raise ValueError("mesh_size_mm must be positive and finite")
    junction = build_junction_geometry_model(benchmark)
    domain = build_flow_domain_model(benchmark, flow_configuration, junction)
    boundary_mapping = build_flow_boundary_mapping(benchmark, flow_configuration, domain)
    radius = junction["radius_mm"]
    epsilon = max(junction["diameter_mm"] * 1.0e-7, 1.0e-7)
    lines = [
        'SetFactory("OpenCASCADE");',
        "Geometry.OCCBooleanPreserveNumbering = 0;",
        "Mesh.MshFileVersion = 4.1;",
        f"Mesh.MeshSizeMin = {mesh_size_mm * 0.5:.12g};",
        f"Mesh.MeshSizeMax = {mesh_size_mm:.12g};",
        "Mesh.MeshSizeFromCurvature = 0;",
        "Mesh.MeshSizeExtendFromBoundary = 1;",
        "Mesh.Algorithm = 6;",
        "Mesh.Algorithm3D = 10;",
        "Mesh.Optimize = 1;",
        "// Crawford (2005) equal-diameter, sharp-corner 60-degree Y-junction.",
        "// All dimensions are millimetres; leg identities are independent of flow roles.",
    ]
    lines.append("// Three port cylinders terminate at the benchmark-defined CFD end planes.")
    for tag, leg_id in enumerate(LEG_IDS, 1):
        leg = domain["legs"][leg_id]
        direction = leg["direction"]
        dx, dy, dz = (component * leg["length_mm"] for component in direction)
        lines.append(
            f"Cylinder({tag}) = {{0, 0, 0, {_geo_number(dx)}, {_geo_number(dy)}, {_geo_number(dz)}, {_geo_number(radius)}}};"
        )
    core_half = junction["junction_core_half_length_mm"]
    lines.append(
        "// Build the sharp central junction from the common intersection of three full bores."
    )
    for tag, leg_id in enumerate(LEG_IDS, 4):
        direction = junction["legs"][leg_id]["direction"]
        start = tuple(-component * core_half for component in direction)
        axis = tuple(2.0 * component * core_half for component in direction)
        sx, sy, sz = start
        dx, dy, dz = axis
        lines.append(
            f"Cylinder({tag}) = {{{_geo_number(sx)}, {_geo_number(sy)}, {_geo_number(sz)}, "
            f"{_geo_number(dx)}, {_geo_number(dy)}, {_geo_number(dz)}, {_geo_number(radius)}}};"
        )
    lines.extend([
        "core_12[] = BooleanIntersection{ Volume{4}; Delete; }{ Volume{5}; Delete; };",
        "core[] = BooleanIntersection{ Volume{core_12[]}; Delete; }{ Volume{6}; Delete; };",
        "If (#core[] != 1)",
        '  Error("Crawford Y-junction common-bore intersection must produce exactly one core volume.");',
        "EndIf",
        "fluid[] = BooleanUnion{ Volume{1,2,3}; Delete; }{ Volume{core[]}; Delete; };",
        "If (#fluid[] != 1)",
        '  Error("Crawford Y-junction OCC union must produce exactly one fluid volume.");',
        "EndIf",
        "surfaces[] = Boundary{ Volume{fluid[]}; };",
        f"eps = {epsilon:.12g};",
    ])
    for leg_id in LEG_IDS:
        x, y, z = domain["legs"][leg_id]["endpoint_mm"]
        lines.append(
            f"{leg_id}[] = Surface In BoundingBox"
            f"{{{x-radius-epsilon:.12g}, {y-radius-epsilon:.12g}, {z-radius-epsilon:.12g}, "
            f"{x+radius+epsilon:.12g}, {y+radius+epsilon:.12g}, {z+radius+epsilon:.12g}}};"
        )
        lines.extend([
            f"If (#{leg_id}[] != 1)",
            f'  Error("Y-junction port {leg_id} must resolve to exactly one end-cap surface.");',
            "EndIf",
        ])
    lines.extend(["wall[] = surfaces[];", "inflow[] = {};", "outflow[] = {};"])
    for leg_id in LEG_IDS:
        lines.append(f"wall[] -= {leg_id}[];")
        role = "inflow" if boundary_mapping["port_boundary_roles"][leg_id] == "inflow" else "outflow"
        lines.append(f"{role}[] += {leg_id}[];")
    lines.extend([
        'Physical Surface("wall", 1) = {wall[]};',
        'Physical Surface("inflow", 2) = {inflow[]};',
        'Physical Surface("outflow", 3) = {outflow[]};',
        'Physical Volume("fluid_domain", 1) = {fluid[]};',
    ])
    return "\n".join(lines) + "\n"
