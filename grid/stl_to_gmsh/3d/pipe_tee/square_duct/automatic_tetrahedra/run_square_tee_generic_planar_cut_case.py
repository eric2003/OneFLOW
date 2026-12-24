#!/usr/bin/env python3
"""Run the blind-input Generic Planar Cut route for the square-duct T-junction."""
from __future__ import annotations
import argparse, json, math, shutil, subprocess, sys, time
from pathlib import Path
sys.dont_write_bytecode = True
ROOT = Path(__file__).resolve().parents[6]
if str(ROOT) not in sys.path: sys.path.insert(0, str(ROOT))
from grid.stl_to_gmsh.converter import inspect_msh4
from grid.stl_to_gmsh.generate_volume_mesh import generate as generate_volume_mesh
from grid.stl_import.cut_request import write_multi_plane_cut_request
from grid.stl_import.reader import read_stl
from grid.stl_to_gmsh.pipe_tee_square_occ import OPERATING_MODES, expected_physical_groups, physical_port_names, export_surface, geo_text, validate_square_tee_msh_geometry

DEFAULT_MESH_SIZE = 0.75


def _edge_length_statistics(values: list[float]) -> dict:
    ordered = sorted(values)
    if not ordered:
        return {"count": 0, "minimum": None, "q10": None, "median": None,
                "q90": None, "maximum": None}

    def quantile(fraction: float) -> float:
        position = (len(ordered) - 1) * fraction
        lower, upper = int(math.floor(position)), int(math.ceil(position))
        weight = position - lower
        return ordered[lower] * (1.0 - weight) + ordered[upper] * weight

    return {
        "count": len(ordered), "minimum": ordered[0],
        "q10": quantile(0.10), "median": quantile(0.50),
        "q90": quantile(0.90), "maximum": ordered[-1],
    }


def derive_cut_tolerance(triangles: list, planes: list[dict]) -> dict:
    """Derive an admissible STL tolerance from coordinate precision and local mesh scales."""
    if not triangles:
        raise ValueError("Cannot derive a cut tolerance from an empty source STL")
    coordinates = [point for triangle in triangles for point in triangle]
    bounds = [
        (min(point[axis] for point in coordinates),
         max(point[axis] for point in coordinates))
        for axis in range(3)
    ]
    spans = [upper - lower for lower, upper in bounds]
    diagonal = math.sqrt(sum(span * span for span in spans))
    magnitude = max(abs(value) for point in coordinates for value in point)

    unique_edges = {}
    local_edges = {plane["name"]: {} for plane in planes}
    local_altitudes = {plane["name"]: [] for plane in planes}
    for triangle in triangles:
        triangle_edges = []
        for index in range(3):
            first, second = triangle[index], triangle[(index + 1) % 3]
            key = tuple(sorted((tuple(first), tuple(second))))
            length = math.dist(first, second)
            if length <= 0.0 or not math.isfinite(length):
                raise ValueError("Source STL contains a zero-length or non-finite edge")
            unique_edges[key] = length
            triangle_edges.append((key, length))
        longest = max(length for _key, length in triangle_edges)
        a, b, c = triangle
        ab = tuple(b[i] - a[i] for i in range(3))
        ac = tuple(c[i] - a[i] for i in range(3))
        cross = (
            ab[1] * ac[2] - ab[2] * ac[1],
            ab[2] * ac[0] - ab[0] * ac[2],
            ab[0] * ac[1] - ab[1] * ac[0],
        )
        twice_area = math.sqrt(sum(value * value for value in cross))
        altitude = twice_area / longest
        if altitude <= 0.0 or not math.isfinite(altitude):
            raise ValueError("Source STL contains a degenerate triangle")
        for plane in planes:
            normal, origin = plane["normal"], plane["point"]
            distances = [
                abs(sum((point[axis] - origin[axis]) * normal[axis] for axis in range(3)))
                for point in triangle
            ]
            if min(distances) <= longest:
                target = local_edges[plane["name"]]
                for key, length in triangle_edges:
                    target[key] = length
                local_altitudes[plane["name"]].append(altitude)

    edge_stats = _edge_length_statistics(list(unique_edges.values()))
    if edge_stats["count"] == 0:
        raise ValueError("Source STL contains no measurable edges")
    local_stats = {
        name: _edge_length_statistics(list(values.values()))
        for name, values in local_edges.items()
    }
    altitude_stats = {
        name: _edge_length_statistics(values)
        for name, values in local_altitudes.items()
    }

    # The source is emitted as binary STL, whose vertex coordinates are float32.
    # Half an ULP bounds representation error; an arithmetic bound is added
    # using the global coordinate and bounding-box scales.
    float32_ulp = (
        math.ldexp(1.0, math.frexp(magnitude)[1] - 24)
        if magnitude > 0.0 else 0.0
    )
    representation_error = 0.5 * float32_ulp
    arithmetic_error = 8.0 * math.ulp(max(diagonal, magnitude, 1.0))
    effective = max(representation_error, arithmetic_error)
    protected_scales = [edge_stats["minimum"]]
    protected_scales.extend(
        item["minimum"] for item in local_stats.values()
        if item["minimum"] is not None
    )
    protected_scales.extend(
        item["minimum"] for item in altitude_stats.values()
        if item["minimum"] is not None
    )
    protected_minimum = min(protected_scales)
    if effective >= 0.5 * protected_minimum:
        raise ValueError(
            "Source STL coordinate precision cannot be reconciled with its "
            "smallest protected edge/altitude: derived tolerance "
            f"{effective:.9g} m, minimum feature {protected_minimum:.9g} m"
        )
    return {
        "coordinate_precision": "binary_stl_float32",
        "bounding_box": {
            "xmin": bounds[0][0], "xmax": bounds[0][1],
            "ymin": bounds[1][0], "ymax": bounds[1][1],
            "zmin": bounds[2][0], "zmax": bounds[2][1],
        },
        "bounding_box_diagonal": diagonal,
        "maximum_coordinate_magnitude": magnitude,
        "source_edge_lengths": edge_stats,
        "near_plane_edge_lengths": local_stats,
        "near_plane_triangle_altitudes": altitude_stats,
        "float32_coordinate_ulp": float32_ulp,
        "representation_error_bound": representation_error,
        "arithmetic_error_bound": arithmetic_error,
        "protected_minimum_feature": protected_minimum,
        "effective_tolerance": effective,
    }

def build_cut_planes(operating_mode: str) -> list[dict]:
    """Describe exact terminal planes without consulting source metadata."""
    if operating_mode not in OPERATING_MODES:
        raise ValueError(f"Unsupported T-junction operating mode: {operating_mode}")
    ports = (
        ("main_left", (-2.0, 0.0, 0.0), (1.0, 0.0, 0.0), True),
        ("main_right", (2.0, 0.0, 0.0), (1.0, 0.0, 0.0), False),
        ("branch", (0.0, 0.0, 2.5), (0.0, 0.0, 1.0), False),
    )
    return [{
        "name": name, "point": list(point), "normal": list(normal),
        "keep_positive": keep_positive,
    } for name, point, normal, keep_positive in ports]

def build_cut_request(operating_mode: str, tolerance: float) -> dict:
    """Build the canonical request without mixing plane geometry and region roles."""
    if operating_mode not in OPERATING_MODES:
        raise ValueError(f"Unsupported T-junction operating mode: {operating_mode}")
    mapping = OPERATING_MODES[operating_mode]
    from grid.stl_import.cut_request import build_multi_plane_cut_request
    return build_multi_plane_cut_request(
        build_cut_planes(operating_mode),
        {name: (mapping[name][1], mapping[name][0]) for name in ("main_left", "main_right", "branch")},
        tolerance,
    )

def validate_source_cap_reuse(
    cut_report: dict,
    planes: list[dict],
) -> None:
    """Validate cap reuse from each plane's canonical nested boundary record."""
    boundaries_by_plane = {
        plane["name"]: plane.get("boundary") for plane in planes
    }
    plane_names = {plane["name"] for plane in planes}
    if (
        set(boundaries_by_plane) != plane_names
        or any(not isinstance(boundary, dict) for boundary in boundaries_by_plane.values())
    ):
        raise RuntimeError(
            "Every geometric plane must contain exactly one nested boundary assignment"
        )
    caps = cut_report.get("caps", {})
    for plane in planes:
        boundary = boundaries_by_plane[plane["name"]]
        subregion_name = boundary.get("subregion_name")
        if not isinstance(subregion_name, str) or not subregion_name:
            raise RuntimeError(
                f"Cut plane {plane['name']} has no valid boundary subregion name"
            )
        cap = caps.get(subregion_name, {})
        if not cap.get("reused_from_source") or cap.get("generated") or cap.get("omitted"):
            raise RuntimeError(f"Unexpected source-cap reuse result for {plane['name']}: {cap}")

def _run(command: list[str], label: str, cwd: Path, timeout: float = 600.0) -> dict:
    try:
        result = subprocess.run(command, cwd=cwd, check=True, capture_output=True,
                                text=True, timeout=timeout)
    except subprocess.TimeoutExpired as error:
        detail = error.stderr or error.stdout or "no process output"
        raise RuntimeError(f"{label} timed out after {timeout:g} s: {str(detail)[-6000:]}") from error
    except subprocess.CalledProcessError as error:
        detail = error.stderr or error.stdout or str(error)
        raise RuntimeError(f"{label} failed: {str(detail)[-6000:]}") from error
    return {"command": command, "stdout_tail": result.stdout[-6000:],
            "stderr_tail": result.stderr[-6000:]}

def _validate_mesh(mesh: Path, operating_mode: str) -> dict:
    if not mesh.is_file():
        raise RuntimeError(f"Generic Planar Cut did not produce the expected mesh: {mesh}")
    summary = inspect_msh4(mesh)
    actual = {(item["dimension"], item["name"]) for item in summary["physical_groups"]}
    expected_groups = expected_physical_groups(operating_mode)
    if actual != expected_groups:
        raise RuntimeError(f"Generic Planar Cut Physical Groups {sorted(actual)} do not match {sorted(expected_groups)}")
    counts = {(item["dimension"], item["name"]): item.get("element_count", 0)
              for item in summary["physical_groups"]}
    empty = sorted(f"{dim}:{name}" for dim, name in expected_groups if counts.get((dim, name), 0) <= 0)
    if empty:
        raise RuntimeError(f"Generic Planar Cut has empty Physical Groups: {empty}")
    if summary["tetrahedron_elements"] <= 0 or summary["triangle_elements"] <= 0:
        raise RuntimeError("Generic Planar Cut must contain TETRA_4 volume and TRI_3 boundary elements")
    return summary

def run_case(case_directory: Path, gmsh: str, mesh_size: float = DEFAULT_MESH_SIZE,
             operating_mode: str = "main_left_branch_inlets") -> Path:
    if operating_mode not in OPERATING_MODES:
        raise ValueError(f"Unsupported T-junction operating mode: {operating_mode}")
    if not math.isfinite(mesh_size) or mesh_size <= 0.0:
        raise ValueError("mesh_size must be positive and finite")
    root = Path(case_directory).expanduser().resolve()
    if root == ROOT or ROOT in root.parents:
        raise ValueError("Generated T-junction assets must stay outside the OneFLOW source tree.")
    events_directory = root / "events"
    events_directory.mkdir(parents=True, exist_ok=True)
    executable = shutil.which(gmsh) or gmsh
    inputs, results = root / "input", root / "results"
    inputs.mkdir(parents=True, exist_ok=True)
    results.mkdir(parents=True, exist_ok=True)
    source_geo = inputs / "generic_planar_cut_source.geo"
    source_msh = inputs / "generic_planar_cut_source.msh"
    source_stl = inputs / "generic_planar_cut_source.stl"
    planes_file = inputs / "generic_planar_cut_planes.json"
    cut_directory = inputs / "generic_planar_cut"
    mesh = results / "square_tee.msh"
    route_report_path = results / "square_tee.route-report.json"
    for stale in (source_msh, source_stl, mesh, mesh.with_suffix(".report.json"),
                  mesh.with_suffix(".geometry-validation.json"), route_report_path):
        stale.unlink(missing_ok=True)
    if cut_directory.exists(): shutil.rmtree(cut_directory)

    timings = {}
    print("Generic Planar Cut: prepare OCC source shell", flush=True)
    started = time.perf_counter()
    source_geo.write_text(geo_text(mesh_size, operating_mode, preserve_ports=True), encoding="ascii")
    timings["source_geometry_setup"] = time.perf_counter() - started

    print("Generic Planar Cut: generate coarse source surface mesh", flush=True)
    started = time.perf_counter()
    source_meshing = _run([executable, str(source_geo), "-2", "-format", "msh2", "-o", str(source_msh)],
                          "Square-duct OCC source-surface meshing", inputs)
    timings["source_surface_meshing"] = time.perf_counter() - started

    print("Generic Planar Cut: export blind STL input", flush=True)
    started = time.perf_counter()
    exported = export_surface(source_msh, source_stl, operating_mode, refinement_levels=0)
    timings["source_stl_export"] = time.perf_counter() - started

    planes = build_cut_planes(operating_mode)
    tolerance_diagnostics = derive_cut_tolerance(read_stl(source_stl), planes)
    cut_tolerance = tolerance_diagnostics["effective_tolerance"]
    mapping = OPERATING_MODES[operating_mode]
    cut_request = write_multi_plane_cut_request(
        planes_file, planes,
        {name: (mapping[name][1], mapping[name][0]) for name in ("main_left", "main_right", "branch")},
        cut_tolerance,
    )

    print("Generic Planar Cut: cut three terminal planes from STL", flush=True)
    started = time.perf_counter()
    cut_execution = _run([
        sys.executable, "-B", "-m", "grid.stl_import.cut_surface_cli",
        "--input", str(source_stl), "--output-directory", str(cut_directory),
        "--planes-json", str(planes_file), "--tolerance", str(cut_tolerance),
    ], "Square-duct Generic Planar Cut", ROOT)
    timings["multi_plane_cut"] = time.perf_counter() - started
    cut_report_path = cut_directory / "cut_report.json"
    if not cut_report_path.is_file():
        raise RuntimeError("Generic Planar Cut CLI completed without writing cut_report.json")
    cut_report = json.loads(cut_report_path.read_text(encoding="utf-8"))
    cut_report["tolerance_derivation"] = tolerance_diagnostics
    cut_report_path.write_text(json.dumps(cut_report, indent=2, sort_keys=True) + "\n", encoding="utf-8")
    if cut_report.get("analytic_geometry_metadata_read") is not False:
        raise RuntimeError("Generic Planar Cut must not read analytic geometry metadata")
    if cut_report.get("source_region_manifest_read") is not False:
        raise RuntimeError("Generic Planar Cut must not read the source region manifest")
    if cut_report.get("closed_surface_is_closed") is not True:
        raise RuntimeError("Generic Planar Cut did not produce a closed volume-meshable surface")
    validate_source_cap_reuse(cut_report, cut_request["planes"])
    cut_surface = Path(cut_report["artifacts"]["closed_surface"])
    if not cut_surface.is_file():
        raise RuntimeError(f"Generic Planar Cut output STL is missing: {cut_surface}")

    print("Generic Planar Cut: generate coarse TETRA_4 volume mesh", flush=True)
    started = time.perf_counter()
    volume_report = generate_volume_mesh(
        cut_surface, mesh, executable, mesh_size, mesh_size,
        region_surface_topology="reparametrize", gmsh_timeout_seconds=600.0,
        physical_subregions=physical_port_names(operating_mode),
    )
    timings["volume_mesh_generation"] = time.perf_counter() - started
    if volume_report.get("validated") is not True:
        raise RuntimeError("Generic Planar Cut square T-junction volume meshing failed")

    print("Generic Planar Cut: validate Physical Groups and analytic boundary", flush=True)
    summary = _validate_mesh(mesh, operating_mode)
    boundary_geometry = validate_square_tee_msh_geometry(mesh)
    validation = {
        "schema": "oneflow.square-pipe-tee-boundary-validation", "version": 1,
        "route": "generic_planar_cut", "geometry_source": "generic_planar_cut",
        "geometry_variant": "square_duct",
        "geometry_input_policy": "blind_input_no_geometry_metadata_or_source_region_manifest",
        "operating_mode": operating_mode, "mesh_size": mesh_size,
        "cut_tolerance": cut_tolerance, "tolerance_derivation": tolerance_diagnostics,
        "source_surface_file": str(source_stl),
        "cut_surface_file": str(cut_surface), "mesh": str(mesh),
        "mesh_summary": summary, "boundary_geometry": boundary_geometry,
        "cut_report": cut_report, "source_surface": exported["surface"],
        "stage_timings_seconds": timings,
    }
    mesh.with_suffix(".geometry-validation.json").write_text(
        json.dumps(validation, indent=2, sort_keys=True) + "\n", encoding="utf-8")
    route_report = {
        "schema": "oneflow.square-pipe-tee-route-validation", "version": 1,
        "route": "generic_planar_cut", "geometry_source": "generic_planar_cut",
        "geometry_variant": "square_duct", "operating_mode": operating_mode,
        "source_geometry_file": str(source_geo), "source_surface_mesh": str(source_msh),
        "source_surface_file": str(source_stl), "planes_file": str(planes_file),
        "cut_report_file": str(cut_report_path), "mesh_file": str(mesh),
        "mesh_summary": summary, "source_meshing": source_meshing,
        "cut_execution": cut_execution,
        "volume_mesh_report": str(mesh.with_suffix(".report.json")),
        "stage_timings_seconds": timings, "validated": True,
    }
    route_report_path.write_text(json.dumps(route_report, indent=2, sort_keys=True) + "\n",
                                 encoding="utf-8")
    print(f"PASS: square-duct Generic Planar Cut mesh validated: {mesh}", flush=True)
    return mesh

def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--case-directory", type=Path, required=True)
    parser.add_argument("--gmsh", required=True)
    parser.add_argument("--mesh-size", type=float, default=DEFAULT_MESH_SIZE)
    parser.add_argument("--operating-mode", choices=tuple(OPERATING_MODES),
                        default="main_left_branch_inlets")
    args = parser.parse_args()
    try:
        run_case(args.case_directory, args.gmsh, args.mesh_size, args.operating_mode)
    except (OSError, ValueError, RuntimeError, subprocess.CalledProcessError) as error:
        parser.exit(2, f"Square-duct Generic Planar Cut failed: {error}\n")
    return 0

if __name__ == "__main__":
    raise SystemExit(main())
