#!/usr/bin/env python3
"""Measure Gmsh reparametrization of an analytically intersecting cylinder wall."""
from __future__ import annotations

import argparse
import importlib.util
import json
import math
import statistics
import sys
import time
from pathlib import Path

sys.dont_write_bytecode = True
ROOT = Path(__file__).resolve().parents[6]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))
PARAMETRIZATION = Path(__file__).resolve().parent
if str(PARAMETRIZATION) not in sys.path:
    sys.path.insert(0, str(PARAMETRIZATION))
from remesh_circular_tee_wall import remesh_wall_surface, triangle_metrics

GENERATOR_DIRECTORY = (
    ROOT / "grid/stl_to_gmsh/3d/pipe_tee/circular_duct/geometry/python"
)
GENERATOR_PATH = GENERATOR_DIRECTORY / "generate_circular_tee_manual.py"
REFERENCE_GENERATOR_PATH = GENERATOR_DIRECTORY / "generate_circular_tee_reference.py"


def _load_generator(geometry_variant: str = "current_unequal_radius"):
    path = (
        REFERENCE_GENERATOR_PATH
        if geometry_variant == "historical_equal_radius"
        else GENERATOR_PATH
    )
    spec = importlib.util.spec_from_file_location(
        f"oneflow_circular_tee_intersection_generator_{geometry_variant}", path
    )
    if spec is None or spec.loader is None:
        raise RuntimeError(f"Cannot load geometry generator: {path}")
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def _run_simply_connected_route(
    stl: Path, output: Path, target_size: float,
    main_radius: float, branch_radius: float,
    length_units: str = "mm",
) -> dict:
    """Build Gmsh's simply-connected discrete topology before parametrization.

    Unlike ClassifySurfaces, this route starts from the imported wall mesh and
    asks Gmsh to split multiply-connected discrete surfaces into simply
    connected patches. Gmsh remains responsible for topology construction,
    parametrization and remeshing; OneFLOW only records the resulting entities.
    """
    import gmsh

    started = time.monotonic()
    output_stl = output.with_suffix(".stl")
    report = {
        "route": "make_simply_connected_topology",
        "status": "FAIL",
        "input_stl": str(stl),
        "target_mesh_size": target_size,
        "length_units": length_units,
        "analytic_geometry": {
            "main_radius": main_radius,
            "branch_radius": branch_radius,
            "units": length_units,
        },
        "topology_options": {
            "make_simply_connected": True,
            "export_discrete": True,
        },
    }
    initialized = False
    logging = False
    try:
        gmsh.initialize()
        initialized = True
        gmsh.logger.start()
        logging = True
        gmsh.option.setNumber("General.Terminal", 0)
        gmsh.option.setNumber("Mesh.MshFileVersion", 4.1)
        gmsh.option.setNumber("Mesh.Binary", 0)
        gmsh.option.setNumber("Mesh.ElementOrder", 1)
        gmsh.option.setNumber("Mesh.MeshSizeMin", target_size)
        gmsh.option.setNumber("Mesh.MeshSizeMax", target_size)
        gmsh.option.setNumber("Mesh.MeshSizeFromPoints", 0)
        gmsh.option.setNumber("Mesh.MeshSizeFromCurvature", 0)
        gmsh.option.setNumber("Mesh.MeshSizeExtendFromBoundary", 0)
        gmsh.open(str(stl))

        imported_surfaces = [int(tag) for dim, tag in gmsh.model.getEntities(2)]
        imported_curves = [int(tag) for dim, tag in gmsh.model.getEntities(1)]
        gmsh.model.mesh.createTopology(
            makeSimplyConnected=True,
            exportDiscrete=True,
        )
        topology_surfaces = [int(tag) for dim, tag in gmsh.model.getEntities(2)]
        topology_curves = [int(tag) for dim, tag in gmsh.model.getEntities(1)]
        if not topology_surfaces:
            raise ValueError("Gmsh createTopology produced no discrete surfaces")

        gmsh.model.mesh.createGeometry()
        geometry_surfaces = [int(tag) for dim, tag in gmsh.model.getEntities(2)]
        if not geometry_surfaces:
            raise ValueError("Gmsh createGeometry produced no parametrizable surfaces")

        gmsh.model.mesh.generate(2)
        metrics = triangle_metrics(gmsh, main_radius, branch_radius)
        if metrics["surface_triangle_count"] <= 0:
            raise ValueError("Gmsh generated no remeshed wall triangles")

        output.parent.mkdir(parents=True, exist_ok=True)
        gmsh.write(str(output))
        gmsh.write(str(output_stl))

        from grid.stl_to_gmsh.remesh_sparse_surface import audit_stl_surface_topology
        topology_audit = audit_stl_surface_topology(output_stl)
        if topology_audit["duplicate_triangle_count"] != 0:
            raise ValueError(
                "Remeshed wall contains duplicate triangles: "
                f"{topology_audit['duplicate_triangle_count']}"
            )
        if topology_audit["nonmanifold_edge_count"] != 0:
            raise ValueError(
                "Remeshed wall contains non-manifold edges: "
                f"{topology_audit['nonmanifold_edge_count']}"
            )
        if topology_audit["face_component_count"] != 1:
            raise ValueError(
                "Remeshed wall is disconnected: "
                f"{topology_audit['face_component_count']} face components"
            )
        if topology_audit["boundary_component_count"] != 3:
            raise ValueError(
                "Remeshed wall must retain exactly three open port loops; "
                f"found {topology_audit['boundary_component_count']}"
            )
        if not topology_audit["boundary_is_closed_loops"]:
            raise ValueError("Remeshed wall has branched or open boundary chains")

        from grid.stl_to_gmsh.remesh_sparse_surface import read_stl_surface_statistics
        source_statistics = read_stl_surface_statistics(stl, target_size)
        remeshed_statistics = read_stl_surface_statistics(output_stl, target_size)
        source_cv = source_statistics["edge_length"]["coefficient_of_variation"]
        remeshed_cv = remeshed_statistics["edge_length"]["coefficient_of_variation"]
        report.update({
            "status": "PASS",
            "mesh": str(output),
            "surface_stl": str(output_stl),
            "imported_surface_count": len(imported_surfaces),
            "imported_curve_count": len(imported_curves),
            "simply_connected_surface_count": len(topology_surfaces),
            "topology_curve_count": len(topology_curves),
            "geometry_surface_count": len(geometry_surfaces),
            "mesh_metrics": metrics,
            "wall_topology": topology_audit,
            "surface_uniformity_comparison": {
                "method": "same STL triangle-edge statistics reader before and after remeshing",
                "source": {
                    "triangle_count": source_statistics["triangle_count"],
                    "edge_length": source_statistics["edge_length"],
                    "triangle_quality": source_statistics["triangle_quality"],
                },
                "remeshed": {
                    "triangle_count": remeshed_statistics["triangle_count"],
                    "edge_length": remeshed_statistics["edge_length"],
                    "triangle_quality": remeshed_statistics["triangle_quality"],
                },
                "edge_length_cv_change": remeshed_cv - source_cv,
                "edge_length_cv_ratio": (
                    remeshed_cv / source_cv if source_cv > 0.0 else None
                ),
                "interpretation": (
                    "lower CV means a narrower edge-length distribution; "
                    "this is a diagnostic, not a pass/fail threshold"
                ),
            },
        })
    except Exception as error:
        report["error"] = {
            "type": type(error).__name__,
            "message": str(error),
        }
    finally:
        if logging:
            try:
                report["gmsh_log"] = gmsh.logger.get()[-200:]
            except Exception:
                pass
            try:
                gmsh.logger.stop()
            except Exception:
                pass
        if initialized:
            try:
                gmsh.finalize()
            except Exception:
                pass
    report["elapsed_seconds"] = time.monotonic() - started
    return report


ROUTE_CHOICES = (
    "force_parametrizable_patches",
    "classifier_default",
    "make_simply_connected_topology",
)
SMALL_SCALE_GEOMETRY_VARIANTS = {
    "current_unequal_radius": (10.0, 8.0),
    "near_equal_radius_9": (10.0, 9.0),
    "near_equal_radius_9_9": (10.0, 9.9),
    "current_equal_radius_small_scale": (10.0, 10.0),
}
# Engineering-scale dimensions use the same analytic parametric surface
# generator as the 10/8 mm study. Only geometric constants differ.
ENGINEERING_GEOMETRY_VARIANTS = {
    # First 70/50 mm study: preserve the 10/8 mm baseline's
    # dimensionless length-to-radius ratios (30/10 = 3; 40/8 = 5).
    "oecd_nea_vattenfall_70_50_ratio_baseline": {
        "main_radius": 70.0,
        "branch_radius": 50.0,
        "main_half_length": 210.0,
        "branch_length": 250.0,
    },
    # Full OECD/NEA–Vattenfall engineering lengths are a later length study.
    "oecd_nea_vattenfall_70_50": {
        "main_radius": 70.0,
        "branch_radius": 50.0,
        "main_half_length": 1220.0,
        "branch_length": 693.0,
    },
}
GEOMETRY_VARIANT_CHOICES = (
    *SMALL_SCALE_GEOMETRY_VARIANTS,
    *ENGINEERING_GEOMETRY_VARIANTS,
    "historical_equal_radius",
)


def _apply_length_overrides(generator, geometry_parameters: dict,
                             main_half_length: float | None = None,
                             branch_length: float | None = None) -> dict:
    """Override only axial lengths while preserving radii and all other geometry."""
    overrides = {
        "main_half_length": main_half_length,
        "branch_length": branch_length,
    }
    for name, value in overrides.items():
        if value is None:
            continue
        if not math.isfinite(value) or value <= 0.0:
            raise ValueError(f"{name} must be positive and finite")
        setattr(generator, name.upper(), float(value))
        geometry_parameters[name] = float(value)
    return geometry_parameters


def run_comparison(output_directory: Path, source_edge_lengths=None,
                   target_mesh_size: float | None = None, angle_degrees: float = 40.0,
                   curve_angle_degrees: float = 180.0,
                   routes=ROUTE_CHOICES,
                   geometry_variant: str = "current_unequal_radius",
                   main_half_length: float | None = None,
                   branch_length: float | None = None) -> dict:
    if geometry_variant not in GEOMETRY_VARIANT_CHOICES:
        raise ValueError(f"Unknown circular T-junction geometry variant: {geometry_variant}")
    generator = _load_generator(geometry_variant)
    if geometry_variant in SMALL_SCALE_GEOMETRY_VARIANTS:
        generator.MAIN_RADIUS, generator.BRANCH_RADIUS = (
            SMALL_SCALE_GEOMETRY_VARIANTS[geometry_variant]
        )
    elif geometry_variant in ENGINEERING_GEOMETRY_VARIANTS:
        dimensions = ENGINEERING_GEOMETRY_VARIANTS[geometry_variant]
        generator.MAIN_RADIUS = dimensions["main_radius"]
        generator.BRANCH_RADIUS = dimensions["branch_radius"]
        generator.MAIN_HALF_LENGTH = dimensions["main_half_length"]
        generator.BRANCH_LENGTH = dimensions["branch_length"]
    geometry_parameters = {
        "main_radius": generator.MAIN_RADIUS,
        "branch_radius": generator.BRANCH_RADIUS,
        "main_half_length": generator.MAIN_HALF_LENGTH,
        "branch_length": generator.BRANCH_LENGTH,
        "radius_ratio": generator.BRANCH_RADIUS / generator.MAIN_RADIUS,
    }
    if (main_half_length is not None or branch_length is not None) and (
        geometry_variant not in ENGINEERING_GEOMETRY_VARIANTS
    ):
        raise ValueError(
            "Axial length overrides are supported only for OECD/NEA–Vattenfall "
            "engineering geometry variants."
        )
    _apply_length_overrides(
        generator, geometry_parameters, main_half_length, branch_length
    )
    length_units = "m" if geometry_variant == "historical_equal_radius" else "mm"
    if geometry_variant == "historical_equal_radius":
        default_source_edge_lengths, default_target_mesh_size = (0.12,), 0.03
    elif geometry_variant == "oecd_nea_vattenfall_70_50_ratio_baseline":
        # Preserve the 10/8 mm study's normalized source/target sizes at 70/50 mm.
        default_source_edge_lengths, default_target_mesh_size = (10.5,), 5.25
    elif geometry_variant in ENGINEERING_GEOMETRY_VARIANTS:
        default_source_edge_lengths, default_target_mesh_size = (5.0,), 2.5
    else:
        default_source_edge_lengths, default_target_mesh_size = (1.5,), 0.75
    if source_edge_lengths is None:
        source_edge_lengths = default_source_edge_lengths
    if target_mesh_size is None:
        target_mesh_size = default_target_mesh_size
    if target_mesh_size <= 0.0 or not math.isfinite(target_mesh_size):
        raise ValueError("target mesh size must be positive and finite")
    if not source_edge_lengths or any(
        value <= 0.0 or not math.isfinite(value) for value in source_edge_lengths
    ):
        raise ValueError("source edge lengths must be positive and finite")

    routes = tuple(dict.fromkeys(routes))
    unknown_routes = sorted(set(routes) - set(ROUTE_CHOICES))
    if not routes or unknown_routes:
        raise ValueError(f"Select one or more known routes; unknown routes: {unknown_routes}")

    output_directory = output_directory.expanduser().resolve()
    output_directory.mkdir(parents=True, exist_ok=True)
    report = {
        "schema": "oneflow.cylinder-intersection-reparametrization",
        "version": 1,
        "geometry": (
            "perpendicular_equal-radius_cylinder_union"
            if math.isclose(
                geometry_parameters["main_radius"],
                geometry_parameters["branch_radius"],
                rel_tol=0.0, abs_tol=1.0e-12,
            )
            else "perpendicular_unequal-radius_cylinder_union"
        ),
        "geometry_variant": geometry_variant,
        "length_units": length_units,
        "analytic_geometry": {
            "radius_ratio": geometry_parameters["radius_ratio"],
            "radius_difference": (
                geometry_parameters["main_radius"]
                - geometry_parameters["branch_radius"]
            ),
            "main_cylinder_axis": "X",
            "branch_cylinder_axis": "Z",
            "main_radius": geometry_parameters["main_radius"],
            "branch_radius": geometry_parameters["branch_radius"],
            "main_half_length": geometry_parameters["main_half_length"],
            "branch_length": geometry_parameters["branch_length"],
            "units": length_units,
            "intersection": [
                "x = +/-sqrt(R_branch^2 - y^2)",
                "z = sqrt(R_main^2 - y^2)",
                "|y| <= R_branch",
            ],
        },
        "target_mesh_size": target_mesh_size,
        "source_edge_lengths": list(source_edge_lengths),
        "selected_routes": list(routes),
        "experiments": [],
    }
    for source_size in source_edge_lengths:
        case_root = output_directory / f"source_h_{source_size:g}"
        print(
            f"[{geometry_variant}] generating source wall STL at h={source_size:g} {length_units}...",
            flush=True,
        )
        if geometry_variant == "historical_equal_radius":
            generated = generator.generate_surface(
                case_root, source_size, "main_left_branch_inlets"
            )
        else:
            generated = generator.generate_surface(
                case_root, source_size, "main_left_branch_inlets",
                validate_closed_shell=False,
            )
        wall_stl = case_root / "input" / "circular_tee_manual.wall.stl"
        from grid.stl_import.reader import read_stl
        source_triangles = read_stl(wall_stl)
        print(
            f"[{geometry_variant}] source STL ready: {len(source_triangles)} wall triangles; "
            f"generator max edge={generated['discretization']['actual_max_edge_length']:.6g} {length_units}",
            flush=True,
        )
        source_record = {
            "source_edge_length": source_size,
            "source_wall_triangle_count": len(source_triangles),
            "source_wall_stl": str(wall_stl),
            "generator_actual_max_edge_length": generated["discretization"]["actual_max_edge_length"],
            "routes": {},
        }
        for route in routes:
            route_started = time.monotonic()
            print(f"[{geometry_variant}] starting route {route}...", flush=True)
            if route == "make_simply_connected_topology":
                mesh_path = case_root / "results" / route / "wall.msh"
                route_report = _run_simply_connected_route(
                    wall_stl, mesh_path, target_mesh_size,
                    geometry_parameters["main_radius"],
                    geometry_parameters["branch_radius"],
                    length_units,
                )
            else:
                mesh_path = case_root / "results" / route / "wall.msh"
                route_report = remesh_wall_surface(
                    wall_stl, mesh_path, target_mesh_size,
                    route == "force_parametrizable_patches",
                    angle_degrees, curve_angle_degrees,
                    geometry_parameters["main_radius"],
                    geometry_parameters["branch_radius"],
                    length_units,
                )
            source_record["routes"][route] = route_report
            message = f"[{geometry_variant}] route {route}: {route_report.get('status', 'UNKNOWN')} in {time.monotonic() - route_started:.1f}s"
            if route_report.get("error"):
                message += " — " + route_report["error"].get("message", "")
            print(message, flush=True)
        report["experiments"].append(source_record)

    def route_acceptance_failures(item: dict, route: str) -> list[str]:
        result = item["routes"].get(route)
        if not result:
            return ["route did not produce a report"]
        if result.get("status") != "PASS":
            error = result.get("error") or {}
            return [error.get("message", "route reported FAIL")]
        metrics = result.get("mesh_metrics") or {}
        topology = result.get("wall_topology") or {}
        failures = []
        triangle_count = metrics.get("surface_triangle_count", 0)
        edge_metrics = metrics.get("edge_length") or {}
        quality_metrics = metrics.get("triangle_quality") or {}
        maximum_edge = edge_metrics.get("maximum")
        minimum_quality = quality_metrics.get("minimum")
        maximum_edge_limit = report["target_mesh_size"] * 4.5
        if triangle_count <= 0:
            failures.append("mesh contains no surface triangles")
        if maximum_edge is None or maximum_edge > maximum_edge_limit:
            failures.append(
                "maximum surface edge exceeds 4.5 times target size "
                f"({maximum_edge!r} > {maximum_edge_limit:g})"
            )
        if minimum_quality is None or minimum_quality <= 0.01:
            failures.append(
                "minimum triangle quality is at or below 0.01 "
                f"({minimum_quality!r})"
            )
        if topology.get("boundary_component_count") != 3:
            failures.append("wall must retain exactly three open port loops")
        if not topology.get("boundary_is_closed_loops", False):
            failures.append("wall port boundaries are not closed loops")
        if topology.get("nonmanifold_edge_count") != 0:
            failures.append("wall contains non-manifold edges")
        if topology.get("duplicate_triangle_count") != 0:
            failures.append("wall contains duplicate triangles")
        if topology.get("face_component_count") != 1:
            failures.append("wall surface is disconnected")
        if route == "force_parametrizable_patches":
            if metrics.get("surface_patch_count", 0) < 1:
                failures.append("forced parametrization produced no surface patches")
            if report["geometry_variant"] == "historical_equal_radius":
                if triangle_count <= item["source_wall_triangle_count"]:
                    failures.append("historical baseline did not refine the source surface")
                curve = metrics.get("analytic_intersection_curve") or {}
                if curve.get("node_count", 0) <= 0:
                    failures.append("historical baseline has no analytic intersection nodes")
        return failures

    def route_passes(item: dict, route: str) -> bool:
        return not route_acceptance_failures(item, route)

    baseline_selected = "force_parametrizable_patches" in routes
    required_routes = (
        ("force_parametrizable_patches",) if baseline_selected else routes
    )
    report["baseline_status"] = (
        "PASS"
        if baseline_selected and all(
            route_passes(item, "force_parametrizable_patches")
            for item in report["experiments"]
        )
        else ("FAIL" if baseline_selected else "NOT_RUN")
    )
    report["candidate_failures"] = [
        {
            "source_edge_length": item["source_edge_length"],
            "route": route,
            "error": item["routes"][route].get("error"),
            "acceptance_failures": route_acceptance_failures(item, route),
        }
        for item in report["experiments"]
        for route in routes
        if route != "force_parametrizable_patches"
        and not route_passes(item, route)
    ]
    report["status"] = (
        "PASS"
        if all(
            route_passes(item, route)
            for item in report["experiments"]
            for route in required_routes
        )
        else "FAIL"
    )
    summary_lines = [
        "# Circular T-junction wall remeshing comparison",
        "",
        f"- Geometry variant: `{geometry_variant}`",
        f"- Overall baseline status: **{report['baseline_status']}**",
        f"- Selected methods: {', '.join(routes)}",
        f"- Source edge lengths: {', '.join(f'{value:g}' for value in source_edge_lengths)} {length_units}",
        f"- Target wall mesh size: {target_mesh_size:g} {length_units}",
        "",
        f"| Source max edge ({length_units}) | Method | Status | Triangles | Patches | Median edge ({length_units}) | Edge CV | Min quality | Port loops | Non-manifold edges | Duplicate faces | Intersection nodes |",
        "|---:|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|",
    ]
    for item in report["experiments"]:
        for route in routes:
            result = item["routes"][route]
            metrics = result.get("mesh_metrics", {})
            topology = result.get("wall_topology", {})
            edge = metrics.get("edge_length", {})
            quality = metrics.get("triangle_quality", {})
            intersection = metrics.get("analytic_intersection_curve", {})
            uniformity = result.get("surface_uniformity_comparison", {})
            remeshed_edge = uniformity.get("remeshed", {}).get("edge_length", {})
            values = (
                f"{item['source_edge_length']:g}",
                route,
                result.get("status", "NOT_RUN"),
                metrics.get("surface_triangle_count", "-"),
                metrics.get("surface_patch_count", "-"),
                edge.get("median", "-"),
                remeshed_edge.get("coefficient_of_variation", "-"),
                quality.get("minimum", "-"),
                topology.get("boundary_component_count", "-"),
                topology.get("nonmanifold_edge_count", "-"),
                topology.get("duplicate_triangle_count", "-"),
                intersection.get("node_count", "-"),
            )
            summary_lines.append("| " + " | ".join(str(value) for value in values) + " |")
    summary_lines.extend(["", "## Candidate failures", ""])
    if report["candidate_failures"]:
        for failure in report["candidate_failures"]:
            summary_lines.append(
                f"- {failure['route']} at source size {failure['source_edge_length']:g} {length_units}: "
                f"{failure.get('error') or 'route did not satisfy its topology/mesh checks'}"
            )
    else:
        summary_lines.append("- None.")
    summary_lines.extend([
        "",
        "Candidate failures are reported independently. The overall status is governed by the protected baseline when it is selected; inspect each route row before choosing a replacement.",
        "",
    ])
    summary_path = output_directory / "comparison.summary.md"
    summary_path.write_text("\n".join(summary_lines), encoding="utf-8")
    report["summary_report"] = str(summary_path)

    report_path = output_directory / "comparison.report.json"
    report_path.write_text(
        json.dumps(report, indent=2, sort_keys=True) + "\n", encoding="utf-8"
    )
    return report


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output-directory", type=Path, required=True)
    parser.add_argument(
        "--source-edge-lengths", type=float, nargs="+", default=None
    )
    parser.add_argument("--target-mesh-size", type=float, default=None)
    parser.add_argument("--angle-degrees", type=float, default=40.0)
    parser.add_argument("--curve-angle-degrees", type=float, default=180.0)
    parser.add_argument(
        "--routes", nargs="+", choices=ROUTE_CHOICES, default=ROUTE_CHOICES,
        help="Routes to run against the same generated source STL. The protected baseline is force_parametrizable_patches.",
    )
    parser.add_argument(
        "--geometry-variant", choices=GEOMETRY_VARIANT_CHOICES,
        default="current_unequal_radius",
        help="Select a small-scale radius-ratio study, the 70/50 mm OECD/NEA–Vattenfall engineering dimensions, or the frozen historical 0.5/0.5 m reference.",
    )
    parser.add_argument(
        "--main-half-length", type=float, default=None,
        help="Override the OECD/NEA–Vattenfall main-pipe half-length in mm; radii and branch length remain unchanged.",
    )
    parser.add_argument(
        "--branch-length", type=float, default=None,
        help="Override the OECD/NEA–Vattenfall branch length in mm; radii and main-pipe length remain unchanged.",
    )
    args = parser.parse_args()
    report = run_comparison(
        args.output_directory, args.source_edge_lengths,
        args.target_mesh_size, args.angle_degrees, args.curve_angle_degrees,
        args.routes, args.geometry_variant,
        args.main_half_length, args.branch_length,
    )
    print(json.dumps({
        "status": report["status"],
        "baseline_status": report["baseline_status"],
        "geometry_variant": report["geometry_variant"],
        "candidate_failures": report["candidate_failures"],
        "comparison_report": str(
            args.output_directory.expanduser().resolve() / "comparison.report.json"
        ),
        "summary_report": report["summary_report"],
        "experiments": [
            {
                "source_edge_length": item["source_edge_length"],
                "source_wall_triangle_count": item["source_wall_triangle_count"],
                "classifier_patch_count": item["routes"].get(
                    "force_parametrizable_patches", {}
                ).get("mesh_metrics", {}).get("surface_patch_count"),
                "simply_connected_patch_count": item["routes"].get(
                    "make_simply_connected_topology", {}
                ).get("simply_connected_surface_count"),
                "route_statuses": {
                    route: item["routes"][route]["status"] for route in args.routes
                },
            }
            for item in report["experiments"]
        ],
    }, indent=2))
    return 0 if report["status"] == "PASS" else 1


if __name__ == "__main__":
    raise SystemExit(main())
