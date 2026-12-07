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

GENERATOR_PATH = (
    ROOT / "grid/stl_to_gmsh/3d/pipe_tee/circular_duct/geometry/python/"
    "generate_circular_tee_manual.py"
)


def _load_generator():
    spec = importlib.util.spec_from_file_location(
        "oneflow_circular_tee_intersection_generator", GENERATOR_PATH
    )
    if spec is None or spec.loader is None:
        raise RuntimeError(f"Cannot load geometry generator: {GENERATOR_PATH}")
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def _run_simply_connected_route(
    stl: Path, output: Path, target_size: float,
    main_radius: float, branch_radius: float,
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


def run_comparison(output_directory: Path, source_edge_lengths=(2.4, 1.5),
                   target_mesh_size: float = 0.75, angle_degrees: float = 40.0,
                   curve_angle_degrees: float = 180.0) -> dict:
    if target_mesh_size <= 0.0 or not math.isfinite(target_mesh_size):
        raise ValueError("target mesh size must be positive and finite")
    if not source_edge_lengths or any(
        value <= 0.0 or not math.isfinite(value) for value in source_edge_lengths
    ):
        raise ValueError("source edge lengths must be positive and finite")

    generator = _load_generator()
    output_directory = output_directory.expanduser().resolve()
    output_directory.mkdir(parents=True, exist_ok=True)
    report = {
        "schema": "oneflow.cylinder-intersection-reparametrization",
        "version": 1,
        "geometry": "perpendicular_unequal-radius_cylinder_union",
        "analytic_geometry": {
            "main_cylinder_axis": "X",
            "branch_cylinder_axis": "Z",
            "main_radius": generator.MAIN_RADIUS,
            "branch_radius": generator.BRANCH_RADIUS,
            "units": "mm",
            "intersection": [
                "x = +/-sqrt(R_branch^2 - y^2)",
                "z = sqrt(R_main^2 - y^2)",
                "|y| <= R_branch",
            ],
        },
        "target_mesh_size": target_mesh_size,
        "source_edge_lengths": list(source_edge_lengths),
        "experiments": [],
    }
    for source_size in source_edge_lengths:
        case_root = output_directory / f"source_h_{source_size:g}"
        generated = generator.generate_surface(
            case_root, source_size, "main_left_branch_inlets",
            validate_closed_shell=False,
        )
        wall_stl = case_root / "input" / "circular_tee_manual.wall.stl"
        from grid.stl_import.reader import read_stl
        source_triangles = read_stl(wall_stl)
        source_record = {
            "source_edge_length": source_size,
            "source_wall_triangle_count": len(source_triangles),
            "source_wall_stl": str(wall_stl),
            "generator_actual_max_edge_length": generated["discretization"]["actual_max_edge_length"],
            "routes": {},
        }
        for force in (False, True):
            route = "force_parametrizable_patches" if force else "classifier_default"
            mesh_path = case_root / "results" / route / "wall.msh"
            route_report = remesh_wall_surface(
                wall_stl, mesh_path, target_mesh_size, force,
                angle_degrees, curve_angle_degrees,
                generator.MAIN_RADIUS, generator.BRANCH_RADIUS,
            )
            source_record["routes"][route] = route_report

        topology_mesh_path = case_root / "results" / "make_simply_connected_topology" / "wall.msh"
        source_record["routes"]["make_simply_connected_topology"] = (
            _run_simply_connected_route(
                wall_stl, topology_mesh_path, target_mesh_size,
                generator.MAIN_RADIUS, generator.BRANCH_RADIUS,
            )
        )
        report["experiments"].append(source_record)

    report["status"] = (
        "PASS"
        if all(
            item["routes"]["force_parametrizable_patches"]["status"] == "PASS"
            and item["routes"]["force_parametrizable_patches"]["mesh_metrics"]["surface_triangle_count"] > 0
            and item["routes"]["force_parametrizable_patches"]["wall_topology"]["boundary_component_count"] == 3
            and item["routes"]["force_parametrizable_patches"]["wall_topology"]["nonmanifold_edge_count"] == 0
            and item["routes"]["force_parametrizable_patches"]["wall_topology"]["duplicate_triangle_count"] == 0
            for item in report["experiments"]
        )
        else "FAIL"
    )
    report_path = output_directory / "comparison.report.json"
    report_path.write_text(
        json.dumps(report, indent=2, sort_keys=True) + "\n", encoding="utf-8"
    )
    return report


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output-directory", type=Path, required=True)
    parser.add_argument(
        "--source-edge-lengths", type=float, nargs="+", default=(2.4, 1.5)
    )
    parser.add_argument("--target-mesh-size", type=float, default=0.75)
    parser.add_argument("--angle-degrees", type=float, default=40.0)
    parser.add_argument("--curve-angle-degrees", type=float, default=180.0)
    args = parser.parse_args()
    report = run_comparison(
        args.output_directory, args.source_edge_lengths,
        args.target_mesh_size, args.angle_degrees, args.curve_angle_degrees,
    )
    print(json.dumps({
        "status": report["status"],
        "comparison_report": str(
            args.output_directory.expanduser().resolve() / "comparison.report.json"
        ),
        "experiments": [
            {
                "source_edge_length": item["source_edge_length"],
                "source_wall_triangle_count": item["source_wall_triangle_count"],
                "classifier_patch_count": item["routes"]["force_parametrizable_patches"].get(
                    "mesh_metrics", {}
                ).get("surface_patch_count"),
                "simply_connected_patch_count": item["routes"]["make_simply_connected_topology"].get(
                    "simply_connected_surface_count"
                ),
                "status": item["routes"]["make_simply_connected_topology"]["status"],
            }
            for item in report["experiments"]
        ],
    }, indent=2))
    return 0 if report["status"] == "PASS" else 1


if __name__ == "__main__":
    raise SystemExit(main())
