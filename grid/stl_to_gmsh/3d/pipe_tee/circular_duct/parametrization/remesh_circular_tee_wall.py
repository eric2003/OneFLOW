#!/usr/bin/env python3
"""Shared Gmsh reparametrization pipeline for circular T-junction wall STL."""
from __future__ import annotations

import json
import math
import statistics
import time
from pathlib import Path

def _percentile(values: list[float], fraction: float) -> float | None:
    if not values:
        return None
    ordered = sorted(values)
    position = (len(ordered) - 1) * fraction
    lower, upper = math.floor(position), math.ceil(position)
    if lower == upper:
        return ordered[lower]
    return ordered[lower] + (ordered[upper] - ordered[lower]) * (position - lower)


def triangle_metrics(gmsh, main_radius: float = 0.5, branch_radius: float = 0.5) -> dict:
    node_tags, coordinates, _ = gmsh.model.mesh.getNodes()
    points = {
        int(tag): tuple(float(value) for value in coordinates[3 * index:3 * index + 3])
        for index, tag in enumerate(node_tags)
    }
    edge_lengths: list[float] = []
    qualities: list[float] = []
    wall_residuals: list[float] = []
    triangle_count = 0

    def cylinder_residual(point):
        x, y, z = point
        main = abs(math.hypot(y, z) - main_radius)
        branch = abs(math.hypot(x, y) - branch_radius)
        return min(main, branch), main, branch

    for _, surface_tag in gmsh.model.getEntities(2):
        element_types, _, element_node_blocks = gmsh.model.mesh.getElements(2, surface_tag)
        for element_type, element_nodes in zip(element_types, element_node_blocks):
            if int(element_type) != 2:
                raise ValueError(
                    f"Expected first-order triangles on surface {surface_tag}; "
                    f"got Gmsh element type {element_type}"
                )
            for offset in range(0, len(element_nodes), 3):
                ids = [int(value) for value in element_nodes[offset:offset + 3]]
                p0, p1, p2 = (points[node_id] for node_id in ids)
                lengths = (
                    math.dist(p0, p1), math.dist(p1, p2), math.dist(p2, p0)
                )
                cross = (
                    (p1[1] - p0[1]) * (p2[2] - p0[2])
                    - (p1[2] - p0[2]) * (p2[1] - p0[1]),
                    (p1[2] - p0[2]) * (p2[0] - p0[0])
                    - (p1[0] - p0[0]) * (p2[2] - p0[2]),
                    (p1[0] - p0[0]) * (p2[1] - p0[1])
                    - (p1[1] - p0[1]) * (p2[0] - p0[0]),
                )
                area = 0.5 * math.sqrt(sum(value * value for value in cross))
                denominator = sum(value * value for value in lengths)
                if area <= 0.0 or denominator <= 0.0:
                    raise ValueError("Gmsh produced a degenerate surface triangle")
                qualities.append(4.0 * math.sqrt(3.0) * area / denominator)
                edge_lengths.extend(lengths)
                for point in (p0, p1, p2):
                    wall_residuals.append(cylinder_residual(point)[0])
                triangle_count += 1

    surface_tags = [int(tag) for _, tag in gmsh.model.getEntities(2)]
    curve_surfaces: dict[int, set[int]] = {}
    for surface_tag in surface_tags:
        for dimension, curve_tag in gmsh.model.getBoundary(
            [(2, surface_tag)], combined=False, oriented=False, recursive=False
        ):
            if int(dimension) == 1:
                curve_surfaces.setdefault(int(curve_tag), set()).add(surface_tag)

    intersection_curve_residuals: list[float] = []
    intersection_curve_node_count = 0
    for curve_tag, adjacent_surfaces in curve_surfaces.items():
        if len(adjacent_surfaces) < 2:
            continue
        curve_nodes, curve_coordinates, _ = gmsh.model.mesh.getNodes(
            1, curve_tag, includeBoundary=True
        )
        local_residuals = []
        for index, _node_tag in enumerate(curve_nodes):
            point = tuple(
                float(value)
                for value in curve_coordinates[3 * index:3 * index + 3]
            )
            _, main, branch = cylinder_residual(point)
            local_residuals.append(max(main, branch))
        if not local_residuals:
            continue
        tolerance = 0.1 * max(edge_lengths, default=0.0)
        if _percentile(local_residuals, 0.95) <= max(tolerance, 1.0e-6):
            intersection_curve_residuals.extend(local_residuals)
            intersection_curve_node_count += len(local_residuals)

    return {
        "node_count": len(points),
        "surface_patch_count": len(surface_tags),
        "surface_triangle_count": triangle_count,
        "triangle_quality": {
            "minimum": min(qualities) if qualities else None,
            "p05": _percentile(qualities, 0.05),
            "mean": statistics.fmean(qualities) if qualities else None,
        },
        "edge_length": {
            "minimum": min(edge_lengths) if edge_lengths else None,
            "median": statistics.median(edge_lengths) if edge_lengths else None,
            "p95": _percentile(edge_lengths, 0.95),
            "maximum": max(edge_lengths) if edge_lengths else None,
        },
        "analytic_wall_distance": {
            "maximum": max(wall_residuals) if wall_residuals else None,
            "p95": _percentile(wall_residuals, 0.95),
        },
        "analytic_intersection_curve": {
            "node_count": intersection_curve_node_count,
            "maximum_deviation": (
                max(intersection_curve_residuals)
                if intersection_curve_residuals else None
            ),
            "p95_deviation": _percentile(intersection_curve_residuals, 0.95),
        },
    }


def remesh_wall_surface(
    stl: Path, output: Path, target_size: float,
    force_parametrizable_patches: bool, angle_degrees: float,
    curve_angle_degrees: float,
    main_radius: float = 0.5, branch_radius: float = 0.5,
    length_units: str = "mm",
) -> dict:
    import gmsh

    route_name = (
        "force_parametrizable_patches"
        if force_parametrizable_patches else "classifier_default"
    )
    started = time.monotonic()
    report = {
        "route": route_name,
        "status": "FAIL",
        "input_stl": str(stl),
        "target_mesh_size": target_size,
        "length_units": length_units,
        "classification_angle_degrees": angle_degrees,
        "curve_angle_degrees": curve_angle_degrees,
        "force_parametrizable_patches": force_parametrizable_patches,
        "analytic_geometry": {
            "units": length_units,
            "main_radius": main_radius,
            "branch_radius": branch_radius,
        },
    }
    initialized = False
    logging = False
    output.parent.mkdir(parents=True, exist_ok=True)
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
        from grid.stl_to_gmsh.remesh_sparse_surface import audit_stl_surface_topology
        source_topology = audit_stl_surface_topology(stl)
        if source_topology["face_component_count"] != 1:
            raise ValueError("Source circular tee wall must be one connected component")
        if source_topology["boundary_component_count"] != 3:
            raise ValueError(
                "Source circular tee wall must have exactly three port loops; "
                f"found {source_topology['boundary_component_count']}"
            )
        if not source_topology["boundary_is_closed_loops"]:
            raise ValueError("Source circular tee wall has branched or open boundary chains")
        if source_topology["nonmanifold_edge_count"] or source_topology["duplicate_triangle_count"]:
            raise ValueError(f"Source circular tee wall is not a clean manifold: {source_topology}")
        report["source_wall_topology"] = source_topology
        gmsh.open(str(stl))
        gmsh.model.mesh.classifySurfaces(
            math.radians(angle_degrees),
            boundary=True,
            forReparametrization=force_parametrizable_patches,
            curveAngle=math.radians(curve_angle_degrees),
        )
        gmsh.model.mesh.createGeometry()
        gmsh.model.mesh.generate(2)
        metrics = triangle_metrics(gmsh, main_radius, branch_radius)
        if metrics["surface_triangle_count"] <= 0:
            raise ValueError("Gmsh generated no wall triangles")
        if force_parametrizable_patches and metrics["surface_patch_count"] < 2:
            raise ValueError(
                "Forced parametrizable-patch route produced fewer than two wall patches"
            )
        # Record analytic intersection-curve nodes for every method. The
        # known-good baseline contract requires these nodes; candidate routes
        # retain the metric for side-by-side diagnosis without inheriting the
        # baseline's acceptance rule.
        output.parent.mkdir(parents=True, exist_ok=True)
        gmsh.write(str(output))
        report.update({
            "status": "PASS",
            "mesh": str(output),
            "mesh_metrics": metrics,
        })
        output_stl = output.with_suffix(".stl")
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
        report["surface_stl"] = str(output_stl)
        report["wall_topology"] = topology_audit
        # Compare the source and remeshed STL with the same geometric
        # statistics reader. This isolates the effect of reparametrization
        # and remeshing from differences in the in-memory Gmsh API data.
        from grid.stl_to_gmsh.remesh_sparse_surface import read_stl_surface_statistics
        source_statistics = read_stl_surface_statistics(stl, target_size)
        remeshed_statistics = read_stl_surface_statistics(output_stl, target_size)
        source_cv = source_statistics["edge_length"]["coefficient_of_variation"]
        remeshed_cv = remeshed_statistics["edge_length"]["coefficient_of_variation"]
        report["surface_uniformity_comparison"] = {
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
        }
    except Exception as error:
        report["status"] = "FAIL"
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
    report_path = output.with_suffix(".report.json")
    report["report"] = str(report_path)
    report_path.write_text(
        json.dumps(report, indent=2, sort_keys=True) + "\n",
        encoding="utf-8",
    )
    return report
