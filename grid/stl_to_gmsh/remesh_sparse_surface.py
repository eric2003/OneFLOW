"""Gmsh-driven remeshing of sparse planar STL surfaces.

The input STL is treated as discrete geometry. Gmsh classifies its facets,
creates parametrizable discrete surfaces, and generates a new 2-D mesh.
No application-side triangle subdivision is performed.
"""
from __future__ import annotations

import argparse
import importlib.util
import json
import math
import shutil
import subprocess
import sys
from pathlib import Path

REPOSITORY_ROOT = Path(__file__).resolve().parents[2]
if str(REPOSITORY_ROOT) not in sys.path:
    sys.path.insert(0, str(REPOSITORY_ROOT))
from oneflow_python_runtime import configure_python_runtime
configure_python_runtime()


def write_two_triangle_rectangle(path: Path, width: float = 10.0, height: float = 4.0) -> None:
    """Write a minimal ASCII STL rectangle consisting of exactly two facets."""
    if not (math.isfinite(width) and math.isfinite(height) and width > 0 and height > 0):
        raise ValueError("Rectangle width and height must be finite and positive.")
    a, b, c, d = (0.0, 0.0, 0.0), (width, 0.0, 0.0), (width, height, 0.0), (0.0, height, 0.0)
    triangles = ((a, b, c), (a, c, d))
    lines = ["solid sparse_rectangle"]
    for tri in triangles:
        lines += ["  facet normal 0 0 1", "    outer loop"]
        lines += [f"      vertex {p[0]:.17g} {p[1]:.17g} {p[2]:.17g}" for p in tri]
        lines += ["    endloop", "  endfacet"]
    lines.append("endsolid sparse_rectangle")
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text("\n".join(lines) + "\n", encoding="ascii")



CASE_CHOICES = (
    ("two_triangle_rectangle", "Two-triangle rectangle", "10 x 4 rectangle with two facets."),
    ("radial_fan_rectangle", "Radial fan / non-uniform boundary", "Centre fan with uneven boundary spacing."),
    ("jittered_rectangle", "Jittered non-uniform rectangle", "Irregular interior nodes, fixed rectangular boundary."),
    ("skewed_rectangle", "Highly skewed / stretched triangles", "Strongly graded rows and columns."),
    ("circular_tee_intersection_wall", "Circular T-junction intersecting-cylinder wall", "Analytic shared cylinder-intersection curve; wall-only STL with three open port boundaries."),
)


def _write_triangles(path: Path, triangles) -> None:
    lines = ["solid remesh_fixture"]
    for triangle in triangles:
        lines.extend(["  facet normal 0 0 1", "    outer loop"])
        lines.extend(f"      vertex {p[0]:.17g} {p[1]:.17g} {p[2]:.17g}" for p in triangle)
        lines.extend(["    endloop", "  endfacet"])
    lines.append("endsolid remesh_fixture")
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text("\n".join(lines) + "\n", encoding="ascii")


def write_radial_fan_rectangle(path: Path, width: float = 10.0, height: float = 4.0) -> None:
    if not (math.isfinite(width) and math.isfinite(height) and width > 0 and height > 0):
        raise ValueError("Rectangle dimensions must be finite and positive.")
    fractions = [0.0, 0.015, 0.035, 0.08, 0.16, 0.31, 0.52, 0.78, 1.0]
    boundary = []
    boundary.extend((width * t, 0.0, 0.0) for t in fractions[:-1])
    boundary.extend((width, height * t, 0.0) for t in fractions[:-1])
    boundary.extend((width * (1.0 - t), height, 0.0) for t in fractions[:-1])
    boundary.extend((0.0, height * (1.0 - t), 0.0) for t in fractions[:-1])
    center = (width * 0.47, height * 0.53, 0.0)
    _write_triangles(path, [(center, boundary[i], boundary[(i + 1) % len(boundary)])
                            for i in range(len(boundary))])


def write_jittered_rectangle(path: Path, width: float = 10.0, height: float = 4.0) -> None:
    import random
    rng = random.Random(20261202)
    nx, ny = 12, 6
    points = {}
    for j in range(ny + 1):
        for i in range(nx + 1):
            x, y = width * i / nx, height * j / ny
            if 0 < i < nx and 0 < j < ny:
                x += rng.uniform(-0.28, 0.28) * width / nx
                y += rng.uniform(-0.28, 0.28) * height / ny
            points[(i, j)] = (x, y, 0.0)
    triangles = []
    for j in range(ny):
        for i in range(nx):
            a, b = points[(i, j)], points[(i + 1, j)]
            c, d = points[(i + 1, j + 1)], points[(i, j + 1)]
            triangles.extend(((a, b, d), (b, c, d)) if (i + j) % 2 else ((a, b, c), (a, c, d)))
    _write_triangles(path, triangles)


def write_skewed_rectangle(path: Path, width: float = 10.0, height: float = 4.0) -> None:
    xs = [0.0, 0.012, 0.025, 0.05, 0.10, 0.20, 0.38, 0.60, 0.78, 0.90, 0.97, 1.0]
    ys = [0.0, 0.015, 0.04, 0.10, 0.24, 0.50, 0.76, 0.90, 0.96, 1.0]
    points = {(i, j): (width * x, height * y, 0.0)
              for j, y in enumerate(ys) for i, x in enumerate(xs)}
    triangles = []
    for j in range(len(ys) - 1):
        for i in range(len(xs) - 1):
            a, b = points[(i, j)], points[(i + 1, j)]
            c, d = points[(i + 1, j + 1)], points[(i, j + 1)]
            triangles.extend(((a, b, c), (a, c, d)))
    _write_triangles(path, triangles)



CIRCULAR_TEE_WALL_SOURCE_EDGE_LENGTH = 0.12


def write_circular_tee_intersection_wall(path: Path) -> None:
    """Generate the analytic T-junction wall STL as a remeshing input fixture.

    Only the cylindrical wall is passed to the standalone surface remesher.
    The three port caps are deliberately excluded: this is a 2-D wall-mesh
    exercise, not a closed-shell or volume-meshing workflow.
    """
    generator_path = (
        Path(__file__).resolve().parent / "3d" / "pipe_tee" / "circular_duct"
        / "geometry" / "python" / "generate_circular_tee_reference.py"
    )
    spec = importlib.util.spec_from_file_location(
        "oneflow_surface_remesh_circular_tee_generator", generator_path
    )
    if spec is None or spec.loader is None:
        raise RuntimeError(f"Cannot load circular T-junction STL generator: {generator_path}")

    # Direct script execution adds grid/stl_to_gmsh, not the repository root,
    # to sys.path. The generator imports shared modules through grid.*.
    repository_root_text = str(Path(__file__).resolve().parents[2])
    inserted_repository_root = repository_root_text not in sys.path
    if inserted_repository_root:
        sys.path.insert(0, repository_root_text)
    try:
        generator = importlib.util.module_from_spec(spec)
        spec.loader.exec_module(generator)
    finally:
        if inserted_repository_root:
            try:
                sys.path.remove(repository_root_text)
            except ValueError:
                pass

    source_case = path.parent / "circular_tee_source_geometry"
    generated = generator.generate_surface(
        source_case, CIRCULAR_TEE_WALL_SOURCE_EDGE_LENGTH,
        "main_left_branch_inlets",
    )
    wall_stl = generated["stl"].with_name("circular_tee_manual.wall.stl")
    if not wall_stl.is_file():
        raise RuntimeError(f"Circular T-junction generator did not create wall STL: {wall_stl}")
    path.parent.mkdir(parents=True, exist_ok=True)
    shutil.copyfile(wall_stl, path)
    geometry_manifest = generated["geometry_manifest"]
    metadata = {
        "schema": "oneflow.stl-surface-remesh-fixture",
        "version": 1,
        "case": "circular_tee_intersection_wall",
        "source_edge_length": CIRCULAR_TEE_WALL_SOURCE_EDGE_LENGTH,
        "source_wall_stl": str(wall_stl.resolve()),
        "source_geometry_manifest": str(geometry_manifest.resolve()),
        "source_region_manifest": str(generated["region_manifest"].resolve()),
        "source_surface_topology": generated["topology"],
        "source_discretization": generated["discretization"],
        "scope": "wall_only_surface_remeshing; three port boundaries remain open",
    }
    path.with_suffix(".fixture.json").write_text(
        json.dumps(metadata, indent=2, sort_keys=True) + "\n", encoding="utf-8"
    )


CASE_WRITERS = {
    "two_triangle_rectangle": write_two_triangle_rectangle,
    "radial_fan_rectangle": write_radial_fan_rectangle,
    "jittered_rectangle": write_jittered_rectangle,
    "skewed_rectangle": write_skewed_rectangle,
    "circular_tee_intersection_wall": write_circular_tee_intersection_wall,
}

def write_geo(input_stl: Path, output_msh: Path, geo_path: Path, mesh_size: float,
              min_size: float | None = None, max_size: float | None = None,
              output_stl: Path | None = None, msh_version: str = "4.1") -> None:
    if msh_version not in {"4.1", "2.2"}:
        raise ValueError("MSH version must be 4.1 (default) or 2.2 (compatibility fallback).")
    if not math.isfinite(mesh_size) or mesh_size <= 0:
        raise ValueError("Mesh size must be a finite positive number.")
    lo = mesh_size if min_size is None else min_size
    hi = mesh_size if max_size is None else max_size
    if not (math.isfinite(lo) and math.isfinite(hi) and 0 < lo <= hi):
        raise ValueError("Mesh size bounds must satisfy 0 < min <= max.")
    def quote(p: Path) -> str:
        return p.resolve().as_posix().replace('"', '\\"')
    geo = f'''// Generated by OneFLOW sparse STL surface remeshing.
Merge "{quote(input_stl)}";
Mesh.MeshSizeMin = {lo:.17g};
Mesh.MeshSizeMax = {hi:.17g};
Mesh.MeshSizeFromPoints = 1;
Mesh.MeshSizeFromCurvature = 0;
Mesh.MeshSizeExtendFromBoundary = 1;
Mesh.Algorithm = 6;
Mesh.MshFileVersion = {msh_version};
Mesh.Binary = 0;
ClassifySurfaces{{Pi/4, 1, 1, Pi}};
CreateGeometry;
Mesh 2;
Save "{quote(output_msh)}";
{f'Save "{quote(output_stl)}";' if output_stl is not None else ''}
'''
    geo_path.parent.mkdir(parents=True, exist_ok=True)
    geo_path.write_text(geo, encoding="utf-8")



def _percentile(values: list[float], fraction: float) -> float:
    ordered = sorted(values)
    if not ordered:
        raise ValueError("Cannot calculate statistics for an empty value set.")
    position = (len(ordered) - 1) * fraction
    lower = int(math.floor(position))
    upper = int(math.ceil(position))
    weight = position - lower
    return ordered[lower] * (1.0 - weight) + ordered[upper] * weight


def _spatial_edge_diagnostics(triangles, reference_length: float | None = None) -> dict:
    """Locate short-edge concentrations in deterministic 4x4x4 bbox bins.

    Edges are deduplicated by endpoint coordinates. Bins are diagnostic
    locations, not geometric patches or intersection-curve classifications.
    """
    points = [point for triangle in triangles for point in triangle]
    if not points:
        raise ValueError("Cannot diagnose an empty triangle surface.")
    bounds = [(min(point[axis] for point in points), max(point[axis] for point in points))
              for axis in range(3)]
    spans = [high - low for low, high in bounds]
    divisions = 4
    cells = {}
    edges = []
    seen_edges = set()
    for triangle in triangles:
        for start, end in ((triangle[0], triangle[1]), (triangle[1], triangle[2]),
                           (triangle[2], triangle[0])):
            key = tuple(sorted((tuple(start), tuple(end))))
            if key in seen_edges:
                continue
            seen_edges.add(key)
            length = math.dist(start, end)
            midpoint = tuple((start[axis] + end[axis]) * 0.5 for axis in range(3))
            cell = tuple(
                min(divisions - 1, max(0, int((midpoint[axis] - bounds[axis][0])
                    / spans[axis] * divisions))) if spans[axis] > 0 else 0
                for axis in range(3)
            )
            cells.setdefault(cell, []).append(length)
            edges.append((length, midpoint))
    reports = []
    for cell, lengths in cells.items():
        cell_bounds = [[
            bounds[axis][0] + spans[axis] * cell[axis] / divisions,
            bounds[axis][0] + spans[axis] * (cell[axis] + 1) / divisions,
        ] for axis in range(3)]
        reports.append({
            "cell": list(cell), "bounds": cell_bounds, "edge_count": len(lengths),
            "min": min(lengths), "p05": _percentile(lengths, 0.05),
            "median": _percentile(lengths, 0.50),
            "mean": sum(lengths) / len(lengths), "max": max(lengths),
        })
    reports.sort(key=lambda item: (item["mean"], item["min"]))
    ordered = sorted(edges, key=lambda item: item[0])
    factors = (0.5, 0.75, 1.0, 1.25)
    return {
        "method": "unique-edge-midpoint 4x4x4 bounding-box bins",
        "reference_length": reference_length,
        "unique_edge_count": len(edges),
        "edge_length_bands": {
            "below_%g_reference" % factor: {
                "count": sum(length < factor * reference_length for length, _ in edges),
                "fraction": sum(length < factor * reference_length for length, _ in edges)
                / len(edges),
            } for factor in factors
        } if reference_length else None,
        "shortest_edges": [
            {"length": length, "midpoint": list(midpoint)}
            for length, midpoint in ordered[:10]
        ],
        "densest_spatial_cells": reports[:8],
        "occupied_spatial_cell_count": len(reports),
    }

def read_msh_surface_statistics(path: Path, reference_length: float | None = None) -> dict:
    """Read first-order surface triangles from ASCII Gmsh MSH 2.x or 4.x."""
    lines = path.read_text(encoding="utf-8", errors="replace").splitlines()
    try:
        format_start = lines.index("$MeshFormat")
        version = float(lines[format_start + 1].split()[0])
        if version >= 4.0:
            node_start = lines.index("$Nodes")
            node_header = [int(value) for value in lines[node_start + 1].split()]
            block_count, node_count = node_header[:2]
            cursor = node_start + 2
            nodes = {}
            for _ in range(block_count):
                entity_dim, entity_tag, parametric, block_nodes = (
                    int(value) for value in lines[cursor].split()
                )
                cursor += 1
                tags = []
                while len(tags) < block_nodes:
                    tags.extend(int(value) for value in lines[cursor].split())
                    cursor += 1
                for tag in tags:
                    coordinates = [float(value) for value in lines[cursor].split()]
                    cursor += 1
                    if len(coordinates) < 3:
                        raise ValueError("Incomplete MSH 4.x node coordinates")
                    nodes[tag] = tuple(coordinates[:3])
            if len(nodes) != node_count:
                raise ValueError(
                    f"MSH node count mismatch: header={node_count}, parsed={len(nodes)}"
                )

            element_start = lines.index("$Elements")
            element_header = [int(value) for value in lines[element_start + 1].split()]
            element_blocks, element_count = element_header[:2]
            cursor = element_start + 2
            triangles = []
            for _ in range(element_blocks):
                entity_dim, entity_tag, element_type, block_elements = (
                    int(value) for value in lines[cursor].split()
                )
                cursor += 1
                for _ in range(block_elements):
                    fields = [int(value) for value in lines[cursor].split()]
                    cursor += 1
                    if element_type == 2 and len(fields) >= 4:
                        triangles.append(fields[1:4])
        else:
            node_start = lines.index("$Nodes")
            node_count = int(lines[node_start + 1])
            nodes = {}
            for line in lines[node_start + 2:node_start + 2 + node_count]:
                tag, x, y, z = line.split()[:4]
                nodes[int(tag)] = (float(x), float(y), float(z))
            element_start = lines.index("$Elements")
            element_count = int(lines[element_start + 1])
            triangles = []
            for line in lines[element_start + 2:element_start + 2 + element_count]:
                fields = [int(value) for value in line.split()]
                if len(fields) < 4:
                    continue
                element_type, tag_count = fields[1], fields[2]
                if element_type == 2:
                    vertex_tags = fields[3 + tag_count:6 + tag_count]
                    if len(vertex_tags) == 3:
                        triangles.append(vertex_tags)
    except (ValueError, IndexError) as error:
        raise ValueError(f"Expected an ASCII Gmsh MSH 2.x or 4.x mesh in {path}") from error

    edge_lengths: list[float] = []
    qualities: list[float] = []
    coordinate_triangles = []
    total_area = 0.0
    for vertex_tags in triangles:
        if any(tag not in nodes for tag in vertex_tags):
            continue
        a, b, c = (nodes[tag] for tag in vertex_tags)
        coordinate_triangles.append((a, b, c))
        lengths = [math.dist(a, b), math.dist(b, c), math.dist(c, a)]
        cross = (
            (b[1] - a[1]) * (c[2] - a[2]) - (b[2] - a[2]) * (c[1] - a[1]),
            (b[2] - a[2]) * (c[0] - a[0]) - (b[0] - a[0]) * (c[2] - a[2]),
            (b[0] - a[0]) * (c[1] - a[1]) - (b[1] - a[1]) * (c[0] - a[0]),
        )
        area = 0.5 * math.sqrt(sum(component * component for component in cross))
        denominator = sum(length * length for length in lengths)
        qualities.append(
            4.0 * math.sqrt(3.0) * area / denominator
            if area > 0 and denominator > 0 else 0.0
        )
        edge_lengths.extend(lengths)
        total_area += area

    if not qualities or not edge_lengths:
        raise ValueError(f"No first-order triangular surface elements found in {path}")
    mean_length = sum(edge_lengths) / len(edge_lengths)
    variance = sum((value - mean_length) ** 2 for value in edge_lengths) / len(edge_lengths)
    return {
        "node_count": len(nodes),
        "triangle_count": len(qualities),
        "surface_area": total_area,
        "edge_length": {
            "min": min(edge_lengths),
            "p05": _percentile(edge_lengths, 0.05),
            "median": _percentile(edge_lengths, 0.50),
            "mean": mean_length,
            "p95": _percentile(edge_lengths, 0.95),
            "max": max(edge_lengths),
            "coefficient_of_variation": math.sqrt(variance) / mean_length if mean_length else 0.0,
        },
        "spatial_distribution": _spatial_edge_diagnostics(coordinate_triangles, reference_length),
        "triangle_quality": {
            "min": min(qualities),
            "p05": _percentile(qualities, 0.05),
            "mean": sum(qualities) / len(qualities),
            "max": max(qualities),
            "below_0_2_count": sum(value < 0.2 for value in qualities),
        },
    }


# Backward-compatible name for callers that previously used the MSH 2-only reader.
read_msh2_surface_statistics = read_msh_surface_statistics


def read_stl_surface_statistics(path: Path, reference_length: float | None = None) -> dict:
    """Read ASCII or binary STL triangles and summarize input mesh quality."""
    import struct

    raw = path.read_bytes()
    triangles = []
    if len(raw) >= 84:
        count = struct.unpack_from("<I", raw, 80)[0]
        if 84 + count * 50 == len(raw):
            for index in range(count):
                values = struct.unpack_from("<12fH", raw, 84 + index * 50)
                vertices = values[3:12]
                triangles.append((
                    (vertices[0], vertices[1], vertices[2]),
                    (vertices[3], vertices[4], vertices[5]),
                    (vertices[6], vertices[7], vertices[8]),
                ))
    if not triangles:
        try:
            text = raw.decode("utf-8-sig")
        except UnicodeDecodeError as error:
            raise ValueError(f"Unsupported STL encoding: {path}") from error
        vertices = []
        for line in text.splitlines():
            fields = line.strip().split()
            if fields and fields[0].lower() == "vertex" and len(fields) == 4:
                vertices.append(tuple(float(value) for value in fields[1:4]))
        if not vertices or len(vertices) % 3:
            raise ValueError(f"Could not parse triangle vertices from STL: {path}")
        triangles = [
            (vertices[index], vertices[index + 1], vertices[index + 2])
            for index in range(0, len(vertices), 3)
        ]

    edge_lengths = []
    qualities = []
    total_area = 0.0
    for a, b, c in triangles:
        lengths = [math.dist(a, b), math.dist(b, c), math.dist(c, a)]
        cross = (
            (b[1] - a[1]) * (c[2] - a[2]) - (b[2] - a[2]) * (c[1] - a[1]),
            (b[2] - a[2]) * (c[0] - a[0]) - (b[0] - a[0]) * (c[2] - a[2]),
            (b[0] - a[0]) * (c[1] - a[1]) - (b[1] - a[1]) * (c[0] - a[0]),
        )
        area = 0.5 * math.sqrt(sum(value * value for value in cross))
        denominator = sum(value * value for value in lengths)
        qualities.append(
            4.0 * math.sqrt(3.0) * area / denominator if area > 0 and denominator > 0 else 0.0
        )
        edge_lengths.extend(lengths)
        total_area += area
    mean_length = sum(edge_lengths) / len(edge_lengths)
    variance = sum((value - mean_length) ** 2 for value in edge_lengths) / len(edge_lengths)
    return {
        "triangle_count": len(triangles),
        "surface_area": total_area,
        "edge_length": {
            "min": min(edge_lengths),
            "p05": _percentile(edge_lengths, 0.05),
            "median": _percentile(edge_lengths, 0.50),
            "mean": mean_length,
            "p95": _percentile(edge_lengths, 0.95),
            "max": max(edge_lengths),
            "coefficient_of_variation": math.sqrt(variance) / mean_length if mean_length else 0.0,
        },
        "spatial_distribution": _spatial_edge_diagnostics(triangles, reference_length),
        "triangle_quality": {
            "min": min(qualities),
            "p05": _percentile(qualities, 0.05),
            "mean": sum(qualities) / len(qualities),
            "max": max(qualities),
            "below_0_2_count": sum(value < 0.2 for value in qualities),
        },
    }


def audit_stl_surface_topology(path: Path) -> dict:
    """Audit STL triangle-soup topology after conservative coordinate welding."""
    import struct
    raw = path.read_bytes()
    triangles = []
    if len(raw) >= 84:
        count = struct.unpack_from("<I", raw, 80)[0]
        if 84 + count * 50 == len(raw):
            for i in range(count):
                v = struct.unpack_from("<12fH", raw, 84 + i * 50)[3:12]
                triangles.append((tuple(v[0:3]), tuple(v[3:6]), tuple(v[6:9])))
    if not triangles:
        vertices = []
        for line in raw.decode("utf-8-sig").splitlines():
            fields = line.strip().split()
            if fields and fields[0].lower() == "vertex" and len(fields) == 4:
                vertices.append(tuple(float(x) for x in fields[1:4]))
        if not vertices or len(vertices) % 3:
            raise ValueError(f"Cannot parse STL triangles: {path}")
        triangles = [tuple(vertices[i:i + 3]) for i in range(0, len(vertices), 3)]
    points = [p for tri in triangles for p in tri]
    spans = [max(p[a] for p in points) - min(p[a] for p in points) for a in range(3)]
    diagonal = math.sqrt(sum(x*x for x in spans))
    tol = max(diagonal * 1.0e-8, 1.0e-10)
    vid = lambda p: tuple(int(round(x / tol)) for x in p)
    edge_uses, face_keys = {}, set()
    duplicate_count = 0
    for index, tri in enumerate(triangles):
        ids = tuple(vid(p) for p in tri)
        if len(set(ids)) != 3:
            raise ValueError("STL has degenerate triangles after coordinate welding")
        key = tuple(sorted(ids))
        duplicate_count += key in face_keys
        face_keys.add(key)
        for a, b in ((ids[0], ids[1]), (ids[1], ids[2]), (ids[2], ids[0])):
            edge_uses.setdefault(tuple(sorted((a, b))), []).append(index)
    boundary = [edge for edge, uses in edge_uses.items() if len(uses) == 1]
    nonmanifold = sum(len(uses) > 2 for uses in edge_uses.values())
    adjacency = {}
    for a, b in boundary:
        adjacency.setdefault(a, set()).add(b)
        adjacency.setdefault(b, set()).add(a)
    visited, boundary_components = set(), 0
    for start in adjacency:
        if start not in visited:
            boundary_components += 1
            stack = [start]
            visited.add(start)
            while stack:
                for neighbor in adjacency[stack.pop()]:
                    if neighbor not in visited:
                        visited.add(neighbor)
                        stack.append(neighbor)
    face_adjacency = [[] for _ in triangles]
    for uses in edge_uses.values():
        if len(uses) == 2:
            a, b = uses
            face_adjacency[a].append(b)
            face_adjacency[b].append(a)
    visited_faces, face_components = set(), 0
    for start in range(len(triangles)):
        if start not in visited_faces:
            face_components += 1
            stack = [start]
            visited_faces.add(start)
            while stack:
                for neighbor in face_adjacency[stack.pop()]:
                    if neighbor not in visited_faces:
                        visited_faces.add(neighbor)
                        stack.append(neighbor)
    degrees = [len(v) for v in adjacency.values()]
    return {
        "triangle_count": len(triangles), "unique_vertex_count": len({vid(p) for p in points}),
        "edge_count": len(edge_uses), "boundary_edge_count": len(boundary),
        "boundary_component_count": boundary_components,
        "boundary_vertex_degree_histogram": {str(d): degrees.count(d) for d in sorted(set(degrees))},
        "nonmanifold_edge_count": nonmanifold, "duplicate_triangle_count": duplicate_count,
        "face_component_count": face_components, "weld_tolerance": tol,
        "boundary_is_closed_loops": bool(boundary) and all(d == 2 for d in degrees),
    }


def validate_wall_remesh_topology(input_stl: Path, output_stl: Path) -> dict:
    """Require a connected manifold wall and preserve its intended port loops."""
    source = audit_stl_surface_topology(input_stl)
    output = audit_stl_surface_topology(output_stl)
    if source["boundary_component_count"] != 3:
        raise RuntimeError(
            "Circular tee wall input must have exactly three port boundary loops; "
            f"found {source['boundary_component_count']}"
        )
    for label, audit in (("input", source), ("output", output)):
        if audit["nonmanifold_edge_count"] or audit["duplicate_triangle_count"]:
            raise RuntimeError(f"{label} STL has non-manifold or duplicate triangles: {audit}")
        if audit["face_component_count"] != 1:
            raise RuntimeError(f"{label} STL has {audit['face_component_count']} disconnected components")
        if audit["boundary_edge_count"] and not audit["boundary_is_closed_loops"]:
            raise RuntimeError(f"{label} STL has branched/open boundary chains: {audit}")
    if output["boundary_component_count"] != source["boundary_component_count"]:
        raise RuntimeError(
            "Remeshing changed open-port boundary loop count: "
            f"{source['boundary_component_count']} -> {output['boundary_component_count']}"
        )
    return {"status": "PASS", "expected_open_boundaries": source["boundary_component_count"],
            "input": source, "output": output}



def run(input_stl: Path, output_dir: Path, gmsh: str, mesh_size: float,
        min_size: float | None = None, max_size: float | None = None,
        msh_version: str = "4.1") -> dict:
    executable = shutil.which(gmsh) if not Path(gmsh).is_file() else str(Path(gmsh))
    if not executable:
        raise FileNotFoundError(f"Gmsh executable not found: {gmsh}")
    if not input_stl.is_file():
        raise FileNotFoundError(f"Input STL does not exist: {input_stl}")
    output_dir.mkdir(parents=True, exist_ok=True)
    stem = input_stl.stem + "_remeshed"
    geo_path = output_dir / f"{stem}.geo"
    msh_path = output_dir / f"{stem}.msh"
    stl_path = output_dir / f"{stem}.stl"
    log_path = output_dir / f"{stem}.log"
    write_geo(input_stl, msh_path, geo_path, mesh_size, min_size, max_size,
              output_stl=stl_path, msh_version=msh_version)
    # The .geo script owns both output formats. CLI -format applies globally and
    # can override the format of Save commands, even when a file has an .msh suffix.
    # The GEO script contains Mesh 2 and Save commands. Gmsh's
    # -parse_and_exit mode executes those commands and exits without opening
    # the interactive GUI, including on headless CI workers.
    command = [executable, str(geo_path), "-parse_and_exit"]
    completed = subprocess.run(command, cwd=output_dir, capture_output=True, text=True, timeout=300)
    log = (completed.stdout or "") + (completed.stderr or "")
    log_path.write_text(log, encoding="utf-8")
    if completed.returncode != 0 or not msh_path.is_file() or not stl_path.is_file():
        raise RuntimeError(
            f"Gmsh remeshing failed (exit {completed.returncode}). See {log_path}.\n{log[-4000:]}"
        )
    input_statistics = read_stl_surface_statistics(input_stl, mesh_size)
    statistics = read_msh_surface_statistics(msh_path, mesh_size)
    output_stl_statistics = read_stl_surface_statistics(stl_path, mesh_size)
    input_area = input_statistics["surface_area"]
    output_area = statistics["surface_area"]
    output_stl_area = output_stl_statistics["surface_area"]
    output_area_roundtrip_error = (
        abs(output_stl_area - output_area) / output_area if output_area else None
    )
    if output_stl_statistics["triangle_count"] != statistics["triangle_count"]:
        raise RuntimeError(
            "Gmsh MSH/STL export mismatch: "
            f"{statistics['triangle_count']} MSH triangles versus "
            f"{output_stl_statistics['triangle_count']} STL triangles"
        )
    if output_area_roundtrip_error is None or output_area_roundtrip_error > 1.0e-5:
        raise RuntimeError(
            "Gmsh MSH/STL export geometry mismatch: relative surface-area "
            f"error {output_area_roundtrip_error!r} exceeds 1e-5"
        )
    topology_report = None
    fixture_path = input_stl.with_suffix(".fixture.json")
    if fixture_path.is_file():
        fixture = json.loads(fixture_path.read_text(encoding="utf-8"))
        if fixture.get("case") == "circular_tee_intersection_wall":
            topology_report = validate_wall_remesh_topology(input_stl, stl_path)

    report = {
        "status": "PASS", "input_stl": str(input_stl.resolve()),
        "output_stl": str(stl_path.resolve()), "output_msh": str(msh_path.resolve()),
        "geo": str(geo_path.resolve()), "log": str(log_path.resolve()),
        "mesh_size": mesh_size, "min_size": min_size or mesh_size,
        "max_size": max_size or mesh_size, "msh_format_version": msh_version,
        "command": command,
        "method": "Gmsh ClassifySurfaces + CreateGeometry + Mesh 2",
        "application_side_triangle_subdivision": False,
        "input_mesh_statistics": input_statistics,
        "mesh_statistics": statistics,
        "output_stl_statistics": output_stl_statistics,
        "topology_audit": topology_report,
        "output_consistency": {
            "msh_stl_triangle_count_equal": True,
            "surface_area_relative_error": output_area_roundtrip_error,
            "surface_area_relative_error_tolerance": 1.0e-5,
        },
        "comparison": {
            "surface_area_relative_error": (
                abs(output_area - input_area) / input_area if input_area else None
            ),
            "edge_length_cv_change": (
                statistics["edge_length"]["coefficient_of_variation"]
                - input_statistics["edge_length"]["coefficient_of_variation"]
            ),
            "mean_triangle_quality_change": (
                statistics["triangle_quality"]["mean"]
                - input_statistics["triangle_quality"]["mean"]
            ),
        },
    }
    (output_dir / f"{stem}.report.json").write_text(
        json.dumps(report, indent=2), encoding="utf-8"
    )
    return report


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input", type=Path)
    parser.add_argument("--output-dir", type=Path, required=True)
    parser.add_argument("--gmsh", default="gmsh")
    parser.add_argument("--mesh-size", type=float, default=0.5)
    parser.add_argument("--min-size", type=float)
    parser.add_argument("--max-size", type=float)
    parser.add_argument(
        "--msh-version", choices=("4.1", "2.2"), default="4.1",
        help="MSH output version (default: 4.1; use 2.2 only for legacy compatibility).",
    )
    parser.add_argument("--create-demo", action="store_true",
                        help="Create a 10 x 4 rectangle STL containing exactly two triangles.")
    parser.add_argument("--case", choices=tuple(CASE_WRITERS),
                        help="Create and remesh one built-in irregular-surface test case.")
    args = parser.parse_args()
    source = args.input
    if args.case:
        source = args.output_dir / "input.stl"
        CASE_WRITERS[args.case](source)
    elif args.create_demo:
        source = args.output_dir / "sparse_rectangle_two_triangles.stl"
        write_two_triangle_rectangle(source)
    if source is None:
        parser.error("Provide --input, --case, or --create-demo.")
    try:
        print(json.dumps(run(source, args.output_dir, args.gmsh, args.mesh_size,
                             args.min_size, args.max_size, args.msh_version), indent=2))
    except (OSError, ValueError, RuntimeError, subprocess.TimeoutExpired) as error:
        parser.exit(1, f"ERROR: {error}\n")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
