#!/usr/bin/env python3
"""Build the square-duct T-junction with OCC and optionally export its surface."""
from __future__ import annotations

import hashlib
import json
import math
import struct
import subprocess
from pathlib import Path

from grid.stl_to_gmsh.region_surface_patches import group_coplanar_connected_triangles

OPERATING_MODES = {
    "main_left_branch_inlets": {
        "main_left": ("inflow", "main_left_inflow"),
        "main_right": ("outflow", "main_right_outflow"),
        "branch": ("inflow", "branch_inflow"),
    },
    "main_inlets": {
        "main_left": ("inflow", "main_left_inflow"),
        "main_right": ("inflow", "main_right_inflow"),
        "branch": ("outflow", "branch_outflow"),
    },
    "branch_inlet": {
        "main_left": ("outflow", "main_left_outflow"),
        "main_right": ("outflow", "main_right_outflow"),
        "branch": ("inflow", "branch_inflow"),
    },
}


def physical_port_names(operating_mode: str) -> list[str]:
    """Return the three independent terminal Physical Surface names for a mode."""
    if operating_mode not in OPERATING_MODES:
        raise ValueError(f"Unsupported T-junction operating mode: {operating_mode}")
    return [OPERATING_MODES[operating_mode][port][1]
            for port in ("main_left", "main_right", "branch")]


def expected_physical_groups(operating_mode: str) -> set[tuple[int, str]]:
    return {
        (2, "wall"),
        *((2, name) for name in physical_port_names(operating_mode)),
        (3, "fluid_domain"),
    }


def _sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def geo_text(mesh_size: float, operating_mode: str, *, preserve_ports: bool) -> str:
    if operating_mode not in OPERATING_MODES:
        raise ValueError(f"Unsupported T-junction operating mode: {operating_mode}")
    if not math.isfinite(mesh_size) or mesh_size <= 0:
        raise ValueError("Mesh size must be positive and finite.")
    groups = []
    if preserve_ports:
        groups = [
            'Physical Surface("main_left", 2) = {left[]};',
            'Physical Surface("main_right", 3) = {right[]};',
            'Physical Surface("branch", 4) = {branch[]};',
        ]
    else:
        mapping = OPERATING_MODES[operating_mode]
        selector_arrays = {"main_left": "left", "main_right": "right", "branch": "branch"}
        for tag, port in enumerate(("main_left", "main_right", "branch"), 2):
            _region, name = mapping[port]
            selector = selector_arrays[port]
            groups.append(f'Physical Surface("{name}", {tag}) = {{{selector}[]}};')
    return f"""SetFactory("OpenCASCADE");
Geometry.OCCBooleanPreserveNumbering = 0;
Mesh.MshFileVersion = 2.2;
Mesh.MeshSizeMin = {mesh_size:.12g};
Mesh.MeshSizeMax = {mesh_size:.12g};
Mesh.MeshSizeFromCurvature = 16;
Mesh.MeshSizeExtendFromBoundary = 1;
// Main duct: 4 x 1 x 1 m. Branch: 1 x 1 x 3 m,
// overlapping the main duct by 0.5 m to form one connected fluid volume.
Box(1) = {{-2.0, -0.5, -0.5, 4.0, 1.0, 1.0}};
Box(2) = {{-0.5, -0.5, -0.5, 1.0, 1.0, 3.0}};
fluid[] = BooleanUnion{{ Volume{{1}}; Delete; }}{{ Volume{{2}}; Delete; }};
surfaces[] = Boundary{{ Volume{{fluid[]}}; }};
eps = 1e-7;
left[] = Surface In BoundingBox{{-2-eps,-0.5-eps,-0.5-eps,-2+eps,0.5+eps,0.5+eps}};
right[] = Surface In BoundingBox{{2-eps,-0.5-eps,-0.5-eps,2+eps,0.5+eps,0.5+eps}};
branch[] = Surface In BoundingBox{{-0.5-eps,-0.5-eps,2.5-eps,0.5+eps,0.5+eps,2.5+eps}};
wall[] = surfaces[];
wall[] -= left[];
wall[] -= right[];
wall[] -= branch[];
Physical Surface("wall", 1) = {{wall[]}};
{chr(10).join(groups)}
Physical Volume("fluid_domain", 1) = {{fluid[]}};
"""


def _parse_msh2(path: Path):
    lines = path.read_text(encoding="utf-8").splitlines()
    names = {}
    nodes = {}
    faces = {"wall": [], "main_left": [], "main_right": [], "branch": []}
    i = 0
    while i < len(lines):
        marker = lines[i].strip()
        if marker == "$PhysicalNames":
            count = int(lines[i + 1])
            for line in lines[i + 2:i + 2 + count]:
                dim, tag, name = line.split(maxsplit=2)
                names[(int(dim), int(tag))] = name.strip().strip('"')
            i += count + 3
        elif marker == "$Nodes":
            count = int(lines[i + 1])
            for line in lines[i + 2:i + 2 + count]:
                fields = line.split()
                nodes[int(fields[0])] = tuple(map(float, fields[1:4]))
            i += count + 3
        elif marker == "$Elements":
            count = int(lines[i + 1])
            for line in lines[i + 2:i + 2 + count]:
                fields = list(map(int, line.split()))
                if fields[1] != 2 or fields[2] < 1:
                    continue
                name = names.get((2, fields[3]))
                if name in faces:
                    ids = fields[3 + fields[2]:]
                    if len(ids) != 3:
                        raise ValueError("Expected TRI_3 elements in the OCC surface mesh.")
                    faces[name].append(tuple(ids))
            i += count + 3
        else:
            i += 1
    if not nodes or any(not faces[name] for name in faces):
        raise ValueError(f"OCC surface mesh is missing nodes or port groups: { {k:len(v) for k,v in faces.items()} }")
    return nodes, faces


def _subdivide_surface(nodes: dict, groups: dict, levels: int = 2):
    """Refine every physical surface consistently while preserving shared edges."""
    nodes = dict(nodes)
    groups = {name: list(faces) for name, faces in groups.items()}
    next_id = max(nodes, default=0) + 1
    for _ in range(levels):
        midpoint_ids = {}

        def midpoint(a: int, b: int) -> int:
            nonlocal next_id
            edge = (a, b) if a < b else (b, a)
            if edge not in midpoint_ids:
                pa, pb = nodes[a], nodes[b]
                midpoint_ids[edge] = next_id
                nodes[next_id] = tuple((pa[k] + pb[k]) * 0.5 for k in range(3))
                next_id += 1
            return midpoint_ids[edge]

        refined = {}
        for name, faces in groups.items():
            output = []
            for a, b, c in faces:
                ab = midpoint(a, b)
                bc = midpoint(b, c)
                ca = midpoint(c, a)
                output.extend(((a, ab, ca), (ab, b, bc), (ca, bc, c), (ab, bc, ca)))
            refined[name] = output
        groups = refined
    return nodes, groups


def _write_stl(path: Path, nodes: dict, faces: list[tuple[int, int, int]], label: str) -> None:
    with path.open("wb") as stream:
        stream.write((f"OneFLOW OCC square T-junction {label}").encode("ascii")[:80].ljust(80, b"\0"))
        stream.write(struct.pack("<I", len(faces)))
        for face in faces:
            a, b, c = (nodes[index] for index in face)
            ab = tuple(b[k] - a[k] for k in range(3))
            ac = tuple(c[k] - a[k] for k in range(3))
            normal = (
                ab[1]*ac[2]-ab[2]*ac[1],
                ab[2]*ac[0]-ab[0]*ac[2],
                ab[0]*ac[1]-ab[1]*ac[0],
            )
            length = math.sqrt(sum(value*value for value in normal))
            if length:
                normal = tuple(value/length for value in normal)
            stream.write(struct.pack("<12fH", *normal, *a, *b, *c, 0))


def _orient_surface_groups(nodes: dict, groups: dict):
    """Orient all OCC boundary triangles consistently and verify a closed shell."""
    records = [(name, face) for name, faces in groups.items() for face in faces]
    edge_uses = {}
    for face_index, (_name, face) in enumerate(records):
        a, b, c = face
        for start, end in ((a, b), (b, c), (c, a)):
            edge = (start, end) if start < end else (end, start)
            direction = 1 if start < end else -1
            edge_uses.setdefault(edge, []).append((face_index, direction))
    invalid = [(edge, uses) for edge, uses in edge_uses.items() if len(uses) != 2]
    if invalid:
        counts = {}
        for _edge, uses in invalid:
            counts[len(uses)] = counts.get(len(uses), 0) + 1
        raise ValueError(
            "OCC surface Physical Groups do not form one closed two-manifold shell; "
            f"invalid edge-use counts: {counts}"
        )
    adjacency = [[] for _ in records]
    for uses in edge_uses.values():
        (first, first_direction), (second, second_direction) = uses
        flip_neighbor = first_direction == second_direction
        adjacency[first].append((second, flip_neighbor))
        adjacency[second].append((first, flip_neighbor))
    flips = {}
    component_count = 0
    for root in range(len(records)):
        if root in flips:
            continue
        component_count += 1
        flips[root] = False
        pending = [root]
        while pending:
            current = pending.pop()
            for neighbor, flip_neighbor in adjacency[current]:
                required = flips[current] ^ flip_neighbor
                if neighbor in flips:
                    if flips[neighbor] != required:
                        raise ValueError("OCC surface mesh has contradictory triangle orientation constraints.")
                    continue
                flips[neighbor] = required
                pending.append(neighbor)
    if component_count != 1:
        raise ValueError(f"OCC surface mesh has {component_count} disconnected shell components.")
    oriented = {}
    for index, (name, face) in enumerate(records):
        a, b, c = face
        oriented.setdefault(name, []).append((a, c, b) if flips[index] else face)
    signed_volume = 0.0
    for faces in oriented.values():
        for a_id, b_id, c_id in faces:
            a, b, c = nodes[a_id], nodes[b_id], nodes[c_id]
            signed_volume += (
                a[0] * (b[1]*c[2] - b[2]*c[1])
                + a[1] * (b[2]*c[0] - b[0]*c[2])
                + a[2] * (b[0]*c[1] - b[1]*c[0])
            ) / 6.0
    if signed_volume < 0.0:
        oriented = {name: [(a, c, b) for a, b, c in faces]
                    for name, faces in oriented.items()}
        signed_volume = -signed_volume
    if signed_volume <= 0.0:
        raise ValueError("OCC surface mesh has non-positive enclosed volume.")
    return oriented


def export_surface(
    msh: Path, output: Path, operating_mode: str, *, refinement_levels: int = 2,
) -> dict:
    if operating_mode not in OPERATING_MODES:
        raise ValueError(f"Unsupported T-junction operating mode: {operating_mode}")
    output = output.expanduser().resolve()
    nodes, ports = _parse_msh2(msh)
    original_node_count = len(nodes)
    if isinstance(refinement_levels, bool) or not isinstance(refinement_levels, int) or refinement_levels < 0:
        raise ValueError("refinement_levels must be a non-negative integer")
    nodes, ports = _subdivide_surface(nodes, ports, levels=refinement_levels)
    ports = _orient_surface_groups(nodes, ports)
    mapping = OPERATING_MODES[operating_mode]
    regions = {"wall": list(ports["wall"]), "inflow": [], "outflow": []}
    subregions = {}
    for port, (region, subregion) in mapping.items():
        regions[region].extend(ports[port])
        subregions[subregion] = (region, ports[port])

    # A single wall STL can contain many perpendicular planar faces. Keep
    # each connected plane as its own manifest subregion so Gmsh's discrete
    # surface reconstruction cannot bridge a sharp edge between them.
    wall_triangles = [
        tuple(nodes[node_id] for node_id in face) for face in regions["wall"]
    ]
    wall_patches = group_coplanar_connected_triangles(wall_triangles)
    for patch_index, triangle_indices in enumerate(wall_patches):
        patch_name = f"wall_planar_{patch_index:03d}"
        subregions[patch_name] = (
            "wall", [regions["wall"][index] for index in triangle_indices]
        )

    all_faces = regions["wall"] + regions["inflow"] + regions["outflow"]
    _write_stl(output, nodes, all_faces, "closed-fluid-domain")
    records = {}
    for name, faces in regions.items():
        patch = output.parent / f"{output.stem}.{name}.stl"
        _write_stl(patch, nodes, faces, name)
        records[name] = {"file": patch.name, "sha256": _sha(patch), "triangle_count": len(faces)}
    named = {}
    for name, (parent, faces) in subregions.items():
        patch = output.parent / f"{output.stem}.{name}.stl"
        _write_stl(patch, nodes, faces, name)
        named[name] = {
            "file": patch.name, "sha256": _sha(patch),
            "triangle_count": len(faces), "parent_region": parent,
        }
    manifest_path = output.parent / "region_manifest.json"
    manifest_path.write_text(json.dumps({
        "schema": "oneflow.stl-surface-regions", "version": 1,
        "closed_surface_sha256": _sha(output), "regions": records, "subregions": named,
    }, indent=2, sort_keys=True) + "\n", encoding="utf-8")
    geometry = {
        "schema": "oneflow.generated-geometry", "version": 1,
        "geometry": "square_duct_pipe_tee", "geometry_source": "occ_to_stl",
        "operating_mode": operating_mode, "units": "m",
        "parameters": {
            "main_length": 4.0, "branch_length": 2.0,
            "cross_section": [1.0, 1.0], "main_axis": "+X", "branch_axis": "+Z",
            "junction": "OpenCASCADE BooleanUnion of overlapping boxes",
        },
        "generator": {"kind": "gmsh_occ", "method": "BooleanUnion"},
        "surface_mesh": {
            "file": msh.name, "sha256": _sha(msh),
            "gmsh_node_count": original_node_count,
            "refined_node_count": len(nodes),
            "uniform_refinement_levels": 2,
        },
        "region_manifest": manifest_path.name, "stl_file": output.name,
        "stl_sha256": _sha(output),
        "surface": {"triangle_count": len(all_faces),
                    "region_triangle_counts": {k: len(v) for k, v in regions.items()},
                    "port_subregion_triangle_counts": {
                         k: len(v[1]) for k, v in subregions.items()
                         if not k.startswith("wall_planar_")},
                     "wall_planar_patch_count": len(wall_patches)},
    }
    sidecar = output.with_suffix(".geometry.json")
    sidecar.write_text(json.dumps(geometry, indent=2, sort_keys=True) + "\n", encoding="utf-8")
    return {"stl": output, "geometry_manifest": sidecar,
            "region_manifest": manifest_path, "surface": geometry["surface"]}


def prepare(case_directory: Path, gmsh: str, mesh_size: float, operating_mode: str,
            *, preserve_ports: bool) -> tuple[Path, Path, Path]:
    case_directory = case_directory.expanduser().resolve()
    repository_root = Path(__file__).resolve().parents[2]
    if case_directory == repository_root or repository_root in case_directory.parents:
        raise ValueError("Generated T-junction assets must stay outside the OneFLOW source tree.")
    input_dir = case_directory / "input"
    results_dir = case_directory / "results"
    input_dir.mkdir(parents=True, exist_ok=True)
    results_dir.mkdir(parents=True, exist_ok=True)
    geo = input_dir / "square_tee_occ.geo"
    geo.write_text(geo_text(mesh_size, operating_mode, preserve_ports=preserve_ports), encoding="ascii")
    surface_msh = input_dir / "square_tee_occ_surface.msh"
    stl = input_dir / "square_tee_occ.stl"
    return geo, surface_msh, stl


def validate_square_tee_msh_geometry(mesh_path: Path, tolerance: float = 1.0e-8) -> dict:
    """Verify that a generated MSH boundary exactly covers the analytic square tee.

    The check is independent of boundary triangulation: nodes may differ between
    routes, but every boundary triangle must remain on an expected planar face
    and the accumulated area of every face family must match the analytic model.
    """
    mesh_path = Path(mesh_path)
    if not math.isfinite(tolerance) or tolerance <= 0.0:
        raise ValueError("Geometry tolerance must be positive and finite.")
    lines = mesh_path.read_text(encoding="ascii").splitlines()

    def section(name: str) -> list[str]:
        try:
            start = lines.index("$" + name) + 1
            stop = lines.index("$End" + name, start)
        except ValueError as error:
            raise ValueError(f"MSH file is missing the {name} section.") from error
        return lines[start:stop]

    node_tokens = " ".join(section("Nodes")).split()
    if len(node_tokens) < 4:
        raise ValueError("MSH Nodes section is empty.")
    block_count, node_count = map(int, node_tokens[:2])
    cursor = 4
    nodes = {}
    for _ in range(block_count):
        dimension, _entity, parametric, count = map(int, node_tokens[cursor:cursor + 4])
        cursor += 4
        tags = list(map(int, node_tokens[cursor:cursor + count]))
        cursor += count
        for tag in tags:
            nodes[tag] = tuple(float(value) for value in node_tokens[cursor:cursor + 3])
            cursor += 3 + (dimension if parametric else 0)
    if len(nodes) != node_count:
        raise ValueError("MSH node count does not match its Nodes section.")

    element_tokens = " ".join(section("Elements")).split()
    if len(element_tokens) < 4:
        raise ValueError("MSH Elements section is empty.")
    block_count, element_count = map(int, element_tokens[:2])
    cursor = 4
    triangles = []
    parsed_elements = 0
    for _ in range(block_count):
        dimension, _entity, element_type, count = map(int, element_tokens[cursor:cursor + 4])
        cursor += 4
        arity = {
            1: 2, 2: 3, 3: 4, 4: 4, 5: 8, 6: 6, 7: 5,
            8: 3, 9: 6, 10: 9, 11: 10, 12: 27, 13: 18, 14: 14, 15: 1,
        }.get(element_type)
        if arity is None:
            raise ValueError(f"Unsupported MSH element type {element_type}.")
        for _ in range(count):
            _tag = int(element_tokens[cursor])
            connectivity = tuple(map(int, element_tokens[cursor + 1:cursor + 1 + arity]))
            cursor += 1 + arity
            parsed_elements += 1
            if dimension == 2 and element_type == 2:
                triangles.append(tuple(nodes[tag] for tag in connectivity))
    if parsed_elements != element_count or not triangles:
        raise ValueError("MSH boundary triangle count is missing or inconsistent.")

    def near(value: float, expected: float) -> bool:
        return abs(value - expected) <= tolerance

    areas = {
        "y_min": 0.0, "y_max": 0.0, "x_min": 0.0, "x_max": 0.0,
        "z_min": 0.0, "z_main_top": 0.0,
        "branch_x_min": 0.0, "branch_x_max": 0.0, "branch_top": 0.0,
    }
    observed = []
    for triangle in triangles:
        xs = [point[0] for point in triangle]
        ys = [point[1] for point in triangle]
        zs = [point[2] for point in triangle]
        ux = tuple(triangle[1][i] - triangle[0][i] for i in range(3))
        vx = tuple(triangle[2][i] - triangle[0][i] for i in range(3))
        cross = (ux[1]*vx[2]-ux[2]*vx[1],
                 ux[2]*vx[0]-ux[0]*vx[2],
                 ux[0]*vx[1]-ux[1]*vx[0])
        area = 0.5 * math.sqrt(sum(value*value for value in cross))
        if area <= tolerance*tolerance:
            raise ValueError("MSH contains a degenerate boundary triangle.")

        category = None
        if all(near(value, -0.5) for value in ys):
            category = "y_min"
        elif all(near(value, 0.5) for value in ys):
            category = "y_max"
        elif all(near(value, -2.0) for value in xs):
            category = "x_min"
        elif all(near(value, 2.0) for value in xs):
            category = "x_max"
        elif all(near(value, -0.5) for value in zs):
            category = "z_min"
        elif all(near(value, 2.5) for value in zs):
            category = "branch_top"
        elif all(near(value, 0.5) for value in zs):
            if max(xs) <= -0.5 + tolerance or min(xs) >= 0.5 - tolerance:
                category = "z_main_top"
        elif all(near(value, -0.5) for value in xs) and min(zs) >= 0.5 - tolerance:
            category = "branch_x_min"
        elif all(near(value, 0.5) for value in xs) and min(zs) >= 0.5 - tolerance:
            category = "branch_x_max"
        if category is None:
            raise ValueError(
                "MSH boundary triangle is not on an analytic square-tee face; "
                f"triangle coordinates={triangle}"
            )
        areas[category] += area
        observed.extend(triangle)

    expected_areas = {
        "y_min": 6.0, "y_max": 6.0, "x_min": 1.0, "x_max": 1.0,
        "z_min": 4.0, "z_main_top": 3.0,
        "branch_x_min": 2.0, "branch_x_max": 2.0, "branch_top": 1.0,
    }
    for name, expected in expected_areas.items():
        if abs(areas[name] - expected) > max(tolerance * 100.0, expected * 1.0e-8):
            raise ValueError(
                f"Square-tee boundary face {name} has area {areas[name]:.12g}; "
                f"expected {expected:.12g}."
            )
    bounds = {
        "xmin": min(point[0] for point in observed),
        "xmax": max(point[0] for point in observed),
        "ymin": min(point[1] for point in observed),
        "ymax": max(point[1] for point in observed),
        "zmin": min(point[2] for point in observed),
        "zmax": max(point[2] for point in observed),
    }
    # Every true corner of the extruded T-shaped cross-section must survive
    # as a boundary node. Otherwise a sharp edge can be silently beveled.
    profile_corners = (
        (-2.0, -0.5), (2.0, -0.5), (2.0, 0.5), (0.5, 0.5),
        (0.5, 2.5), (-0.5, 2.5), (-0.5, 0.5), (-2.0, 0.5),
    )
    boundary_nodes = {point for triangle in triangles for point in triangle}
    missing_corners = [
        (x, y, z)
        for x, z in profile_corners
        for y in (-0.5, 0.5)
        if not any(
            abs(point[0] - x) <= tolerance
            and abs(point[1] - y) <= tolerance
            and abs(point[2] - z) <= tolerance
            for point in boundary_nodes
        )
    ]
    if missing_corners:
        raise ValueError(
            "Square-tee sharp boundary corners are missing from the MSH surface mesh: "
            f"{missing_corners}"
        )

    expected_bounds = {"xmin": -2.0, "xmax": 2.0, "ymin": -0.5,
                       "ymax": 0.5, "zmin": -0.5, "zmax": 2.5}
    for name, expected in expected_bounds.items():
        if not near(bounds[name], expected):
            raise ValueError(
                f"Square-tee boundary bound {name}={bounds[name]:.12g}; "
                f"expected {expected:.12g}."
            )
    return {
        "status": "PASS", "geometry": "analytic_square_duct_pipe_tee",
        "boundary_triangle_count": len(triangles), "boundary_area": sum(areas.values()),
        "face_areas": areas, "coordinate_bounds": bounds,
        "tolerance": tolerance,
    }
