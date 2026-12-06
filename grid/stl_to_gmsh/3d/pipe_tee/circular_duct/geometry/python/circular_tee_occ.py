#!/usr/bin/env python3
"""Build the circular comparison T-junction with OCC and optionally export its surface."""
from __future__ import annotations

import hashlib
import json
import math
import struct
import subprocess
from pathlib import Path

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


def _sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def geo_text(
    mesh_size: float, operating_mode: str, *, preserve_ports: bool,
    terminal_extension: float = 0.0, mesh_size_from_curvature: bool = True,
) -> str:
    """Return the canonical millimetre-scale circular T-junction OCC model.

    mesh_size is the requested maximum characteristic length. The minimum
    defaults to half that value, matching the reference 1.5--3.0 mm setup.
    """
    if operating_mode not in OPERATING_MODES:
        raise ValueError(f"Unsupported T-junction operating mode: {operating_mode}")
    if not math.isfinite(mesh_size) or mesh_size <= 0:
        raise ValueError("Mesh size must be positive and finite.")
    if not math.isfinite(terminal_extension) or terminal_extension < 0.0:
        raise ValueError("Terminal extension must be finite and non-negative.")
    r_main, r_branch = 10.0, 8.0
    main_length, branch_length = 60.0, 40.0
    main_start = -main_length / 2.0 - terminal_extension
    main_total_length = main_length + 2.0 * terminal_extension
    branch_total_length = branch_length + terminal_extension
    left_terminal = -main_length / 2.0 - terminal_extension
    right_terminal = main_length / 2.0 + terminal_extension
    branch_terminal = branch_length + terminal_extension
    mesh_min = mesh_size * 0.5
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
            groups.append(f'Physical Surface("{name}", {tag}) = {{{selector_arrays[port]}[]}};')
    return f"""SetFactory("OpenCASCADE");
Geometry.OCCBooleanPreserveNumbering = 0;
Mesh.MshFileVersion = 2.2;
Mesh.MeshSizeMin = {mesh_min:.12g};
Mesh.MeshSizeMax = {mesh_size:.12g};
Mesh.MeshSizeFromCurvature = {12 if mesh_size_from_curvature else 0};
Mesh.MeshSizeExtendFromBoundary = 1;
Mesh.Algorithm = 6;
Mesh.Algorithm3D = 10;
Mesh.Optimize = 1;
Mesh.OptimizeNetgen = 1;
// Canonical circular T-junction geometry (mm).
// Main cylinder: X axis, radius 10, length 60, x=-30..+30.
// Branch cylinder: +Z axis, radius 8, z=0..40.
Cylinder(1) = {{{main_start:.12g}, 0, 0, {main_total_length:.12g}, 0, 0, {r_main:.12g}}};
Cylinder(2) = {{0, 0, 0, 0, 0, {branch_total_length:.12g}, {r_branch:.12g}}};
fluid[] = BooleanUnion{{ Volume{{1}}; Delete; }}{{ Volume{{2}}; Delete; }};
surfaces[] = Boundary{{ Volume{{fluid[]}}; }};
eps = 1e-7;
left[] = Surface In BoundingBox{{{left_terminal:.12g}-eps,-{r_main}-eps,-{r_main}-eps,{left_terminal:.12g}+eps,{r_main}+eps,{r_main}+eps}};
right[] = Surface In BoundingBox{{{right_terminal:.12g}-eps,-{r_main}-eps,-{r_main}-eps,{right_terminal:.12g}+eps,{r_main}+eps,{r_main}+eps}};
branch[] = Surface In BoundingBox{{-{r_branch}-eps,-{r_branch}-eps,{branch_terminal:.12g}-eps,{r_branch}+eps,{r_branch}+eps,{branch_terminal:.12g}+eps}};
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
        stream.write((f"OneFLOW OCC circular comparison T-junction {label}").encode("ascii")[:80].ljust(80, b"\0"))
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
    msh: Path, output: Path, operating_mode: str, *, refinement_levels: int = 0,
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
        "geometry": "circular_duct_comparison_pipe_tee", "geometry_source": "occ_to_stl",
        "operating_mode": operating_mode, "units": "mm",
        "parameters": {
            "main_radius": 10.0, "branch_radius": 8.0,
            "main_length": 60.0, "branch_length_from_main_axis": 40.0,
            "main_x_min": -30.0, "main_x_max": 30.0,
            "branch_z_min": 0.0, "branch_z_max": 40.0,
            "main_axis": "+X", "branch_axis": "+Z",
            "junction": "OpenCASCADE BooleanUnion of intersecting cylinders",
        },
        "generator": {"kind": "gmsh_occ", "method": "BooleanUnion"},
        "surface_mesh": {
            "file": msh.name, "sha256": _sha(msh),
            "gmsh_node_count": original_node_count,
            "refined_node_count": len(nodes),
            "uniform_refinement_levels": refinement_levels,
        },
        "region_manifest": manifest_path.name, "stl_file": output.name,
        "stl_sha256": _sha(output),
        "surface": {"triangle_count": len(all_faces),
                    "region_triangle_counts": {k: len(v) for k, v in regions.items()},
                    "port_subregion_triangle_counts": {k: len(v[1]) for k, v in subregions.items()}},
    }
    sidecar = output.with_suffix(".geometry.json")
    sidecar.write_text(json.dumps(geometry, indent=2, sort_keys=True) + "\n", encoding="utf-8")
    return {"stl": output, "geometry_manifest": sidecar,
            "region_manifest": manifest_path, "surface": geometry["surface"]}


def prepare(case_directory: Path, gmsh: str, mesh_size: float, operating_mode: str,
            *, preserve_ports: bool) -> tuple[Path, Path, Path]:
    case_directory = case_directory.expanduser().resolve()
    repository_root = Path(__file__).resolve().parents[6]
    if case_directory == repository_root or repository_root in case_directory.parents:
        raise ValueError("Generated T-junction assets must stay outside the OneFLOW source tree.")
    input_dir = case_directory / "input"
    results_dir = case_directory / "results"
    input_dir.mkdir(parents=True, exist_ok=True)
    results_dir.mkdir(parents=True, exist_ok=True)
    geo = input_dir / "circular_tee_occ.geo"
    geo.write_text(geo_text(mesh_size, operating_mode, preserve_ports=preserve_ports), encoding="ascii")
    surface_msh = input_dir / "circular_tee_occ_surface.msh"
    stl = input_dir / "circular_tee_occ.stl"
    return geo, surface_msh, stl
