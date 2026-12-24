"""Export the shared OCC diffuser solid as a region-preserving STL shell."""
from __future__ import annotations

import hashlib
import json
from pathlib import Path

from grid.stl_to_gmsh.gmsh_msh import read_surface_triangles
from grid.stl_to_gmsh.swept_surface import write_binary_stl


def export_msh4_surface(msh_path: Path, stl_path: Path) -> dict:
    """Export named TRI_3 Physical Surfaces from an ASCII Gmsh MSH4.1 file."""
    nodes, grouped_tags, version = read_surface_triangles(msh_path)
    if version != "4.1":
        raise ValueError(f"OCC surface export requires Gmsh MSH4.1, got MSH{version}")
    required_regions = {"wall", "inflow", "outflow"}
    if set(grouped_tags) != required_regions or any(not grouped_tags[name] for name in required_regions):
        raise ValueError(
            "OCC surface MSH4.1 must contain non-empty wall/inflow/outflow TRI_3 groups: "
            + repr({name: len(faces) for name, faces in grouped_tags.items()})
        )
    used_tags = sorted({tag for faces in grouped_tags.values() for face in faces for tag in face})
    missing = sorted(set(used_tags) - set(nodes))
    if missing:
        raise ValueError(f"OCC surface elements reference missing nodes: {missing[:8]}")
    vertex_index = {tag: offset for offset, tag in enumerate(used_tags)}
    vertices = [nodes[tag] for tag in used_tags]
    grouped = {
        name: [tuple(vertex_index[tag] for tag in face) for face in faces]
        for name, faces in grouped_tags.items()
    }
    stl_path.parent.mkdir(parents=True, exist_ok=True)
    all_faces = [face for name in ("wall", "inflow", "outflow") for face in grouped[name]]
    write_binary_stl(stl_path, vertices, all_faces, "OneFLOW OCC diffuser closed fluid boundary")
    records = {}
    for name, faces in grouped.items():
        patch = stl_path.parent / f"{stl_path.stem}.{name}.stl"
        write_binary_stl(patch, vertices, faces, f"OneFLOW OCC diffuser {name}")
        records[name] = {
            "file": patch.name,
            "triangle_count": len(faces),
            "sha256": hashlib.sha256(patch.read_bytes()).hexdigest(),
        }
    manifest = {
        "schema": "oneflow.stl-surface-regions",
        "version": 1,
        "closed_surface_file": stl_path.name,
        "closed_surface_sha256": hashlib.sha256(stl_path.read_bytes()).hexdigest(),
        "regions": records,
    }
    manifest_path = stl_path.parent / "region_manifest.json"
    manifest_path.write_text(json.dumps(manifest, indent=2, sort_keys=True) + "\n", encoding="utf-8")
    geometry = {
        "schema": "oneflow.stl-geometry-manifest",
        "version": 1,
        "asset_id": "geometry.variable_section_duct.straight_circular_diffuser",
        "geometry": "straight_circular_diffuser_cosine_profile",
        "geometry_source": "occ_to_stl",
        "units": "m",
        "generator": {"kind": "gmsh_opencascade", "method": "ThruSections"},
        "surface_mesh": {
            "format": "msh4.1",
            "file": msh_path.name,
            "sha256": hashlib.sha256(msh_path.read_bytes()).hexdigest(),
        },
        "stl_file": stl_path.name,
        "stl_sha256": hashlib.sha256(stl_path.read_bytes()).hexdigest(),
        "region_manifest": manifest_path.name,
        "region_triangle_counts": {name: record["triangle_count"] for name, record in records.items()},
        "intended_gmsh_physical_groups": {
            "surface": ["wall", "inflow", "outflow"],
            "volume": ["fluid_domain"],
        },
    }
    stl_path.with_suffix(".geometry.json").write_text(
        json.dumps(geometry, indent=2, sort_keys=True) + "\n", encoding="utf-8"
    )
    return {
        "stl": str(stl_path),
        "surface_mesh_format": version,
        "region_manifest": str(manifest_path),
        "region_triangle_counts": geometry["region_triangle_counts"],
        "geometry_manifest": str(stl_path.with_suffix(".geometry.json")),
    }
