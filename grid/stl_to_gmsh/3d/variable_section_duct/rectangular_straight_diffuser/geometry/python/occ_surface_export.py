"""Export named OCC Physical Surfaces from a Gmsh MSH2 surface mesh."""
from __future__ import annotations

import hashlib
import json
from pathlib import Path

from grid.stl_to_gmsh.swept_surface import write_binary_stl

REGIONS = ("wall", "inflow", "outflow")


def export_msh2_surface(
    msh_path: str | Path,
    stl_path: str | Path,
    *,
    asset_id: str,
    geometry_name: str,
    configuration_sha256: str,
) -> dict:
    """Write a closed STL and region STL files from named TRI_3 Physical Surfaces."""
    msh_path, stl_path = Path(msh_path), Path(stl_path)
    lines = msh_path.read_text(encoding="utf-8").splitlines()
    physical_names: dict[tuple[int, int], str] = {}
    nodes: dict[int, tuple[float, float, float]] = {}
    grouped: dict[str, list[tuple[int, int, int]]] = {name: [] for name in REGIONS}
    index = 0
    while index < len(lines):
        marker = lines[index].strip()
        if marker == "$PhysicalNames":
            count = int(lines[index + 1])
            for line in lines[index + 2:index + 2 + count]:
                dimension, tag, name = line.split(maxsplit=2)
                physical_names[(int(dimension), int(tag))] = name.strip().strip('"')
            index += count + 3
        elif marker == "$Nodes":
            count = int(lines[index + 1])
            for line in lines[index + 2:index + 2 + count]:
                fields = line.split()
                nodes[int(fields[0])] = tuple(map(float, fields[1:4]))
            index += count + 3
        elif marker == "$Elements":
            count = int(lines[index + 1])
            for line in lines[index + 2:index + 2 + count]:
                fields = list(map(int, line.split()))
                if fields[1] != 2:
                    continue
                tag_count = fields[2]
                if tag_count < 1:
                    raise ValueError("OCC surface element has no Physical Group tag")
                region = physical_names.get((2, fields[3]))
                if region not in grouped:
                    raise ValueError(f"Unexpected OCC surface Physical Group: {region!r}")
                face = tuple(fields[3 + tag_count:])
                if len(face) != 3:
                    raise ValueError("OCC surface export requires first-order TRI_3 elements")
                grouped[region].append(face)
            index += count + 3
        else:
            index += 1

    if not nodes or any(not grouped[name] for name in REGIONS):
        raise ValueError("OCC MSH2 must contain non-empty wall, inflow and outflow groups")
    used = sorted({node for faces in grouped.values() for face in faces for node in face})
    missing = sorted(set(used) - set(nodes))
    if missing:
        raise ValueError(f"OCC elements reference missing nodes: {missing[:8]}")
    remap = {tag: offset for offset, tag in enumerate(used)}
    vertices = [nodes[tag] for tag in used]
    faces = {
        name: [tuple(remap[tag] for tag in face) for face in grouped[name]]
        for name in REGIONS
    }
    stl_path.parent.mkdir(parents=True, exist_ok=True)
    write_binary_stl(stl_path, vertices, [face for name in REGIONS for face in faces[name]],
                     f"OneFLOW {geometry_name} OCC closed boundary")
    records = {}
    for name in REGIONS:
        region_path = stl_path.parent / f"{stl_path.stem}.{name}.stl"
        write_binary_stl(region_path, vertices, faces[name], f"OneFLOW {geometry_name} {name}")
        records[name] = {
            "file": region_path.name,
            "triangle_count": len(faces[name]),
            "sha256": hashlib.sha256(region_path.read_bytes()).hexdigest(),
        }
    manifest_path = stl_path.parent / "region_manifest.json"
    manifest = {
        "schema": "oneflow.stl-surface-regions",
        "version": 1,
        "closed_surface_file": stl_path.name,
        "closed_surface_sha256": hashlib.sha256(stl_path.read_bytes()).hexdigest(),
        "regions": records,
    }
    manifest_path.write_text(json.dumps(manifest, indent=2, sort_keys=True) + "\n", encoding="utf-8")
    geometry_manifest = {
        "schema": "oneflow.stl-geometry-manifest",
        "version": 1,
        "asset_id": asset_id,
        "geometry": geometry_name,
        "geometry_source": "occ_to_stl",
        "configuration_sha256": configuration_sha256,
        "surface_mesh_file": msh_path.name,
        "surface_mesh_sha256": hashlib.sha256(msh_path.read_bytes()).hexdigest(),
        "stl_file": stl_path.name,
        "stl_sha256": hashlib.sha256(stl_path.read_bytes()).hexdigest(),
        "region_manifest": manifest_path.name,
        "region_triangle_counts": {name: records[name]["triangle_count"] for name in REGIONS},
        "intended_gmsh_physical_groups": {
            "surface": list(REGIONS),
            "volume": ["fluid_domain"],
        },
    }
    geometry_path = stl_path.with_suffix(".geometry.json")
    geometry_path.write_text(json.dumps(geometry_manifest, indent=2, sort_keys=True) + "\n",
                              encoding="utf-8")
    return {
        "stl": str(stl_path),
        "region_manifest": str(manifest_path),
        "geometry_manifest": str(geometry_path),
        "configuration_sha256": configuration_sha256,
        "region_triangle_counts": geometry_manifest["region_triangle_counts"],
    }
