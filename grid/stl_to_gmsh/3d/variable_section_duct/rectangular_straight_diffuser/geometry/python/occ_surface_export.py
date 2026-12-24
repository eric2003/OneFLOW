"""Export named OCC Physical Surfaces from an ASCII Gmsh MSH surface mesh."""
from __future__ import annotations

import hashlib
import json
from pathlib import Path

from grid.stl_to_gmsh.gmsh_msh import GmshMshError, read_surface_triangles
from grid.stl_to_gmsh.swept_surface import write_binary_stl

REGIONS = ("wall", "inflow", "outflow")


def export_msh4_surface(
    msh_path: str | Path,
    stl_path: str | Path,
    *,
    asset_id: str,
    geometry_name: str,
    configuration_sha256: str,
) -> dict:
    """Write closed and per-region STL files from MSH4 named TRI_3 surfaces."""
    msh_path, stl_path = Path(msh_path), Path(stl_path)
    try:
        nodes, parsed_groups, version = read_surface_triangles(msh_path, required_groups=REGIONS)
    except (GmshMshError, OSError, UnicodeError) as error:
        raise ValueError(f"Cannot read OCC surface MSH file {msh_path}: {error}") from error

    unexpected = sorted(set(parsed_groups) - set(REGIONS))
    if unexpected:
        raise ValueError(f"Unexpected OCC surface Physical Groups in MSH {version}: {unexpected}")
    grouped = {name: list(parsed_groups.get(name, ())) for name in REGIONS}
    if not nodes or any(not grouped[name] for name in REGIONS):
        raise ValueError(
            f"OCC MSH {version} must contain non-empty wall, inflow and outflow groups"
        )
    for name, faces in grouped.items():
        for face in faces:
            if len(face) != 3:
                raise ValueError(f"OCC Physical Surface {name!r} requires TRI_3 elements")
            missing = sorted(set(face) - set(nodes))
            if missing:
                raise ValueError(f"OCC elements reference missing nodes: {missing[:8]}")

    used = sorted({node for faces in grouped.values() for face in faces for node in face})
    remap = {tag: offset for offset, tag in enumerate(used)}
    vertices = [nodes[tag] for tag in used]
    faces = {
        name: [tuple(remap[tag] for tag in face) for face in grouped[name]]
        for name in REGIONS
    }
    stl_path.parent.mkdir(parents=True, exist_ok=True)
    write_binary_stl(
        stl_path, vertices,
        [face for name in REGIONS for face in faces[name]],
        f"OneFLOW {geometry_name} OCC closed boundary",
    )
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
    manifest_path.write_text(
        json.dumps(manifest, indent=2, sort_keys=True) + "\n", encoding="utf-8"
    )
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
    geometry_path.write_text(
        json.dumps(geometry_manifest, indent=2, sort_keys=True) + "\n",
        encoding="utf-8",
    )
    return {
        "stl": str(stl_path),
        "region_manifest": str(manifest_path),
        "geometry_manifest": str(geometry_path),
        "configuration_sha256": configuration_sha256,
        "region_triangle_counts": geometry_manifest["region_triangle_counts"],
    }


# Keep the historical import name as a compatibility alias; parsing is MSH4-aware.
export_msh2_surface = export_msh4_surface
