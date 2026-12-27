"""Independent Python polygonizer for Crawford's benchmark Y-junction.

This module constructs the STL from the benchmark's analytic cylinder
occupancy. It never invokes OCC or consumes an OCC-exported surface mesh.
"""
from __future__ import annotations

import math
from pathlib import Path
from typing import Any

from y_junction_occ import LEG_IDS
from grid.stl_to_gmsh.surface_mesh_export import sha256_file, write_binary_stl


def generate_source_stl(
    output: Path,
    junction: dict[str, Any],
    domain: dict[str, Any],
    boundary_mapping: dict[str, Any],
    grid_size_mm: float,
) -> dict[str, Any]:
    """Create a closed voxel-polygonized STL and independently named boundary patches."""
    if not math.isfinite(grid_size_mm) or grid_size_mm <= 0:
        raise ValueError("grid_size_mm must be positive and finite")
    radius = float(junction["radius_mm"])
    core_half = float(junction["junction_core_half_length_mm"])
    legs = {
        key: (tuple(float(v) for v in domain["legs"][key]["direction"]),
              float(domain["legs"][key]["length_mm"]))
        for key in LEG_IDS
    }
    endpoints = {
        key: tuple(legs[key][0][axis] * legs[key][1] for axis in range(3))
        for key in LEG_IDS
    }
    pad = radius + grid_size_mm
    x0 = math.floor((min(p[0] for p in endpoints.values()) - pad) / grid_size_mm) * grid_size_mm
    x1 = math.ceil((max(p[0] for p in endpoints.values()) + pad) / grid_size_mm) * grid_size_mm
    y0 = math.floor((min(p[1] for p in endpoints.values()) - pad) / grid_size_mm) * grid_size_mm
    y1 = math.ceil((max(p[1] for p in endpoints.values()) + pad) / grid_size_mm) * grid_size_mm
    z0 = -math.ceil((radius + grid_size_mm) / grid_size_mm) * grid_size_mm
    nx, ny = round((x1-x0)/grid_size_mm), round((y1-y0)/grid_size_mm)
    nz = round((-2*z0)/grid_size_mm)
    if nx * ny * nz > 12_000_000:
        raise ValueError("Manual STL grid exceeds 12 million cells; increase source grid size")

    # The centerline geometry lies in XY. Each (x,y) column therefore has
    # one symmetric z interval, avoiding a costly dense 3-D distance field.
    occupied: set[tuple[int, int, int]] = set()
    for i in range(nx):
        x = x0 + (i + 0.5) * grid_size_mm
        for j in range(ny):
            y = y0 + (j + 0.5) * grid_size_mm
            projections, radial2 = {}, {}
            for key, (direction, length) in legs.items():
                dx, dy, _ = direction
                t = x*dx + y*dy
                projections[key] = t
                radial2[key] = (x-t*dx)**2 + (y-t*dy)**2
            z_limit = -1.0
            for key, (_direction, length) in legs.items():
                r2 = radial2[key]
                if 0.0 <= projections[key] <= length and r2 <= radius*radius:
                    z_limit = max(z_limit, math.sqrt(max(0.0, radius*radius-r2)))
            if all(abs(projections[key]) <= core_half and radial2[key] <= radius*radius
                   for key in LEG_IDS):
                z_limit = max(z_limit, math.sqrt(max(0.0, radius*radius-max(radial2.values()))))
            if z_limit < 0.0:
                continue
            k0 = max(0, math.ceil((-z_limit-z0)/grid_size_mm-0.5))
            k1 = min(nz-1, math.floor((z_limit-z0)/grid_size_mm-0.5))
            for k in range(k0, k1+1):
                if abs(z0+(k+0.5)*grid_size_mm) <= z_limit:
                    occupied.add((i,j,k))
    if not occupied:
        raise RuntimeError("Manual STL polygonizer produced no occupied cells")

    # Outward-oriented quad templates: neighbor offset, corners, normal.
    specs = (
      ((-1,0,0),((0,0,0),(0,0,1),(0,1,1),(0,1,0)),(-1,0,0)),
      ((1,0,0),((1,0,0),(1,1,0),(1,1,1),(1,0,1)),(1,0,0)),
      ((0,-1,0),((0,0,0),(1,0,0),(1,0,1),(0,0,1)),(0,-1,0)),
      ((0,1,0),((0,1,0),(0,1,1),(1,1,1),(1,1,0)),(0,1,0)),
      ((0,0,-1),((0,0,0),(0,1,0),(1,1,0),(1,0,0)),(0,0,-1)),
      ((0,0,1),((0,0,1),(1,0,1),(1,1,1),(0,1,1)),(0,0,1)),
    )
    nodes: dict[int, tuple[float,float,float]] = {}
    node_ids: dict[tuple[int,int,int], int] = {}
    grouped: dict[str, list[tuple[int,int,int]]] = {
        "wall": [], **{f"{key}_{boundary_mapping['port_boundary_roles'][key]}": [] for key in LEG_IDS}
    }
    def node(index: tuple[int,int,int]) -> int:
        if index not in node_ids:
            node_ids[index] = len(node_ids)+1
            nodes[node_ids[index]] = (
                x0+index[0]*grid_size_mm, y0+index[1]*grid_size_mm,
                z0+index[2]*grid_size_mm,
            )
        return node_ids[index]

    for i,j,k in occupied:
        for (di,dj,dk), corners, normal in specs:
            if (i+di,j+dj,k+dk) in occupied:
                continue
            ids = [node((i+cx,j+cy,k+cz)) for cx,cy,cz in corners]
            pts = [nodes[n] for n in ids]
            center = tuple(sum(p[a] for p in pts)/4.0 for a in range(3))
            region = "wall"
            for key in LEG_IDS:
                direction, _length = legs[key]
                endpoint = endpoints[key]
                plane_offset = sum((center[a]-endpoint[a])*direction[a] for a in range(3))
                alignment = sum(normal[a]*direction[a] for a in range(3))
                axial = sum(center[a]*direction[a] for a in range(3))
                radial = math.sqrt(max(0.0, sum(v*v for v in center)-axial*axial))
                if abs(plane_offset) <= 1.1*grid_size_mm and alignment > 0.45 and radial <= radius+grid_size_mm:
                    region = f"{key}_{boundary_mapping['port_boundary_roles'][key]}"
                    break
            grouped[region].extend(((ids[0],ids[1],ids[2]),(ids[0],ids[2],ids[3])))

    output = Path(output)
    output.parent.mkdir(parents=True, exist_ok=True)
    closed_faces = [face for faces in grouped.values() for face in faces]
    write_binary_stl(output, nodes, closed_faces, "closed-fluid-domain",
                     header_prefix="OneFLOW Crawford independent Manual STL")
    regions, subregions = {}, {}
    role_faces = {"inflow": [], "outflow": []}
    for name, faces in grouped.items():
        if not faces:
            raise RuntimeError(f"Manual STL boundary region is empty: {name}")
        patch = output.with_name(output.stem+"."+name+".stl")
        write_binary_stl(patch, nodes, faces, name,
                         header_prefix="OneFLOW Crawford independent Manual STL")
        record = {"file": patch.name, "sha256": sha256_file(patch), "triangle_count": len(faces)}
        if name == "wall":
            regions[name] = record
            # The voxelized wall is intentionally a single discrete surface.
            # Its staircase facets are not independent smooth CAD patches;
            # splitting them at every 90-degree voxel edge creates thousands
            # of tiny Gmsh entities without adding useful boundary semantics.
            subregions["wall_shell"] = {"parent_region": "wall", **record}
        else:
            role = name.rsplit("_",1)[1]
            subregions[name] = {"parent_region": role, **record}
            role_faces[role].extend(faces)
    for role, faces in role_faces.items():
        if not faces:
            raise RuntimeError(f"Manual STL has no {role} boundary faces")
        patch = output.with_name(output.stem+"."+role+".stl")
        write_binary_stl(patch, nodes, faces, role,
                         header_prefix="OneFLOW Crawford independent Manual STL")
        regions[role] = {"file": patch.name, "sha256": sha256_file(patch),
                         "triangle_count": len(faces)}
    manifest = {
        "schema":"oneflow.stl-surface-regions", "version":1, "organization":"partitioned",
        "closed_surface_sha256":sha256_file(output), "regions":regions, "subregions":subregions,
    }
    manifest_path = output.parent/"region_manifest.json"
    import json
    manifest_path.write_text(json.dumps(manifest,indent=2,sort_keys=True)+"\n",encoding="utf-8")
    return {
        "generator":"python_cartesian_csg_polygonizer", "grid_size_mm":grid_size_mm,
        "occupied_voxel_count":len(occupied), "triangle_count":len(closed_faces),
        "stl_file":output.name, "stl_sha256":sha256_file(output),
        "region_manifest":manifest_path.name,
        "region_triangle_counts":{name:len(faces) for name,faces in grouped.items()},
    }
