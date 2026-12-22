"""Map classified Gmsh triangles back to authoritative STL region manifests."""
from __future__ import annotations

import math
from collections import Counter


def triangle_key(points, tolerance: float = 1.0e-7):
    """Return an orientation independent, quantized key for a 3D triangle."""
    if not math.isfinite(tolerance) or tolerance <= 0:
        raise ValueError("coordinate tolerance must be positive and finite")
    coordinates = []
    for point in points:
        values = tuple(float(value.item() if hasattr(value, "item") else value) for value in point)
        if len(values) != 3 or not all(math.isfinite(value) for value in values):
            raise ValueError("triangle vertex must contain three finite coordinates")
        coordinates.append(tuple(round(value / tolerance) for value in values))
    if len(coordinates) != 3:
        raise ValueError("triangle must contain exactly three vertices")
    return tuple(sorted(coordinates))


def build_source_region_index(triangles, region_manifest: dict, regions=("wall", "inflow", "outflow")):
    """Index source triangles by geometry after validating an exact partition."""
    if region_manifest.get("schema") != "oneflow.stl-surface-regions":
        raise ValueError("unsupported region manifest schema")
    declared = region_manifest.get("regions")
    if not isinstance(declared, dict):
        raise ValueError("region manifest must contain a regions object")
    assignments = {}
    for region in regions:
        entry = declared.get(region)
        indices = entry.get("triangle_indices") if isinstance(entry, dict) else None
        if not isinstance(indices, list):
            raise ValueError(f"region manifest must provide triangle_indices for {region}")
        for index in indices:
            if isinstance(index, bool) or not isinstance(index, int) or not 0 <= index < len(triangles):
                raise ValueError(f"invalid source triangle index in {region}: {index!r}")
            if index in assignments:
                raise ValueError(f"source triangle {index} is assigned to multiple regions")
            assignments[index] = region
    if set(assignments) != set(range(len(triangles))):
        raise ValueError("region manifest does not cover the source shell exactly")
    source = {}
    for index, triangle in enumerate(triangles):
        key = triangle_key(triangle)
        if key in source:
            raise ValueError("duplicate source triangle geometry prevents unambiguous provenance mapping")
        source[key] = (index, assignments[index])
    return source


def map_gmsh_surface_regions(gmsh, surface_tags, source_index, regions=("wall", "inflow", "outflow")):
    """Assign every classified TRI_3 exactly once to its source semantic region."""
    entity_regions = {region: [] for region in regions}
    seen = Counter()
    mapped = 0
    for surface_tag in surface_tags:
        element_types, _element_tags, node_blocks = gmsh.model.mesh.getElements(2, surface_tag)
        region_counts = Counter()
        for element_type, node_tags in zip(element_types, node_blocks):
            if element_type != 2:
                raise ValueError(f"classified surface {surface_tag} contains non-TRI_3 element type {element_type}")
            for offset in range(0, len(node_tags), 3):
                key = triangle_key([gmsh.model.mesh.getNode(int(tag))[0] for tag in node_tags[offset:offset + 3]])
                if key not in source_index:
                    raise ValueError(f"classified surface {surface_tag} contains a triangle with no source provenance")
                source_triangle, region = source_index[key]
                seen[source_triangle] += 1
                if seen[source_triangle] > 1:
                    raise ValueError(f"source triangle {source_triangle} appears in multiple classified entities")
                region_counts[region] += 1
                mapped += 1
        if not region_counts:
            raise ValueError(f"classified surface {surface_tag} has no TRI_3 elements")
        if len(region_counts) != 1:
            raise ValueError(f"classified surface {surface_tag} mixes semantic regions: {dict(region_counts)}")
        entity_regions[next(iter(region_counts))].append(surface_tag)
    if mapped != len(source_index) or len(seen) != len(source_index):
        raise ValueError(f"classified triangle coverage mismatch: source={len(source_index)}, mapped={mapped}, unique={len(seen)}")
    empty = [region for region in regions if not entity_regions[region]]
    if empty:
        raise ValueError(f"classification produced empty physical region(s): {empty}")
    return entity_regions, {
        "source_triangles": len(source_index), "mapped_triangles": mapped,
        "surface_entity_count": len(surface_tags),
        "patch_entity_counts": {name: len(entity_regions[name]) for name in regions},
    }
