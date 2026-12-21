"""Independent validation contract for closed STL cut artifacts."""
from __future__ import annotations

import hashlib
import json
import math
from collections import Counter
from pathlib import Path

from grid.stl_import.reader import read_stl
from grid.stl_import.validation import analyze_surface


def _sha256(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def _triangle_key(triangle):
    return tuple(sorted(tuple(float(value) for value in point) for point in triangle))


def _artifact_triangles(root: Path, name: str, record: dict) -> Counter:
    filename = record.get("file")
    if not isinstance(filename, str) or not filename:
        raise RuntimeError(f"STL manifest artifact {name!r} has no file")
    path = (root / filename).resolve()
    if path.parent != root.resolve():
        raise RuntimeError(f"STL manifest artifact {name!r} escapes its manifest directory")
    if not path.is_file() or path.stat().st_size == 0:
        raise RuntimeError(f"STL manifest artifact {name!r} is missing or empty: {path}")
    if record.get("sha256") != _sha256(path):
        raise RuntimeError(f"STL manifest artifact {name!r} has a stale SHA256")
    triangles = read_stl(path)
    if int(record.get("triangle_count", -1)) != len(triangles) or not triangles:
        raise RuntimeError(f"STL manifest artifact {name!r} has an invalid triangle count")
    return Counter(_triangle_key(triangle) for triangle in triangles)


def _compare_planes(cut_report: dict, expected_planes: list[dict], tolerance: float) -> None:
    actual = cut_report.get("cutting_planes")
    if not isinstance(actual, dict):
        raise RuntimeError("Cut report is missing its cutting_planes object")
    expected_by_name = {plane["name"]: plane for plane in expected_planes}
    if set(actual) != set(expected_by_name):
        raise RuntimeError("Cut report plane names differ from the independent plane request")
    for name, expected in expected_by_name.items():
        observed = actual[name]
        for field in ("point", "normal"):
            values = observed.get(field)
            target = expected.get(field)
            if (not isinstance(values, list) or not isinstance(target, list)
                    or len(values) != 3 or len(target) != 3):
                raise RuntimeError(f"Cut report plane {name!r} has an invalid {field}")
            if any(not math.isfinite(float(v)) or abs(float(v) - float(t)) > tolerance
                   for v, t in zip(values, target)):
                raise RuntimeError(f"Cut report plane {name!r} {field} differs from the original request")
        keep = observed.get("keep")
        if keep is None and "keep_positive" in observed:
            keep = "positive" if observed["keep_positive"] else "negative"
        expected_keep = "positive" if expected["keep_positive"] else "negative"
        if keep != expected_keep:
            raise RuntimeError(f"Cut report plane {name!r} keep-side differs from the original request")


def _expected_subregion_mapping(
    expected_planes: list[dict],
    region_assignments: list[dict] | None,
) -> dict[str, str]:
    """Resolve region roles independently from geometric plane definitions.

    Canonical requests carry one boundary record on each plane. The explicit
    region_assignments argument remains a compatibility adapter for callers
    that have not yet migrated their internal call signature.
    """
    if region_assignments is None:
        assignments = []
        for plane in expected_planes:
            boundary = plane.get("boundary")
            if isinstance(boundary, dict):
                assignments.append({
                    "plane_name": plane.get("name"),
                    "subregion_name": boundary.get("subregion_name"),
                    "parent_region": boundary.get("parent_region"),
                })
            elif "subregion" in plane and "parent_region" in plane:
                assignments.append({
                    "plane_name": plane.get("name"),
                    "subregion_name": plane.get("subregion"),
                    "parent_region": plane.get("parent_region"),
                })
    else:
        assignments = region_assignments

    plane_names = {plane.get("name") for plane in expected_planes}
    mapping: dict[str, str] = {}
    assigned_planes: set[str] = set()
    for assignment in assignments:
        if not isinstance(assignment, dict):
            raise RuntimeError("Region assignments must contain objects")
        plane_name = assignment.get("plane_name")
        subregion_name = assignment.get("subregion_name")
        parent_region = assignment.get("parent_region")
        if plane_name not in plane_names:
            raise RuntimeError(f"Region assignment references unknown plane {plane_name!r}")
        if plane_name in assigned_planes:
            raise RuntimeError(f"Cut plane {plane_name!r} has multiple region assignments")
        if not isinstance(subregion_name, str) or not subregion_name:
            raise RuntimeError(f"Cut plane {plane_name!r} has no subregion assignment")
        if parent_region not in {"inflow", "outflow"}:
            raise RuntimeError(f"Cut subregion {subregion_name!r} has an invalid parent region")
        if subregion_name in mapping:
            raise RuntimeError(f"Duplicate cut subregion assignment {subregion_name!r}")
        assigned_planes.add(plane_name)
        mapping[subregion_name] = parent_region
    if assigned_planes != plane_names:
        missing = sorted(str(name) for name in plane_names - assigned_planes)
        raise RuntimeError(f"Cut plane region assignments are incomplete: {missing}")
    return mapping


def validate_surface_cut_artifacts(
    cut_stl: Path,
    manifest_path: Path,
    cut_report_path: Path,
    expected_planes: list[dict],
    *,
    implementation_id: str,
    language: str,
    region_assignments: list[dict] | None = None,
    plane_tolerance: float = 1.0e-10,
) -> dict:
    """Validate topology, exact manifest partitions, and report-vs-request planes.

    The expected planes must come from the caller's original geometry/configuration,
    never from the cutter report being validated.
    """
    cut_stl = Path(cut_stl).resolve()
    manifest_path = Path(manifest_path).resolve()
    cut_report_path = Path(cut_report_path).resolve()
    for required in (cut_stl, manifest_path, cut_report_path):
        if not required.is_file() or required.stat().st_size == 0:
            raise RuntimeError(f"Surface validation input is missing or empty: {required}")

    manifest = json.loads(manifest_path.read_text(encoding="utf-8"))
    cut_report = json.loads(cut_report_path.read_text(encoding="utf-8"))
    if manifest.get("schema") != "oneflow.stl-surface-regions" or manifest.get("version") != 1:
        raise RuntimeError("Unsupported STL surface-region manifest schema")
    if cut_report.get("analytic_geometry_metadata_read") is not False:
        raise RuntimeError("Blind-input cutter read analytic geometry metadata")
    if cut_report.get("source_region_manifest_read") is not False:
        raise RuntimeError("Blind-input cutter read the source region manifest")
    if cut_report.get("closed_surface_is_closed") is not True:
        raise RuntimeError("Cutter did not report a closed output surface")
    if manifest.get("closed_surface_sha256") != _sha256(cut_stl):
        raise RuntimeError("Region manifest has a stale closed-surface SHA256")
    if manifest.get("closed_surface_file") != cut_stl.name:
        raise RuntimeError("Region manifest closed_surface_file does not identify the validated STL")

    topology = analyze_surface(read_stl(cut_stl))
    if (topology.get("status") != "valid" or topology.get("closed") is not True
            or topology.get("edge_manifold") is not True
            or topology.get("consistently_oriented") is not True
            or topology.get("connected_component_count") != 1
            or topology.get("volume_mesh_ready") is not True):
        raise RuntimeError("Cut STL failed independent closed-shell topology validation")

    regions = manifest.get("regions")
    if not isinstance(regions, dict) or set(regions) != {"wall", "inflow", "outflow"}:
        raise RuntimeError("Cut manifest must contain exactly wall/inflow/outflow regions")
    region_triangles = {
        name: _artifact_triangles(manifest_path.parent, name, record)
        for name, record in regions.items()
    }
    closed_triangles = Counter(_triangle_key(t) for t in read_stl(cut_stl))
    if sum(region_triangles.values(), Counter()) != closed_triangles:
        raise RuntimeError("Region STL artifacts do not form an exact triangle partition of the closed STL")

    expected_subregions = _expected_subregion_mapping(expected_planes, region_assignments)
    subregions = manifest.get("subregions")
    if not isinstance(subregions, dict) or {
        name: record.get("parent_region") for name, record in subregions.items()
    } != expected_subregions:
        raise RuntimeError("Cut subregion-to-parent mapping differs from the original plane request")
    subregion_triangles = {name: Counter() for name in expected_subregions}
    for name, record in subregions.items():
        triangles = _artifact_triangles(manifest_path.parent, name, record)
        subregion_triangles[name] = triangles
    for parent in ("inflow", "outflow"):
        children = Counter()
        for name, record in subregions.items():
            if record.get("parent_region") == parent:
                children += subregion_triangles[name]
        if children != region_triangles[parent]:
            raise RuntimeError(f"Subregions do not exactly partition parent region {parent!r}")

    _compare_planes(cut_report, expected_planes, plane_tolerance)
    return {
        "schema": "oneflow.surface-validation-report",
        "version": 1,
        "status": "PASS",
        "implementation_id": implementation_id,
        "stage_id": "surface_validation",
        "language": language,
        "blind_input": {
            "analytic_geometry_metadata_read": False,
            "source_region_manifest_read": False,
        },
        "closed_surface": {
            "file": str(cut_stl),
            "sha256": _sha256(cut_stl),
            "triangle_count": topology["triangle_count"],
            "topology": topology,
        },
        "regions": regions,
        "subregions": subregions,
        "manifest_validation": "PASS",
        "plane_request_validation": "PASS",
    }
