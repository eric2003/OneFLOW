"""Command-line adapter for blind-input generic STL surface cutting."""
from __future__ import annotations

import argparse
import hashlib
import json
import math
from pathlib import Path

from grid.stl_import.reader import read_stl
from grid.stl_import.surface_cut_diagnostics import (
    build_cut_surface_diagnostics, write_cut_surface_diagnostics,
)
from tools.verification.implementation_events import ImplementationStageEvent
from grid.stl_import.surface_cut import (
    cut_closed_surface_between_planes, cut_closed_surface_by_planes,
)
from grid.stl_import.surface_regions import (
    write_cut_artifacts, write_geometry_only_multi_cut_artifacts,
    write_multi_cut_artifacts,
)


def _vector(values: list[float], label: str) -> tuple[float, float, float]:
    if len(values) != 3 or not all(math.isfinite(value) for value in values):
        raise ValueError(f"{label} requires three finite coordinates")
    return (values[0], values[1], values[2])


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input", required=True, type=Path)
    parser.add_argument("--output-directory", required=True, type=Path)
    parser.add_argument("--planes-json", type=Path, help="JSON file containing an arbitrary named plane list.")
    parser.add_argument("--inlet-point", nargs=3, type=float)
    parser.add_argument("--inlet-normal", nargs=3, type=float)
    parser.add_argument("--outlet-point", nargs=3, type=float)
    parser.add_argument("--outlet-normal", nargs=3, type=float)
    parser.add_argument("--inlet-keep", choices=("positive", "negative"), default="positive")
    parser.add_argument("--outlet-keep", choices=("positive", "negative"), default="negative")
    parser.add_argument("--tolerance", type=float, default=None)
    parser.add_argument("--generate-caps", action=argparse.BooleanOptionalAction, default=None)
    parser.add_argument("--regenerate-coincident-caps", action="store_true",
                        help="remove coincident source caps and triangulate their cut loops anew")
    parser.add_argument(
        "--source-vertex-policy", choices=("preserve", "snap"), default=None,
        help="preserve original STL vertex coordinates (default) or snap near-plane vertices",
    )
    parser.add_argument("--events-file", type=Path)
    parser.add_argument("--implementation-id", default="generic_planar_cut")
    parser.add_argument("--stage-id", default="surface_cut")
    return parser


def _write_report(output: Path, report: dict) -> None:
    diagnostics = report.pop("surface_diagnostics", None)
    if diagnostics is not None:
        diagnostics_path = output / "surface_cut_diagnostics.json"
        write_cut_surface_diagnostics(diagnostics_path, diagnostics)
        report.setdefault("artifacts", {})["surface_diagnostics"] = str(diagnostics_path)
        report["cut_edge_summary"] = diagnostics["cut_edge_summary"]
    report_path = output / "cut_report.json"
    report_path.write_text(json.dumps(report, indent=2) + "\n", encoding="utf-8")
    print(json.dumps(report, indent=2))


def _run_multi_plane(args, source_path: Path, output: Path) -> dict:
    planes_path = args.planes_json.expanduser().resolve()
    if not planes_path.is_file():
        raise ValueError(f"Cutting-plane JSON does not exist: {planes_path}")
    document = json.loads(planes_path.read_text(encoding="utf-8"))
    if (
        not isinstance(document, dict)
        or document.get("schema") != "oneflow.generic-multi-plane-cut-request"
        or document.get("version") != 1
        or not isinstance(document.get("planes"), list)
    ):
        raise ValueError("planes-json must use the oneflow.generic-multi-plane-cut-request v1 schema")
    planes = document["planes"]
    if any(not isinstance(plane, dict) for plane in planes):
        raise ValueError("every cutting-plane record must be an object")
    source = read_stl(source_path)
    tolerance = args.tolerance if args.tolerance is not None else document.get("tolerance", 1.0e-8)
    generate_caps = (
        args.generate_caps
        if args.generate_caps is not None
        else document.get("generate_caps", True)
    )
    regenerate_coincident_caps = (
        args.regenerate_coincident_caps
        or document.get("regenerate_coincident_caps", False)
    )
    if not isinstance(regenerate_coincident_caps, bool):
        raise ValueError("regenerate_coincident_caps must be boolean")
    source_vertex_policy = (
        args.source_vertex_policy
        or document.get("source_vertex_policy", "preserve")
    )
    if source_vertex_policy not in ("preserve", "snap"):
        raise ValueError("source_vertex_policy must be 'preserve' or 'snap'")
    result = cut_closed_surface_by_planes(
        source, planes, tolerance=tolerance, generate_caps=generate_caps,
        force_regenerate_coincident_caps=regenerate_coincident_caps,
        source_vertex_policy=source_vertex_policy,
    )
    if not result["closed_surface_is_closed"]:
        raise ValueError(
            "multi-plane volume-mesh input must be closed; enable cap generation "
            "or supply a complete set of reusable source caps"
        )
    # Canonical v1 stores each boundary on its plane. The former top-level
    # array and legacy per-plane fields remain readable for compatibility.
    assignments = document.get("region_assignments")
    assignment_by_plane = {}
    cap_regions = {}
    if assignments is not None:
        if any("boundary" in plane for plane in planes):
            raise ValueError("do not mix nested plane boundaries and region_assignments")
        if not isinstance(assignments, list):
            raise ValueError("region_assignments must be a JSON array")
        for assignment in assignments:
            if not isinstance(assignment, dict):
                raise ValueError("every region assignment must be an object")
            plane_name = assignment.get("plane_name")
            subregion = assignment.get("subregion_name")
            parent = assignment.get("parent_region")
            if plane_name not in {plane["name"] for plane in planes}:
                raise ValueError(f"region assignment references unknown plane: {plane_name}")
            if not isinstance(subregion, str) or not subregion:
                raise ValueError("region assignment subregion_name must be a non-empty string")
            if not isinstance(parent, str) or not parent:
                raise ValueError(f"{plane_name} must map to a non-empty parent_region")
            if plane_name in assignment_by_plane:
                raise ValueError(f"duplicate region assignment for plane: {plane_name}")
            assignment_by_plane[plane_name] = subregion
            cap_regions[subregion] = parent
    else:
        for plane in planes:
            boundary = plane.get("boundary")
            if boundary is None and ("subregion" in plane or "parent_region" in plane):
                if "subregion" not in plane or "parent_region" not in plane:
                    raise ValueError("legacy plane region fields must be provided together")
                boundary = {"subregion_name": plane["subregion"], "parent_region": plane["parent_region"]}
            if boundary is None:
                continue
            if not isinstance(boundary, dict):
                raise ValueError(f"plane {plane.get('name')} boundary must be an object")
            subregion = boundary.get("subregion_name")
            parent = boundary.get("parent_region")
            if not isinstance(subregion, str) or not subregion:
                raise ValueError("boundary subregion_name must be a non-empty string")
            if not isinstance(parent, str) or not parent:
                raise ValueError("boundary parent_region must be a non-empty string")
            assignment_by_plane[plane["name"]] = subregion
            cap_regions[subregion] = parent
    plane_names = {plane["name"] for plane in planes}
    if assignment_by_plane and set(assignment_by_plane) != plane_names:
        missing = sorted(plane_names - set(assignment_by_plane))
        raise ValueError("region assignments must cover every cut plane or none; missing: " + ", ".join(missing))
    if len(cap_regions) != len(assignment_by_plane):
        raise ValueError("multi-plane subregion names must be unique")
    if assignment_by_plane:
        cap_triangles = {p["name"]: result["cap_triangles"][p["name"]] for p in planes}
        cap_triangles = {assignment_by_plane[name]: triangles for name, triangles in cap_triangles.items()}
        paths = write_multi_cut_artifacts(output, result["side_triangles"], cap_triangles, cap_regions)
        cap_report = {
            subregion: {"reused_from_source": result["planes"][plane_name]["cap_reused"],
                        "generated": result["planes"][plane_name]["cap_generated"],
                        "omitted": result["planes"][plane_name]["cap_omitted"],
                        "region": cap_regions[subregion]}
            for plane_name, subregion in assignment_by_plane.items()
        }
        next_step = "Open closed_surface.stl in STL to Gmsh; region_manifest.json preserves configured aggregate regions and named subregions."
    else:
        cap_triangles = {p["name"]: result["cap_triangles"][p["name"]] for p in planes}
        paths = write_geometry_only_multi_cut_artifacts(output, result["side_triangles"], cap_triangles, result["closed_triangles"])
        cap_report = {
            p["name"]: {"reused_from_source": result["planes"][p["name"]]["cap_reused"],
                        "generated": result["planes"][p["name"]]["cap_generated"],
                        "omitted": result["planes"][p["name"]]["cap_omitted"],
                        "region": None}
            for p in planes
        }
        next_step = "Geometry-only cut completed. Assign physical-region roles downstream before volume meshing."
    diagnostics = build_cut_surface_diagnostics(
        source, result["side_triangles"], planes,
        relative_near_tolerance=1.0e-6,
        intersection_tolerance=max(tolerance, 1.0e-12),
    )
    report = {
        "surface_diagnostics": diagnostics,
        "operation": "generic_multi_plane_stl_surface_cut",
        "input_stl": str(source_path),
        "input_stl_sha256": hashlib.sha256(source_path.read_bytes()).hexdigest(),
        "planes_json": str(planes_path),
        "analytic_geometry_metadata_read": False,
        "source_region_manifest_read": False,
        "generate_caps": generate_caps,
        "regenerate_coincident_caps": regenerate_coincident_caps,
        "source_vertex_policy": source_vertex_policy,
        "closed_surface_is_closed": result["closed_surface_is_closed"],
        "open_boundary_edge_count": result["open_boundary_edge_count"],
        "cutting_planes": result["planes"],
        "boundary_vertex_ids": result["boundary_vertex_ids"],
        "boundary_edge_ids": result["boundary_edge_ids"],
        "boundary_vertex_provenance": result["boundary_vertex_provenance"],
        "source_edge_count": result["source_edge_count"],
        "source_edge_records": result["source_edge_records"],
        "port_parent_regions": cap_regions if assignment_by_plane else None,
        "boundary_mapping_present": bool(assignment_by_plane),
        "tolerance": tolerance,
        "counts": {
            **{
                key: result[key] for key in (
                    "source_triangle_count", "side_triangle_count",
                    "removed_degenerate_triangle_count", "welded_vertex_count",
                )
            },
            "wall_triangle_count": result["side_triangle_count"],
            "closed_surface_triangle_count": len(result["closed_triangles"]),
            "cut_plane_cap_triangle_counts": {
                name: len(triangles)
                for name, triangles in result["cap_triangles"].items()
            },
        },
        "caps": cap_report,
        "artifacts": paths,
        "next_step": next_step,
    }
    return report


def _run_two_plane(args, source_path: Path, output: Path) -> dict:
    if any(value is None for value in (
        args.inlet_point, args.inlet_normal, args.outlet_point, args.outlet_normal,
    )):
        raise ValueError(
            "the two-plane mode requires --inlet-point, --inlet-normal, "
            "--outlet-point and --outlet-normal"
        )
    source = read_stl(source_path)
    tolerance = args.tolerance if args.tolerance is not None else 1.0e-8
    generate_caps = args.generate_caps if args.generate_caps is not None else True
    result = cut_closed_surface_between_planes(
        source,
        _vector(args.inlet_point, "inlet point"),
        _vector(args.inlet_normal, "inlet normal"),
        _vector(args.outlet_point, "outlet point"),
        _vector(args.outlet_normal, "outlet normal"),
        tolerance=tolerance,
        inlet_keep_positive=args.inlet_keep == "positive",
        outlet_keep_positive=args.outlet_keep == "positive",
        generate_caps=generate_caps,
        source_vertex_policy=args.source_vertex_policy or "preserve",
    )
    if result["closed_surface_is_closed"]:
        (output / "cut_surface.stl").unlink(missing_ok=True)
        artifacts = {
            "wall": result["side_triangles"],
            "inlet": result["inlet_cap_triangles"],
            "outlet": result["outlet_cap_triangles"],
            "closed_surface": result["closed_triangles"],
        }
        paths = write_cut_artifacts(output, artifacts)
    else:
        from grid.stl_import.surface_regions import write_ascii_stl
        for stale_name in ("wall.stl", "inlet.stl", "outlet.stl", "closed_surface.stl", "region_manifest.json"):
            (output / stale_name).unlink(missing_ok=True)
        open_surface_path = output / "cut_surface.stl"
        write_ascii_stl(open_surface_path, result["closed_triangles"], "cut_surface")
        paths = {"wall": str(output / "wall.stl"), "cut_surface": str(open_surface_path)}
        write_ascii_stl(Path(paths["wall"]), result["side_triangles"], "wall")
        if result["inlet_cap_triangles"]:
            paths["inlet"] = str(output / "inlet.stl")
            write_ascii_stl(Path(paths["inlet"]), result["inlet_cap_triangles"], "inlet")
        if result["outlet_cap_triangles"]:
            paths["outlet"] = str(output / "outlet.stl")
            write_ascii_stl(Path(paths["outlet"]), result["outlet_cap_triangles"], "outlet")
    region_manifest_path = Path(paths["region_manifest"]) if "region_manifest" in paths else None
    diagnostic_planes = [
        {
            "name": "inlet",
            "point": args.inlet_point,
            "normal": args.inlet_normal,
            "keep_positive": args.inlet_keep == "positive",
        },
        {
            "name": "outlet",
            "point": args.outlet_point,
            "normal": args.outlet_normal,
            "keep_positive": args.outlet_keep == "positive",
        },
    ]
    diagnostics = build_cut_surface_diagnostics(
        source, result["side_triangles"], diagnostic_planes,
        relative_near_tolerance=1.0e-6,
        intersection_tolerance=max(tolerance, 1.0e-12),
    )
    return {
        "surface_diagnostics": diagnostics,
        "operation": "generic_stl_surface_cut",
        "input_stl": str(source_path),
        "analytic_geometry_metadata_read": False,
        "source_region_manifest_read": False,
        "generate_caps": generate_caps,
        "source_vertex_policy": args.source_vertex_policy or "preserve",
        "closed_surface_is_closed": result["closed_surface_is_closed"],
        "open_boundary_edge_count": result["open_boundary_edge_count"],
        "cutting_planes": {
            "inlet": {
                "point": args.inlet_point, "normal": args.inlet_normal,
                "keep": args.inlet_keep,
            },
            "outlet": {
                "point": args.outlet_point, "normal": args.outlet_normal,
                "keep": args.outlet_keep,
            },
        },
        "tolerance": tolerance,
        "counts": {
            key: result[key] for key in (
                "source_triangle_count", "side_triangle_count",
                "inlet_loop_vertex_count", "outlet_loop_vertex_count",
                "inlet_cap_triangle_count", "outlet_cap_triangle_count",
            )
        },
        "caps": {
            "inlet": {"reused_from_source": result["inlet_cap_reused"], "generated": result["inlet_cap_generated"], "omitted": not bool(result["inlet_cap_triangles"]), "region": "inflow" if result["inlet_cap_triangles"] else None},
            "outlet": {"reused_from_source": result["outlet_cap_reused"], "generated": result["outlet_cap_generated"], "omitted": not bool(result["outlet_cap_triangles"]), "region": "outflow" if result["outlet_cap_triangles"] else None},
        },
        "artifacts": {**paths, **({"region_manifest": str(region_manifest_path)} if region_manifest_path else {})},
        "next_step": ("Open closed_surface.stl in STL to Gmsh; region_manifest.json preserves wall/inflow/outflow Physical Groups." if result["closed_surface_is_closed"] else "Open cut_surface.stl is intentionally not volume-meshable until the missing end caps are reconstructed."),
    }


def main(argv: list[str] | None = None) -> int:
    args = build_parser().parse_args(argv)
    source_path = args.input.expanduser().resolve()
    output = args.output_directory.expanduser().resolve()
    if not source_path.is_file():
        raise SystemExit(f"Input STL does not exist: {source_path}")
    output.mkdir(parents=True, exist_ok=True)
    if args.events_file is None:
        if args.planes_json is not None:
            if any(value is not None for value in (
                args.inlet_point, args.inlet_normal, args.outlet_point, args.outlet_normal,
            )):
                raise SystemExit("Do not mix --planes-json with the two-plane inlet/outlet options.")
            report = _run_multi_plane(args, source_path, output)
        else:
            report = _run_two_plane(args, source_path, output)
    else:
        with ImplementationStageEvent(
            args.events_file, args.stage_id, implementation_id=args.implementation_id,
            module="grid.stl_import.cut_surface_cli",
        ):
            if args.planes_json is not None:
                if any(value is not None for value in (
                    args.inlet_point, args.inlet_normal, args.outlet_point, args.outlet_normal,
                )):
                    raise SystemExit("Do not mix --planes-json with the two-plane inlet/outlet options.")
                report = _run_multi_plane(args, source_path, output)
            else:
                report = _run_two_plane(args, source_path, output)
    _write_report(output, report)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
