#!/usr/bin/env python3
"""Gmsh-native parametrizable-patch experiment for a closed, region-labelled STL."""
from __future__ import annotations

import argparse
import hashlib
import json
import math
import time
from pathlib import Path
import sys
import subprocess
import traceback

ROOT = Path(__file__).resolve().parents[6]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from grid.stl_import.reader import read_stl
from grid.stl_to_gmsh.converter import inspect_msh4
from grid.stl_to_gmsh.region_provenance import (
    build_source_region_index, map_gmsh_surface_regions, triangle_key,
)


REGIONS = ("wall", "inflow", "outflow")


def run_experiment(stl: Path, region_manifest_path: Path, output: Path, mesh_size: float,
                   angle_degrees: float, curve_angle_degrees: float):
    import gmsh

    stl = stl.expanduser().resolve()
    region_manifest_path = region_manifest_path.expanduser().resolve()
    output = output.expanduser().resolve()
    if not stl.is_file() or not region_manifest_path.is_file():
        raise FileNotFoundError("STL and unified region manifest must both exist")
    for value, name in ((mesh_size, "mesh_size"), (angle_degrees, "angle_degrees"),
                        (curve_angle_degrees, "curve_angle_degrees")):
        if not math.isfinite(value) or value <= 0:
            raise ValueError(f"{name} must be positive and finite")
    triangles = read_stl(stl)
    manifest = json.loads(region_manifest_path.read_text(encoding="utf-8"))
    digest = hashlib.sha256(stl.read_bytes()).hexdigest()
    if digest != manifest.get("closed_surface_sha256"):
        raise ValueError("closed STL checksum does not match the unified region manifest")
    source_index = build_source_region_index(triangles, manifest, REGIONS)
    output.parent.mkdir(parents=True, exist_ok=True)
    geo_path = output.with_suffix(".geo_unrolled")
    report_path = output.with_suffix(".report.json")
    report_path.unlink(missing_ok=True)
    output.unlink(missing_ok=True)
    geo_path.unlink(missing_ok=True)
    started = time.monotonic()
    initialized = False
    try:
        gmsh.initialize()
        initialized = True
        gmsh.option.setNumber("General.Terminal", 1)
        gmsh.option.setNumber("Mesh.MshFileVersion", 4.1)
        gmsh.option.setNumber("Mesh.Binary", 0)
        gmsh.option.setNumber("Mesh.ElementOrder", 1)
        gmsh.option.setNumber("Mesh.MeshSizeMin", mesh_size)
        gmsh.option.setNumber("Mesh.MeshSizeMax", mesh_size)
        gmsh.option.setNumber("Mesh.MeshSizeFromPoints", 1)
        gmsh.option.setNumber("Mesh.MeshSizeFromCurvature", 0)
        gmsh.option.setNumber("Mesh.MeshSizeExtendFromBoundary", 1)
        gmsh.open(str(stl))
        gmsh.model.mesh.classifySurfaces(
            math.radians(angle_degrees), boundary=True,
            forReparametrization=True, curveAngle=math.radians(curve_angle_degrees),
        )
        gmsh.model.mesh.createGeometry()
        surface_tags = [tag for dim, tag in gmsh.model.getEntities(2)]
        if not surface_tags:
            raise ValueError("Gmsh surface classifier produced no surface entities")
        entity_regions, provenance_report = map_gmsh_surface_regions(
            gmsh, surface_tags, source_index, REGIONS
        )
        surface_loop = gmsh.model.geo.addSurfaceLoop(surface_tags)
        volume = gmsh.model.geo.addVolume([surface_loop])
        gmsh.model.geo.synchronize()
        for region in REGIONS:
            physical = gmsh.model.addPhysicalGroup(2, entity_regions[region])
            gmsh.model.setPhysicalName(2, physical, region)
        physical_volume = gmsh.model.addPhysicalGroup(3, [volume])
        gmsh.model.setPhysicalName(3, physical_volume, "fluid_domain")
        gmsh.model.mesh.generate(3)
        gmsh.write(str(output))
        gmsh.write(str(geo_path))
        mesh_check = inspect_msh4(output)
        expected_groups = {
            (2, "wall"), (2, "inflow"), (2, "outflow"), (3, "fluid_domain")
        }
        actual_groups = {
            (group["dimension"], group["name"])
            for group in mesh_check["physical_groups"]
        }
        if actual_groups != expected_groups:
            raise ValueError(
                f"MSH physical groups differ from the required contract: {sorted(actual_groups)}"
            )
        empty_groups = [
            group["name"] for group in mesh_check["physical_groups"]
            if group["element_count"] <= 0
        ]
        if empty_groups:
            raise ValueError(f"MSH contains empty physical groups: {empty_groups}")
        report = {
            "status": "PASS",
            "route": "gmsh_classified_parametrizable_patches",
            "gmsh_version": gmsh.option.getString("General.Version"),
            "input_stl": str(stl),
            "input_stl_sha256": digest,
            "region_manifest": str(region_manifest_path),
            "region_manifest_sha256": hashlib.sha256(region_manifest_path.read_bytes()).hexdigest(),
            "mesh_size": mesh_size,
            "classification_angle_degrees": angle_degrees,
            "curve_angle_degrees": curve_angle_degrees,
            "for_reparametrization": True,
            **provenance_report,
            "physical_groups": {
                **{name: len(entity_regions[name]) for name in REGIONS},
                "fluid_domain": 1,
            },
            "mesh": mesh_check,
            "artifacts": {"mesh": str(output), "geometry": str(geo_path)},
            "elapsed_seconds": time.monotonic() - started,
        }
        if mesh_check["tetrahedron_elements"] <= 0:
            raise ValueError("Gmsh produced no TETRA_4 volume elements")
        if mesh_check["tetrahedral_topology"] is None:
            raise ValueError("MSH tetrahedral boundary topology was not validated")
        report_path.write_text(json.dumps(report, indent=2, sort_keys=True) + "\n", encoding="utf-8")
        return report
    except Exception as error:
        report = {
            "status": "FAIL", "route": "gmsh_classified_parametrizable_patches",
            "input_stl": str(stl), "mesh_size": mesh_size,
            "classification_angle_degrees": angle_degrees,
            "curve_angle_degrees": curve_angle_degrees,
            "error_type": type(error).__name__, "error": str(error),
            "traceback": traceback.format_exc(),
            "elapsed_seconds": time.monotonic() - started,
        }
        report_path.write_text(json.dumps(report, indent=2, sort_keys=True) + "\n", encoding="utf-8")
        raise
    finally:
        if initialized:
            gmsh.finalize()


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--stl", type=Path, required=True)
    parser.add_argument("--region-manifest", type=Path, required=True,
                        help="Unified region_manifest_unified.json")
    parser.add_argument("--output", type=Path, required=True, help="Output MSH 4.1 path")
    parser.add_argument("--mesh-size", type=float, default=0.20)
    parser.add_argument("--angle-degrees", type=float, default=40.0)
    parser.add_argument("--curve-angle-degrees", type=float, default=180.0)
    parser.add_argument("--timeout-seconds", type=float, default=600.0)
    parser.add_argument("--worker", action="store_true", help=argparse.SUPPRESS)
    args = parser.parse_args()
    command = [
        sys.executable, str(Path(__file__).resolve()), "--worker",
        "--stl", str(args.stl), "--region-manifest", str(args.region_manifest),
        "--output", str(args.output), "--mesh-size", str(args.mesh_size),
        "--angle-degrees", str(args.angle_degrees),
        "--curve-angle-degrees", str(args.curve_angle_degrees),
    ]
    if args.worker:
        try:
            report = run_experiment(
                args.stl, args.region_manifest, args.output, args.mesh_size,
                args.angle_degrees, args.curve_angle_degrees,
            )
        except Exception as error:
            parser.exit(1, f"S-bend Gmsh patch experiment failed: {error}\n")
        print(json.dumps(report, indent=2))
        return
    if not math.isfinite(args.timeout_seconds) or args.timeout_seconds <= 0:
        parser.error("--timeout-seconds must be positive and finite")
    try:
        result = subprocess.run(
            command, check=True, capture_output=True, text=True,
            timeout=args.timeout_seconds,
        )
    except subprocess.TimeoutExpired:
        report_path = args.output.with_suffix(".report.json")
        report_path.parent.mkdir(parents=True, exist_ok=True)
        report_path.write_text(json.dumps({
            "status": "FAIL", "failure_stage": "timeout",
            "timeout_seconds": args.timeout_seconds,
            "error": "Gmsh patch experiment exceeded its time limit",
        }, indent=2) + "\n", encoding="utf-8")
        parser.exit(124, f"S-bend Gmsh patch experiment timed out after {args.timeout_seconds}s\n")
    except subprocess.CalledProcessError as error:
        sys.stderr.write(error.stdout or "")
        sys.stderr.write(error.stderr or "")
        parser.exit(error.returncode, "S-bend Gmsh patch experiment failed\n")
    print(result.stdout, end="")

if __name__ == "__main__":
    main()
