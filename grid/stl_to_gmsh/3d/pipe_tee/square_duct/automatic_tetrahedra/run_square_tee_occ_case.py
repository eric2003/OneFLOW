#!/usr/bin/env python3
"""Generate a square-duct T-junction by OCC Native or OCC-to-STL meshing."""
from __future__ import annotations

import argparse
import json
import shutil
import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[6]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))
from grid.stl_to_gmsh.generate_volume_mesh import generate as generate_volume_mesh
from grid.stl_to_gmsh.converter import inspect_msh4
from grid.stl_to_gmsh.pipe_tee_square_occ import (
    OPERATING_MODES, export_surface, prepare, validate_square_tee_msh_geometry,
)


def _expected_groups(mode: str):
    groups = {(2, "wall"), (3, "fluid_domain")}
    for _port, (_region, subregion) in OPERATING_MODES[mode].items():
        groups.add((2, subregion))
    return groups


def run_case(case_directory: Path, gmsh: str, mesh_size: float = 0.75,
             operating_mode: str = "main_left_branch_inlets",
             meshing_route: str = "direct_occ") -> Path:
    if meshing_route not in {"direct_occ", "stl"}:
        raise ValueError(f"Unsupported OCC T-junction route: {meshing_route}")
    executable = shutil.which(gmsh) or gmsh
    geometry_mesh_size = min(mesh_size, 0.25) if meshing_route == "stl" else mesh_size
    geo, surface_msh, stl = prepare(
        case_directory, executable, geometry_mesh_size, operating_mode,
        preserve_ports=(meshing_route == "stl"),
    )
    output = Path(case_directory).expanduser().resolve() / "results" / "square_tee.msh"
    output.parent.mkdir(parents=True, exist_ok=True)
    if meshing_route == "direct_occ":
        volume_geo = output.with_suffix(".geo")
        volume_geo.write_text(
            geo.read_text(encoding="ascii") + "\nMesh.MshFileVersion = 4.1;\n",
            encoding="ascii",
        )
        try:
            subprocess.run(
                [executable, str(volume_geo), "-3", "-format", "msh4", "-o", str(output)],
                check=True, capture_output=True, text=True,
            )
        except subprocess.CalledProcessError as error:
            detail = error.stderr or error.stdout or str(error)
            raise RuntimeError(f"Gmsh OCC volume meshing failed: {detail[-4000:]}") from error
        summary = inspect_msh4(output)
        actual = {(item["dimension"], item["name"]) for item in summary["physical_groups"]}
        expected = _expected_groups(operating_mode)
        if actual != expected:
            raise RuntimeError(f"OCC Physical Groups {sorted(actual)} do not match {sorted(expected)}")
        counts = {(item["dimension"], item["name"]): item.get("element_count", 0)
                  for item in summary["physical_groups"]}
        empty = [name for name in expected if counts.get(name, 0) <= 0]
        if empty or summary["tetrahedron_elements"] <= 0:
            raise RuntimeError(f"OCC volume mesh contains empty groups or no tetrahedra: {empty}")
        if summary["triangle_elements"] <= 0:
            raise RuntimeError("OCC volume mesh contains no boundary triangles.")
        report = {
            "schema": "oneflow.square-pipe-tee-occ-validation", "version": 1,
            "geometry_source": "occ_native", "geometry_variant": "square_duct",
            "operating_mode": operating_mode, "mesh": str(output),
            "mesh_summary": summary,
        }
        output.with_suffix(".geometry-validation.json").write_text(
            json.dumps(report, indent=2, sort_keys=True) + "\n", encoding="utf-8"
        )
    else:
        try:
            subprocess.run(
                [executable, str(geo), "-2", "-format", "msh2", "-o", str(surface_msh)],
                check=True, capture_output=True, text=True,
            )
        except subprocess.CalledProcessError as error:
            detail = error.stderr or error.stdout or str(error)
            raise RuntimeError(f"Gmsh OCC surface meshing failed: {detail[-4000:]}") from error
        export_surface(surface_msh, stl, operating_mode)
        # Preserve the exact right-angle edges of this analytic square duct.
        # The generic 180-degree curve threshold can let STL reparametrization
        # bridge adjacent planar faces and bevel the T-junction boundary.
        result = generate_volume_mesh(
            stl, output, executable, mesh_size, mesh_size,
            surface_angle_degrees=40.0, curve_angle_degrees=40.0,
        )
        if result.get("validated") is not True:
            raise RuntimeError("OCC-to-STL square T-junction volume meshing failed.")

    # Geometry is a hard contract across routes; a successful mesh and valid
    # Physical Groups are insufficient if the boundary was altered.
    boundary_geometry = validate_square_tee_msh_geometry(output)
    report_path = output.with_suffix(".geometry-validation.json")
    report = {
        "schema": "oneflow.square-pipe-tee-boundary-validation",
        "version": 1,
        "geometry_source": "occ_native" if meshing_route == "direct_occ" else "occ_to_stl",
        "geometry_variant": "square_duct",
        "operating_mode": operating_mode,
        "mesh": str(output),
        "mesh_summary": inspect_msh4(output),
        "boundary_geometry": boundary_geometry,
    }
    report_path.write_text(json.dumps(report, indent=2, sort_keys=True) + "\n", encoding="utf-8")
    return output


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--case-directory", type=Path, required=True)
    parser.add_argument("--gmsh", required=True)
    parser.add_argument("--mesh-size", type=float, default=0.75)
    parser.add_argument("--operating-mode", choices=tuple(OPERATING_MODES), default="main_left_branch_inlets")
    parser.add_argument("--meshing-route", choices=("direct_occ", "stl"), default="direct_occ")
    args = parser.parse_args()
    try:
        mesh = run_case(args.case_directory, args.gmsh, args.mesh_size,
                        args.operating_mode, args.meshing_route)
    except (OSError, ValueError, RuntimeError, subprocess.CalledProcessError) as error:
        parser.exit(2, f"Square OCC T-junction Case failed: {error}\n")
    print(f"PASS: generated {mesh}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
