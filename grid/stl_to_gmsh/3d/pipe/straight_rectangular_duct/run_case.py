from __future__ import annotations

import argparse
import contextlib
import hashlib
import io
import json
import math
import shutil
import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[5]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))
GEO = ROOT / "grid/stl_to_gmsh/3d/pipe/straight_rectangular_duct/geometry/python"
if str(GEO) not in sys.path:
    sys.path.insert(0, str(GEO))

from generate_rectangular_duct import generate
from grid.stl_import.cut_surface_cli import main as cut_main
from grid.stl_import.reader import read_stl
from grid.stl_import.surface_regions import write_ascii_stl
from grid.stl_to_gmsh.region_surface_patches import group_coplanar_connected_triangles
from grid.stl_to_gmsh.converter import inspect_msh4
from grid.stl_to_gmsh.generate_volume_mesh import generate as mesh_stl
from grid.stl_to_gmsh.gmsh_msh import GmshMshError, read_surface_triangles
from grid.stl_to_gmsh.swept_surface import write_binary_stl

GROUPS = {(2, "wall"), (2, "inflow"), (2, "outflow"), (3, "fluid_domain")}
SURFACE_GROUPS = ("wall", "inflow", "outflow")


def geo_text(mesh_size: float) -> str:
    length, width, height = 4.0, 1.0, 0.8
    epsilon = 1.0e-4
    return "\n".join([
        'SetFactory("OpenCASCADE");',
        f"Mesh.MeshSizeMin={mesh_size};",
        f"Mesh.MeshSizeMax={mesh_size};",
        "Mesh.MshFileVersion=4.1;",
        "Mesh.Binary=0;",
        f"Box(1)={{0,{-width / 2},{-height / 2},{length},{width},{height}}};",
        "fluid[]={1};",
        "boundary[]=Abs(Boundary{Volume{fluid[]};});",
        f"inlet[]=Surface In BoundingBox{{{-epsilon},{-width},{-height},{epsilon},{width},{height}}};",
        f"outlet[]=Surface In BoundingBox{{{length-epsilon},{-width},{-height},{length+epsilon},{width},{height}}};",
        "wall[]=boundary[]; wall[]-=inlet[]; wall[]-=outlet[];",
        'Physical Surface("wall",1)={wall[]};',
        'Physical Surface("inflow",2)={inlet[]};',
        'Physical Surface("outflow",3)={outlet[]};',
        'Physical Volume("fluid_domain",1)={fluid[]};',
        "",
    ])


def export_msh_surface(source: Path, stl: Path) -> dict:
    """Export OCC TRI_3 surface entities using their Physical Surface names."""
    try:
        nodes, groups, version = read_surface_triangles(source)
    except GmshMshError as exc:
        raise RuntimeError(f"cannot read OCC intermediate MSH mesh: {exc}") from exc
    missing = [name for name in SURFACE_GROUPS if not groups.get(name)]
    if missing:
        raise RuntimeError(f"OCC MSH {version} is missing Physical Surface patches: {missing}")

    used_tags = sorted({
        node for name in SURFACE_GROUPS
        for triangle in groups[name] for node in triangle
    })
    node_index = {tag: index for index, tag in enumerate(used_tags)}
    vertices = [nodes[tag] for tag in used_tags]
    all_faces = [
        tuple(node_index[tag] for tag in triangle)
        for name in SURFACE_GROUPS for triangle in groups[name]
    ]
    stl.parent.mkdir(parents=True, exist_ok=True)
    write_binary_stl(stl, vertices, all_faces, "OCC rectangular duct")

    records = {}
    for name in SURFACE_GROUPS:
        patch_path = stl.parent / f"{stl.stem}.{name}.stl"
        patch_faces = [
            tuple(node_index[tag] for tag in triangle) for triangle in groups[name]
        ]
        write_binary_stl(patch_path, vertices, patch_faces, name)
        records[name] = {
            "file": patch_path.name,
            "triangle_count": len(patch_faces),
            "sha256": hashlib.sha256(patch_path.read_bytes()).hexdigest(),
        }
    manifest = {
        "schema": "oneflow.stl-surface-regions",
        "version": 1,
        "source_msh_format": version,
        "closed_surface_file": stl.name,
        "closed_surface_sha256": hashlib.sha256(stl.read_bytes()).hexdigest(),
        "regions": records,
    }
    manifest_path = stl.parent / "region_manifest.json"
    manifest_path.write_text(
        json.dumps(manifest, indent=2, sort_keys=True) + "\n", encoding="utf-8"
    )
    return {
        "source_msh_format": version,
        "node_count": len(vertices),
        "surface_triangle_count": len(all_faces),
        "region_triangle_counts": {name: len(groups[name]) for name in SURFACE_GROUPS},
        "region_manifest": str(manifest_path),
    }



def ensure_rectangular_wall_subregions(manifest_path: Path) -> dict:
    """Write four explicit coplanar wall patches while retaining the wall parent region."""
    manifest_path = Path(manifest_path)
    manifest = json.loads(manifest_path.read_text(encoding="utf-8"))
    regions = manifest.get("regions", {})
    wall_record = regions.get("wall")
    if not isinstance(wall_record, dict):
        raise RuntimeError("rectangular duct region manifest is missing its wall patch")
    wall_path = manifest_path.parent / wall_record["file"]
    triangles = read_stl(wall_path)
    points = [point for triangle in triangles for point in triangle]
    scale = max(
        max(point[axis] for point in points) - min(point[axis] for point in points)
        for axis in range(3)
    )
    tolerance = max(1.0e-10, scale * 1.0e-9)
    bounds = {
        axis: (
            min(point[axis] for point in points),
            max(point[axis] for point in points),
        )
        for axis in (1, 2)
    }
    expected = {
        "wall_y_min": (1, bounds[1][0]),
        "wall_y_max": (1, bounds[1][1]),
        "wall_z_min": (2, bounds[2][0]),
        "wall_z_max": (2, bounds[2][1]),
    }
    subregions = {}
    for indices in group_coplanar_connected_triangles(triangles, tolerance):
        patch = [triangles[index] for index in indices]
        constant_axes = [
            axis for axis in (1, 2)
            if all(
                abs(point[axis] - patch[0][0][axis]) <= tolerance
                for triangle in patch for point in triangle
            )
        ]
        if len(constant_axes) != 1:
            raise RuntimeError("each rectangular wall patch must lie on exactly one Y/Z plane")
        axis = constant_axes[0]
        coordinate = sum(
            point[axis] for triangle in patch for point in triangle
        ) / (3 * len(patch))
        matches = [
            name for name, (expected_axis, expected_coordinate) in expected.items()
            if axis == expected_axis and abs(coordinate - expected_coordinate) <= tolerance
        ]
        if len(matches) != 1:
            raise RuntimeError(
                f"unexpected rectangular wall patch plane: axis={axis}, coordinate={coordinate}"
            )
        name = matches[0]
        if name in subregions:
            raise RuntimeError(f"rectangular wall plane is represented by multiple patches: {name}")
        surface_stem = Path(manifest.get("closed_surface_file", wall_path.name)).stem
        patch_path = manifest_path.parent / f"{surface_stem}.{name}.stl"
        write_ascii_stl(patch_path, patch, name)
        subregions[name] = {
            "file": patch_path.name,
            "triangle_count": len(patch),
            "sha256": hashlib.sha256(patch_path.read_bytes()).hexdigest(),
            "parent_region": "wall",
            "plane_axis": ("x", "y", "z")[axis],
            "plane_coordinate": expected[name][1],
        }
    if set(subregions) != set(expected):
        raise RuntimeError(
            "rectangular duct must contain exactly four connected planar wall patches; "
            f"found {sorted(subregions)}"
        )
    manifest["subregions"] = subregions
    manifest_path.write_text(
        json.dumps(manifest, indent=2, sort_keys=True) + "\\n", encoding="utf-8"
    )
    return {
        "patch_count": len(subregions),
        "patch_triangle_counts": {
            name: record["triangle_count"] for name, record in sorted(subregions.items())
        },
        "plane_coordinates": {
            name: record["plane_coordinate"] for name, record in sorted(subregions.items())
        },
    }

def run_case(
    case_dir: Path, gmsh: str, mesh_size: float = 0.25,
    route: str = "manual_stl", gmsh_algorithm_3d: int = 4,
    region_surface_topology: str = "preserve",
) -> Path:
    if not math.isfinite(mesh_size) or mesh_size <= 0:
        raise ValueError("mesh_size must be positive")
    if route not in {"occ_native", "occ_to_stl", "manual_stl", "generic_planar_cut"}:
        raise ValueError(route)

    case = Path(case_dir).expanduser().resolve()
    input_dir, output_dir = case / "input", case / "results"
    input_dir.mkdir(parents=True, exist_ok=True)
    output_dir.mkdir(parents=True, exist_ok=True)
    mesh = output_dir / "rectangular_duct.msh"
    geo = input_dir / "rectangular_duct.geo"
    stl = input_dir / "rectangular_duct.stl"
    executable = shutil.which(gmsh) or gmsh
    mesh.unlink(missing_ok=True)
    mesh.with_suffix(".report.json").unlink(missing_ok=True)
    wall_patch_report = None

    if route == "occ_native":
        geo.write_text(geo_text(mesh_size), encoding="utf-8")
        subprocess.run(
            [
                executable, str(geo), "-nt", "1",
                "-setnumber", "Mesh.Algorithm3D", str(gmsh_algorithm_3d),
                "-setnumber", "Mesh.RandomFactor3D", "0.0",
                "-setnumber", "Mesh.RandomSeed", "1",
                "-3", "-format", "msh4", "-o", str(mesh),
            ],
            cwd=ROOT, check=True, capture_output=True, text=True,
            timeout=120.0,
        )
    else:
        if route == "occ_to_stl":
            geo.write_text(geo_text(mesh_size), encoding="utf-8")
            surface_mesh = input_dir / "occ_surface.msh"
            subprocess.run(
                [executable, str(geo), "-nt", "1", "-2", "-format", "msh4", "-o", str(surface_mesh)],
                cwd=ROOT, check=True, capture_output=True, text=True,
                timeout=120.0,
            )
            export_msh_surface(surface_mesh, stl)
        else:
            generate(stl)

        if route == "generic_planar_cut":
            cut_dir = input_dir / "generic_planar_cut"
            shutil.rmtree(cut_dir, ignore_errors=True)
            arguments = [
                "--input", str(stl), "--output-directory", str(cut_dir),
                "--inlet-point", "0.05", "0", "0", "--inlet-normal", "1", "0", "0",
                "--outlet-point", "3.95", "0", "0", "--outlet-normal", "1", "0", "0",
                "--inlet-keep", "positive", "--outlet-keep", "negative",
            ]
            with contextlib.redirect_stdout(io.StringIO()):
                code = cut_main(arguments)
            if code:
                raise RuntimeError(f"Generic Circular Cut failed: {code}")
            stl = cut_dir / "closed_surface.stl"

        wall_patch_report = ensure_rectangular_wall_subregions(
            stl.parent / "region_manifest.json"
        )
        report = mesh_stl(
            stl, mesh, executable, mesh_size, mesh_size,
            gmsh_num_threads=1, gmsh_algorithm_3d=gmsh_algorithm_3d,
            gmsh_random_factor_3d=0.0, gmsh_random_seed=1,
            gmsh_timeout_seconds=120.0,
            region_surface_topology=region_surface_topology,
        )
        if report.get("validated") is not True:
            raise RuntimeError("Region-aware STL mesher did not validate")

    summary = inspect_msh4(mesh)
    groups = {(item["dimension"], item["name"]) for item in summary["physical_groups"]}
    if groups != GROUPS:
        raise RuntimeError(f"Physical Groups mismatch: {groups}")
    counts = {
        (item["dimension"], item["name"]): item.get("element_count", 0)
        for item in summary["physical_groups"]
    }
    if any(counts.get(group, 0) <= 0 for group in GROUPS):
        raise RuntimeError("One or more required Physical Groups contain no elements")
    if not summary["tetrahedron_elements"]:
        raise RuntimeError("volume mesh contains no TETRA_4 elements")

    result = {
        "schema": "oneflow.straight-rectangular-duct.route-validation",
        "version": 1,
        "route": route,
        "geometry_source": "occ" if route in {"occ_native", "occ_to_stl"} else "manual_stl",
        "gmsh_algorithm_3d": gmsh_algorithm_3d,
        "gmsh_timeout_seconds": 120.0,
        "region_surface_topology": region_surface_topology,
        "surface_operation": "generic_planar_cut" if route == "generic_planar_cut" else None,
        "wall_surface_patches": wall_patch_report,
        "mesh_file": str(mesh),
        "mesh_summary": summary,
        "validated": True,
    }
    (output_dir / "rectangular_duct.route-report.json").write_text(
        json.dumps(result, indent=2, sort_keys=True) + "\n", encoding="utf-8"
    )
    print(f"PASS: {route} rectangular duct mesh: {mesh}", flush=True)
    return mesh


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--case-directory", type=Path, required=True)
    parser.add_argument("--gmsh", required=True)
    parser.add_argument("--mesh-size", type=float, default=0.25)
    parser.add_argument("--route", required=True)
    args = parser.parse_args()
    try:
        run_case(args.case_directory, args.gmsh, args.mesh_size, args.route)
    except (ValueError, OSError, RuntimeError, subprocess.CalledProcessError) as exc:
        parser.exit(2, f"Rectangular duct route failed: {exc}\n")


if __name__ == "__main__":
    main()
