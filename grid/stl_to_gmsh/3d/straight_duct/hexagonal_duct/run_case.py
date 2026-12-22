from __future__ import annotations

import argparse
from collections import defaultdict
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
GEO = ROOT / "grid/stl_to_gmsh/3d/straight_duct/hexagonal_duct/geometry/python"
if str(GEO) not in sys.path:
    sys.path.insert(0, str(GEO))

from generate_hexagonal_duct import generate
from grid.stl_import.cut_surface_cli import main as cut_main
from grid.stl_to_gmsh.mesh_validation import validate_msh4_mesh
from grid.stl_to_gmsh.planar_cut import linear_duct_cut_arguments
from grid.stl_to_gmsh.generate_volume_mesh import generate as mesh_stl
from grid.stl_to_gmsh.gmsh_msh import GmshMshError, read_surface_triangles
from grid.stl_to_gmsh.swept_surface import write_binary_stl
from tools.verification.implementation_events import (
    ImplementationStageEvent, prepare_implementation_event_directory,
)
from grid.stl_import.surface import _weld_vertices

GROUPS = {(2, "wall"), (2, "inflow"), (2, "outflow"), (3, "fluid_domain")}
SURFACE_GROUPS = ("wall", "inflow", "outflow")


STAGE_CONFIG = ROOT / "grid/stl_to_gmsh/3d/straight_duct/hexagonal_duct/stage.json"


def load_parameters(stage_config: Path = STAGE_CONFIG) -> dict:
    document = json.loads(stage_config.read_text(encoding="utf-8"))
    parameters = dict(document["generator"]["parameters"])
    parameters["units"] = document["generator"].get("units", "m")
    return parameters


def generic_cut_arguments(
    source_stl: Path, output_directory: Path, stage_config: Path = STAGE_CONFIG,
) -> list[str]:
    return linear_duct_cut_arguments(
        source_stl, output_directory, stage_config,
        geometry_name="Hexagonal duct",
    )


def geo_text(mesh_size: float) -> str:
    parameters = load_parameters()
    length = float(parameters["length"])
    across_flats = float(parameters["across_flats"])
    radius = across_flats / math.sqrt(3.0)
    epsilon = 1.0e-4
    lines = ['SetFactory("OpenCASCADE");', f"Mesh.MeshSizeMin={mesh_size};", f"Mesh.MeshSizeMax={mesh_size};", "Mesh.MshFileVersion=4.1;", "Mesh.Binary=0;"]
    for i in range(6):
        angle = math.radians(60.0 * i)
        lines.append(f"Point({i+1})={{0,{radius*math.cos(angle):.16g},{radius*math.sin(angle):.16g},1.0}};")
    for i in range(6):
        lines.append(f"Line({i+1})={{{i+1},{(i+1)%6+1}}};")
    lines.extend([
        "Curve Loop(1)={1,2,3,4,5,6};", "Plane Surface(1)={1};",
        f"extruded[]=Extrude{{{length},0,0}}{{Surface{{1}};}};",
        "fluid[]={extruded[1]};", "boundary[]=Abs(Boundary{Volume{fluid[]};});",
        f"inlet[]=Surface In BoundingBox{{{-epsilon},{-1.1*radius},{-1.1*radius},{epsilon},{1.1*radius},{1.1*radius}}};",
        f"outlet[]=Surface In BoundingBox{{{length-epsilon},{-1.1*radius},{-1.1*radius},{length+epsilon},{1.1*radius},{1.1*radius}}};",
        "wall[]=boundary[]; wall[]-=inlet[]; wall[]-=outlet[];",
        'Physical Surface("wall",1)={wall[]};',
        'Physical Surface("inflow",2)={inlet[]};',
        'Physical Surface("outflow",3)={outlet[]};',
        'Physical Volume("fluid_domain",1)={fluid[]};', "",
    ])
    return "\n".join(lines)


def _orient_closed_shell(vertices, faces, tolerance: float = 1.0e-10):
    """Repair triangle winding from shared-edge adjacency without changing coordinates."""
    raw = [vertices[index] for face in faces for index in face]
    if not raw: raise RuntimeError("OCC surface mesh contains no triangles")
    diagonal = math.sqrt(sum((max(p[a] for p in raw) - min(p[a] for p in raw)) ** 2 for a in range(3)))
    _, welded = _weld_vertices(raw, max(tolerance, diagonal * 1.0e-12))
    edge_uses = defaultdict(list)
    for fi, tri in enumerate(welded):
        if len(set(tri)) != 3: raise RuntimeError("OCC surface mesh contains a degenerate triangle")
        for u, v in zip(tri, (tri[1], tri[2], tri[0])):
            edge_uses[tuple(sorted((u, v)))].append((fi, 1 if u < v else -1))
    invalid = sum(len(uses) != 2 for uses in edge_uses.values())
    if invalid: raise RuntimeError(f"OCC surface mesh is not a closed two-manifold: {invalid} invalid edges")
    adjacency = [[] for _ in faces]
    for uses in edge_uses.values():
        (left, ld), (right, rd) = uses
        relation = int(ld == rd)
        adjacency[left].append((right, relation)); adjacency[right].append((left, relation))
    flips = [None] * len(faces)
    components = 0
    for seed in range(len(faces)):
        if flips[seed] is not None: continue
        components += 1; flips[seed] = 0; pending = [seed]
        while pending:
            current = pending.pop()
            for neighbor, relation in adjacency[current]:
                expected = flips[current] ^ relation
                if flips[neighbor] is None: flips[neighbor] = expected; pending.append(neighbor)
                elif flips[neighbor] != expected: raise RuntimeError("OCC surface mesh has non-orientable edge adjacency")
    if components != 1: raise RuntimeError(f"OCC surface mesh has {components} disconnected components")
    oriented = [(face[0], face[2], face[1]) if flip else face for face, flip in zip(faces, flips)]
    volume = 0.0
    for a, b, c in oriented:
        pa, pb, pc = vertices[a], vertices[b], vertices[c]
        volume += (pa[0]*(pb[1]*pc[2]-pb[2]*pc[1]) + pa[1]*(pb[2]*pc[0]-pb[0]*pc[2]) + pa[2]*(pb[0]*pc[1]-pb[1]*pc[0])) / 6.0
    if abs(volume) <= tolerance ** 3: raise RuntimeError("OCC surface mesh has zero signed volume")
    if volume < 0: oriented = [(a, c, b) for a, b, c in oriented]; volume = -volume
    return oriented, sum(flips), volume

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
    all_faces = []
    face_regions = []
    for name in SURFACE_GROUPS:
        for triangle in groups[name]:
            all_faces.append(tuple(node_index[tag] for tag in triangle))
            face_regions.append(name)
    all_faces, flipped_face_count, signed_volume = _orient_closed_shell(vertices, all_faces)
    stl.parent.mkdir(parents=True, exist_ok=True)
    write_binary_stl(stl, vertices, all_faces, "OCC hexagonal duct")

    records = {}
    for name in SURFACE_GROUPS:
        patch_path = stl.parent / f"{stl.stem}.{name}.stl"
        patch_faces = [
            face for face, region in zip(all_faces, face_regions) if region == name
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
        "orientation_repaired_face_count": flipped_face_count,
        "signed_volume": signed_volume,
        "region_triangle_counts": {name: len(groups[name]) for name in SURFACE_GROUPS},
        "region_manifest": str(manifest_path),
    }




def run_case(
    case_dir: Path, gmsh: str, mesh_size: float = 0.25,
    route: str = "manual_stl", gmsh_algorithm_3d: int = 4,
    region_surface_topology: str = "reparametrize",
    geometry_executable: Path | None = None,
    native_cpp_volume_mesh: bool = False,
) -> Path:
    if not math.isfinite(mesh_size) or mesh_size <= 0:
        raise ValueError("mesh_size must be positive")
    if native_cpp_volume_mesh and (route != "manual_stl" or geometry_executable is None):
        raise ValueError("native C++ volume meshing requires the Manual STL CPP route")
    if route not in {"occ_native", "occ_to_stl", "manual_stl", "generic_planar_cut"}:
        raise ValueError(route)

    case = Path(case_dir).expanduser().resolve()
    input_dir, output_dir = case / "input", case / "results"
    input_dir.mkdir(parents=True, exist_ok=True)
    output_dir.mkdir(parents=True, exist_ok=True)
    events_dir = case / "events"
    prepare_implementation_event_directory(events_dir)
    implementation_id = f"stl_to_gmsh.straight_duct.hexagonal_duct.{route}"
    mesh = output_dir / "hexagonal_duct.msh"
    geo = input_dir / "hexagonal_duct.geo"
    stl = input_dir / "hexagonal_duct.stl"
    executable = shutil.which(gmsh) or gmsh
    mesh.unlink(missing_ok=True)
    mesh.with_suffix(".report.json").unlink(missing_ok=True)
    wall_patch_report = None

    if route == "occ_native":
        with ImplementationStageEvent(
            events_dir / "source_geometry_generation.events.jsonl", "source_geometry_generation",
            language="cpp" if geometry_executable is not None else "python", implementation_id=implementation_id, module="OneFLOW_Geometry_CLI" if geometry_executable is not None else "run_hexagonal_duct_route",
        ):
            if geometry_executable is None:
                geo.write_text(geo_text(mesh_size), encoding="utf-8")
            else:
                subprocess.run(
                    [str(geometry_executable), "hexagonal-duct-occ-geo",
                     "--config", str(STAGE_CONFIG), "--output", str(geo),
                     "--mesh-size", str(mesh_size), "--msh-version", "4.1"],
                    cwd=ROOT, check=True, capture_output=True, text=True, timeout=30.0,
                )
                if not geo.is_file() or geo.stat().st_size == 0:
                    raise RuntimeError("OneFLOWGeometry did not create hexagonal duct OCC GEO")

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
            with ImplementationStageEvent(
                events_dir / "source_geometry_generation.events.jsonl", "source_geometry_generation",
                language="cpp" if geometry_executable is not None else "python", implementation_id=implementation_id, module="run_hexagonal_duct_route",
            ):
                if geometry_executable is None:
                    geo.write_text(geo_text(mesh_size), encoding="utf-8")
                else:
                    subprocess.run(
                        [str(geometry_executable), "hexagonal-duct-occ-geo",
                         "--config", str(STAGE_CONFIG), "--output", str(geo),
                         "--mesh-size", str(mesh_size), "--msh-version", "4.1"],
                        cwd=ROOT, check=True, capture_output=True, text=True, timeout=30.0,
                    )
                    if not geo.is_file() or geo.stat().st_size == 0:
                        raise RuntimeError("OneFLOWGeometry did not create hexagonal duct OCC GEO")

            surface_mesh = input_dir / "occ_surface.msh"
            subprocess.run(
                [executable, str(geo), "-nt", "1", "-2", "-format", "msh4", "-o", str(surface_mesh)],
                cwd=ROOT, check=True, capture_output=True, text=True,
                timeout=120.0,
            )
            with ImplementationStageEvent(
                events_dir / "surface_stl_export.events.jsonl", "surface_stl_export",
                implementation_id=implementation_id, module="run_hexagonal_duct_route.export_msh_surface",
            ):
                export_msh_surface(surface_mesh, stl)
        else:
            with ImplementationStageEvent(
                events_dir / "source_stl_generation.events.jsonl", "source_stl_generation",
                language="cpp" if geometry_executable is not None else "python", implementation_id=implementation_id,
                module="OneFLOW_Geometry_CLI" if geometry_executable is not None else "run_hexagonal_duct_route",
            ):
                if geometry_executable is None:
                    generate(stl, **load_parameters())
                else:
                    subprocess.run(
                        [str(geometry_executable), "hexagonal-duct",
                         "--config", str(STAGE_CONFIG), "--output", str(stl)],
                        cwd=ROOT, check=True, capture_output=True, text=True, timeout=30.0,
                    )
                    if not stl.is_file() or stl.stat().st_size == 0:
                        raise RuntimeError("OneFLOWGeometry did not create hexagonal duct STL")


        if route == "generic_planar_cut":
            cut_dir = input_dir / "generic_planar_cut"
            shutil.rmtree(cut_dir, ignore_errors=True)
            arguments = generic_cut_arguments(stl, cut_dir)
            with ImplementationStageEvent(
                events_dir / "surface_cut.events.jsonl", "surface_cut",
                language="cpp" if geometry_executable is not None else "python", implementation_id=implementation_id, module="OneFLOW_Geometry_CLI" if geometry_executable is not None else "grid.stl_import.cut_surface_cli",
            ):
                if geometry_executable is None:
                    with contextlib.redirect_stdout(io.StringIO()):
                        code = cut_main(arguments)
                    if code:
                        raise RuntimeError(f"Generic Planar Cut failed: {code}")
                else:
                    subprocess.run(
                        [str(geometry_executable), "cut", *arguments],
                        cwd=ROOT, check=True, capture_output=True, text=True, timeout=30.0,
                    )

            stl = cut_dir / "closed_surface.stl"

        if native_cpp_volume_mesh:
            native_report_path = mesh.with_suffix(".volume-mesh.report.json")
            native_events_path = mesh.with_suffix(".volume-mesh.events.jsonl")
            for stale in (native_report_path, native_events_path):
                stale.unlink(missing_ok=True)
            command = [
                str(geometry_executable), "mesh-stl-volume",
                "--stl", str(stl),
                "--region-manifest", str(input_dir / "region_manifest.json"),
                "--msh", str(mesh), "--gmsh", executable, "--msh-version", "4.1",
                "--mesh-size-min", format(mesh_size, ".17g"),
                "--mesh-size-max", format(mesh_size, ".17g"),
                "--report", str(native_report_path), "--events", str(native_events_path),
                "--implementation-events", str(events_dir / "volume_mesh_generation.events.jsonl"),
                "--implementation-id", implementation_id, "--stage-id", "volume_mesh_generation",
                "--working-directory", str(case),
            ]
            subprocess.run(command, cwd=ROOT, check=True, capture_output=True, text=True, timeout=180.0)
            native_report = json.loads(native_report_path.read_text(encoding="utf-8"))
            if native_report.get("validated") is not True or native_report.get("status") != "success":
                raise RuntimeError("Native C++ STL volume pipeline did not validate")
            metrics = native_report["mesh_metrics"]
            element_counts = metrics.get("element_type_counts", {})
            summary = {
                "format_version": metrics.get("format_version"),
                "node_count": metrics.get("node_count", 0),
                "element_count": metrics.get("element_count", 0),
                "tetrahedron_elements": metrics.get("tetra_4_geometry", {}).get("count", 0),
                "physical_group_count": metrics.get("physical_group_count", 0),
                "physical_groups": native_report.get("physical_groups", []),
                "element_type_counts": element_counts,
                "validated": True,
            }
            wall_patch_report = {
                "patch_count": 1,
                "strategy": "native_cpp_classify_reparametrize",
                "feature_angle_degrees": 40.0,
            }
        else:
            with ImplementationStageEvent(
                events_dir / "volume_mesh_generation.events.jsonl", "volume_mesh_generation",
                language="python", implementation_id=implementation_id, module="grid.stl_to_gmsh.generate_volume_mesh",
            ):
                report = mesh_stl(
                    stl, mesh, executable, mesh_size, mesh_size,
                    gmsh_num_threads=1, gmsh_algorithm_3d=gmsh_algorithm_3d,
                    gmsh_random_factor_3d=0.0, gmsh_random_seed=1,
                    gmsh_timeout_seconds=120.0,
                    region_surface_topology=region_surface_topology,
                )

            if report.get("validated") is not True:
                raise RuntimeError("Region-aware STL mesher did not validate")
            generated_wall_patches = report["geometry_validation"].get(
                "region_subregion_counts", {}
            ).get("wall", 0)
            wall_patch_report = {
                "patch_count": max(1, generated_wall_patches),
                "strategy": "automatic_feature_angle",
                "feature_angle_degrees": 40.0,
            }

    if not (native_cpp_volume_mesh and route == "manual_stl"):
        with ImplementationStageEvent(
            events_dir / "mesh_validation.events.jsonl", "mesh_validation",
            language="python", implementation_id=implementation_id,
            module="grid.stl_to_gmsh.mesh_validation",
        ):
            summary = validate_msh4_mesh(mesh, GROUPS)

    result = {
        "schema": "oneflow.straight-hexagonal-duct.route-validation",
        "version": 1,
        "route": route,
        "geometry_implementation": "cpp" if geometry_executable is not None else "python",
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
    (output_dir / "hexagonal_duct.route-report.json").write_text(
        json.dumps(result, indent=2, sort_keys=True) + "\n", encoding="utf-8"
    )
    print(f"PASS: {route} hexagonal duct mesh: {mesh}", flush=True)
    return mesh


def main(route: str | None = None, *, use_cpp_geometry: bool = False,
         use_native_cpp_mesher: bool = False) -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument("--case-directory", type=Path, required=True)
    parser.add_argument("--gmsh", required=True)
    parser.add_argument("--mesh-size", type=float, default=0.25)
    parser.add_argument("--route", choices=("occ_native", "occ_to_stl", "manual_stl", "generic_planar_cut"),
                        required=route is None)
    parser.add_argument("--geometry-executable", type=Path)
    args = parser.parse_args()
    selected_route = route or args.route
    try:
        geometry_executable = args.geometry_executable
        if use_cpp_geometry and geometry_executable is None:
            from tools.oneflow_gui.executable_discovery import discover_geometry_executable
            geometry_executable = discover_geometry_executable(ROOT)
        if geometry_executable is not None:
            geometry_executable = geometry_executable.expanduser().resolve()
            if not geometry_executable.is_file():
                raise FileNotFoundError(
                    f"OneFLOWGeometry executable does not exist: {geometry_executable}"
                )
        run_case(args.case_directory, args.gmsh, args.mesh_size, selected_route,
                 geometry_executable=geometry_executable,
                 native_cpp_volume_mesh=use_native_cpp_mesher)
    except (ValueError, OSError, RuntimeError, subprocess.CalledProcessError) as exc:
        parser.exit(2, f"Hexagonal duct route failed: {exc}\\n")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
