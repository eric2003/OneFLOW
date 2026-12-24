#!/usr/bin/env python3
"""Route-specific S-bend producers sharing one geometry and mesh contract."""
from __future__ import annotations

import argparse
import contextlib
import hashlib
import io
import importlib.util
import json
import math
import shutil
import subprocess
import sys
import time
from pathlib import Path

ROOT = Path(__file__).resolve().parents[6]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))
import grid  # noqa: F401 -- package initialization applies the shared runtime bootstrap
GEOMETRY_DIR = ROOT / "grid/stl_to_gmsh/3d/pipe_bend/s_bend/geometry/python"
if str(GEOMETRY_DIR) not in sys.path:
    sys.path.insert(0, str(GEOMETRY_DIR))

from grid.stl_to_gmsh.converter import inspect_msh4
from grid.stl_to_gmsh.surface_mesh_export import (
    export_msh2_surface_regions,
    read_msh2_surface_regions,
    sha256_file,
    write_binary_stl,
)
from tools.verification.implementation_events import (
    ImplementationStageEvent, prepare_implementation_event_directory,
)
from grid.stl_to_gmsh.generate_volume_mesh import generate as generate_volume_mesh
from generate_s_bend import DEFAULT_PARAMETERS, build_centerline, generate as generate_manual_surface

# Load the geometry-specific module under a globally unique name. Importing a
# bare "cut_planes" module is unsafe because other geometry directories may
# already have populated sys.modules with their own module of that name.
_cut_planes_spec = importlib.util.spec_from_file_location(
    "oneflow_s_bend_cut_planes", GEOMETRY_DIR / "cut_planes.py"
)
if _cut_planes_spec is None or _cut_planes_spec.loader is None:
    raise ImportError(f"Cannot load S-bend cut-plane module from {GEOMETRY_DIR}")
_cut_planes_module = importlib.util.module_from_spec(_cut_planes_spec)
sys.modules.setdefault(_cut_planes_spec.name, _cut_planes_module)
_cut_planes_spec.loader.exec_module(_cut_planes_module)
build_s_bend_cut_planes = _cut_planes_module.build_s_bend_cut_planes

from grid.stl_import.cut_surface_cli import main as cut_surface_main

# Keep the legacy route id for existing catalog/output-path compatibility.
# The operation itself is the shared generic planar cutter.
ROUTES = {"occ_native", "occ_to_stl", "manual_stl", "generic_planar_cut"}
EXPECTED_GROUPS = {(2, "wall"), (2, "inflow"), (2, "outflow"), (3, "fluid_domain")}
# Keep the minimum useful diagnosis window while scaling with the measured
# OCC Native baseline for this exact geometry and mesh size.
S_BEND_GMSH_TIMEOUT_MIN_SECONDS = 120.0
S_BEND_GMSH_TIMEOUT_MULTIPLIER = 10.0


def s_bend_gmsh_timeout_seconds(occ_native_elapsed_seconds: float | None) -> float:
    """Scale STL-route Gmsh budget from OCC Native, with a 2-minute floor."""
    if occ_native_elapsed_seconds is None:
        return S_BEND_GMSH_TIMEOUT_MIN_SECONDS
    if not math.isfinite(occ_native_elapsed_seconds) or occ_native_elapsed_seconds < 0:
        raise ValueError("OCC Native elapsed time must be finite and non-negative")
    return max(
        S_BEND_GMSH_TIMEOUT_MIN_SECONDS,
        S_BEND_GMSH_TIMEOUT_MULTIPLIER * occ_native_elapsed_seconds,
    )


def _sha(path: Path) -> str:
    return sha256_file(path)


def build_occ_geo(mesh_size: float = 0.30, msh_version: float = 4.1) -> str:
    """Create an inspectable OCC pipe sweep with endpoint caps as named groups."""
    if not math.isfinite(mesh_size) or mesh_size <= 0:
        raise ValueError("mesh_size must be positive and finite")
    if msh_version not in {2.2, 4.1}:
        raise ValueError("msh_version must be 2.2 or 4.1")
    p = DEFAULT_PARAMETERS
    stations = build_centerline(**{
        key: p[key] for key in (
            "centerline_radius", "inlet_length", "outlet_length",
            "arc_angle_degrees", "arc_divisions", "inlet_divisions",
            "outlet_divisions",
        )
    })
    start = stations[0][0]
    end = stations[-1][0]
    lines = [
        'SetFactory("OpenCASCADE");',
        f"Mesh.MeshSizeMin = {mesh_size:.17g};",
        f"Mesh.MeshSizeMax = {mesh_size:.17g};",
        "Mesh.MeshSizeFromCurvature = 20;",
        f"Mesh.MshFileVersion = {msh_version:.1f};",
    ]
    point_tags = []
    for index, (center, _tangent, _normal) in enumerate(stations):
        tag = 1001 + index
        point_tags.append(tag)
        lines.append(
            f"Point({tag}) = {{{center[0]:.17g}, {center[1]:.17g}, {center[2]:.17g}, {mesh_size:.17g}}};"
        )
    lines.append(f"Spline(1001) = {{{', '.join(map(str, point_tags))}}};")
    lines.append("Wire(1001) = {1001};")
    lines.append(
        f"Disk(1000) = {{{start[0]:.17g}, {start[1]:.17g}, {start[2]:.17g}, "
        f"{p['radius']:.17g}, {p['radius']:.17g}}};"
    )
    lines.append(
        f"Rotate {{{{0, 1, 0}}, {{{start[0]:.17g}, {start[1]:.17g}, {start[2]:.17g}}}, Pi/2}} "
        "{ Surface{1000}; }"
    )
    lines.extend([
        "pipe[] = Extrude { Surface{1000}; } Using Wire {1001};",
        "fluid[] = Volume{:};",
        "boundary[] = Abs(Boundary{ Volume{fluid[]}; });",
    ])
    # Extrude creates independent end-cap faces for the fluid volume. The
    # original Disk(1000) is only the sweep's construction profile, so delete
    # it after the sweep and before querying surfaces. This keeps geometric
    # endpoint selection restricted to actual model surfaces without relying
    # on unsupported list-intersection syntax in the GEO language.
    # OCC end-cap bounding boxes can extend beyond the nominal radius: use
    # generous transverse windows and narrow axial slabs.
    eps = max(1.0e-4, p["radius"] * 1.0e-2)
    search_radius = 2.5 * p["radius"]
    lines.extend([
        "Delete { Surface{1000}; }",
        "boundary[] = Abs(Boundary{ Volume{fluid[]}; });",
        f"inlet[] = Surface In BoundingBox{{{start[0]-eps:.17g}, {start[1]-search_radius:.17g}, {start[2]-search_radius:.17g}, {start[0]+eps:.17g}, {start[1]+search_radius:.17g}, {start[2]+search_radius:.17g}}};",
        f"outlet[] = Surface In BoundingBox{{{end[0]-eps:.17g}, {end[1]-search_radius:.17g}, {end[2]-search_radius:.17g}, {end[0]+eps:.17g}, {end[1]+search_radius:.17g}, {end[2]+search_radius:.17g}}};",
        "wall[] = boundary[];",
        "wall[] -= inlet[];",
        "wall[] -= outlet[];",
        'Physical Surface("wall", 1) = {wall[]};',
        'Physical Surface("inflow", 2) = {inlet[]};',
        'Physical Surface("outflow", 3) = {outlet[]};',
        'Physical Volume("fluid_domain", 1) = {fluid[]};',
        "",
    ])
    return "\n".join(lines)


def _run_gmsh(
    gmsh: str, geo: Path, output: Path, dimension: int, mesh_format: str,
    timeout_seconds: float = S_BEND_GMSH_TIMEOUT_MIN_SECONDS,
) -> float:
    output.parent.mkdir(parents=True, exist_ok=True)
    command = [gmsh, str(geo), f"-{dimension}", "-format", mesh_format, "-o", str(output)]
    started = time.perf_counter()
    try:
        result = subprocess.run(
            command, check=True, capture_output=True, text=True,
            timeout=timeout_seconds,
        )
    except subprocess.TimeoutExpired as error:
        raise RuntimeError(
            f"Gmsh {dimension}D {mesh_format} generation timed out after "
            f"{timeout_seconds:g} seconds"
        ) from error
    except subprocess.CalledProcessError as error:
        detail = (error.stderr or error.stdout or str(error)).strip()
        raise RuntimeError(
            f"Gmsh {dimension}D {mesh_format} generation failed: {detail[-5000:]}"
        ) from error
    if not output.is_file() or output.stat().st_size == 0:
        raise RuntimeError(f"Gmsh returned success but did not create {output}")
    print(result.stdout.strip())
    return time.perf_counter() - started


def _parse_msh2_surface(path: Path):
    nodes, grouped = read_msh2_surface_regions(path, ("wall", "inflow", "outflow"))
    return nodes, [(name, face) for name, faces in grouped.items() for face in faces]


def _write_stl(path: Path, nodes: dict, faces: list[tuple[int, int, int]], label: str) -> None:
    write_binary_stl(path, nodes, faces, label, header_prefix="OneFLOW S-bend OCC export")


def export_occ_surface(msh: Path, output_stl: Path) -> dict:
    artifacts = export_msh2_surface_regions(
        msh, output_stl, ("wall", "inflow", "outflow"),
        header_prefix="OneFLOW S-bend OCC export",
    )
    return _write_occ_surface_geometry_manifest(
        msh, output_stl, artifacts["region_triangle_counts"])


def _write_occ_surface_geometry_manifest(
    msh: Path, output_stl: Path, region_triangle_counts: dict,
) -> dict:
    geometry = {
        "schema": "oneflow.generated-geometry", "version": 1,
        "geometry": "pipe_bend_s_bend_constant_diameter",
        "geometry_source": "occ_to_stl", "units": "m",
        "parameters": DEFAULT_PARAMETERS,
        "generator": {"kind": "gmsh_opencascade", "method": "ExtrudeUsingWire"},
        "stl_file": output_stl.name, "stl_sha256": _sha(output_stl),
        "region_manifest": (output_stl.parent / "region_manifest.json").name,
        "surface_mesh": {"file": msh.name, "sha256": _sha(msh)},
        "region_triangle_counts": region_triangle_counts,
    }
    output_stl.with_suffix(".geometry.json").write_text(
        json.dumps(geometry, indent=2, sort_keys=True) + "\n", encoding="utf-8"
    )
    return geometry


def _validate_native_mesh(mesh_path: Path) -> dict:
    summary = inspect_msh4(mesh_path)
    groups = {(item["dimension"], item["name"]) for item in summary["physical_groups"]}
    if groups != EXPECTED_GROUPS:
        raise RuntimeError(f"OCC Native Physical Groups {sorted(groups)} != {sorted(EXPECTED_GROUPS)}")
    counts = {
        (item["dimension"], item["name"]): item.get("element_count", 0)
        for item in summary["physical_groups"]
    }
    empty = sorted(f"{dim}:{name}" for dim, name in EXPECTED_GROUPS if counts.get((dim, name), 0) <= 0)
    if empty:
        raise RuntimeError(f"OCC Native has empty Physical Groups: {empty}")
    if summary["tetrahedron_elements"] <= 0 or summary["triangle_elements"] <= 0:
        raise RuntimeError("OCC Native mesh has no tetrahedra or boundary triangles")
    return summary


def _cut_planes(
    output: Path, source: Path, geometry_executable: Path | None = None,
) -> dict:
    planes = build_s_bend_cut_planes(DEFAULT_PARAMETERS)
    arguments = [
        "--input", str(source), "--output-directory", str(output),
        "--inlet-point", *(str(value) for value in planes["inlet"]["point"]),
        "--inlet-normal", *(str(value) for value in planes["inlet"]["normal"]),
        "--outlet-point", *(str(value) for value in planes["outlet"]["point"]),
        "--outlet-normal", *(str(value) for value in planes["outlet"]["normal"]),
        "--inlet-keep", "positive" if planes["inlet"]["keep_positive"] else "negative",
        "--outlet-keep", "positive" if planes["outlet"]["keep_positive"] else "negative",
    ]
    if geometry_executable is None:
        with contextlib.redirect_stdout(io.StringIO()):
            result = cut_surface_main(arguments)
        if result != 0:
            raise RuntimeError(f"Generic planar cutting returned {result}")
    else:
        command = [str(geometry_executable), "cut", *arguments]
        result = subprocess.run(
            command, cwd=ROOT, check=False, capture_output=True, text=True,
        )
        if result.returncode != 0:
            command_text = subprocess.list2cmdline(command)
            stdout = (result.stdout or "").strip()
            stderr = (result.stderr or "").strip()
            details = "\n".join(
                part for part in (
                    f"command: {command_text}",
                    f"exit code: {result.returncode}",
                    f"stdout:\n{stdout}" if stdout else "",
                    f"stderr:\n{stderr}" if stderr else "",
                ) if part
            )
            raise RuntimeError(f"Native generic planar cut failed:\n{details}")
    report_path = output / "cut_report.json"
    report = json.loads(report_path.read_text(encoding="utf-8"))
    if report.get("analytic_geometry_metadata_read") is not False:
        raise RuntimeError("Generic planar cut unexpectedly consumed analytic geometry metadata")
    manifest_path = output / "region_manifest.json"
    manifest = json.loads(manifest_path.read_text(encoding="utf-8"))
    if set(manifest.get("regions", {})) != {"wall", "inflow", "outflow"}:
        raise RuntimeError("Generic planar cut did not produce wall/inflow/outflow regions")
    return report


def _triangle_key(triangle, tolerance: float = 1.0e-7) -> tuple:
    """Build an orientation-independent key shared by the cut shell and its patches."""
    if not math.isfinite(tolerance) or tolerance <= 0:
        raise ValueError("triangle-key tolerance must be positive and finite")
    return tuple(sorted(
        tuple(round(float(value) / tolerance) for value in point)
        for point in triangle
    ))


def _write_unified_cut_manifest(cut_directory: Path) -> Path:
    """Convert the cutter's file-based region manifest into checked triangle indices."""
    from grid.stl_import.reader import read_stl

    closed_path = cut_directory / "closed_surface.stl"
    closed_triangles = read_stl(closed_path)
    source_indices = {}
    for index, triangle in enumerate(closed_triangles):
        key = _triangle_key(triangle)
        if key in source_indices:
            raise RuntimeError("generic-cut shell contains duplicate triangle geometry")
        source_indices[key] = index

    region_files = {
        "wall": cut_directory / "wall.stl",
        "inflow": cut_directory / "inlet.stl",
        "outflow": cut_directory / "outlet.stl",
    }
    region_indices = {}
    assigned = set()
    for region, patch_path in region_files.items():
        indices = []
        for triangle in read_stl(patch_path):
            key = _triangle_key(triangle)
            if key not in source_indices:
                raise RuntimeError(
                    f"generic-cut {region} patch contains a triangle absent from closed_surface.stl"
                )
            index = source_indices[key]
            if index in assigned:
                raise RuntimeError(
                    f"generic-cut triangle {index} is assigned to more than one physical region"
                )
            assigned.add(index)
            indices.append(index)
        if not indices:
            raise RuntimeError(f"generic-cut {region} patch is empty")
        region_indices[region] = indices

    expected = set(range(len(closed_triangles)))
    if assigned != expected:
        raise RuntimeError(
            "generic-cut regions do not partition the closed shell exactly once "
            f"(missing={len(expected - assigned)}, extra={len(assigned - expected)})"
        )

    manifest = {
        "schema": "oneflow.stl-surface-regions",
        "version": 1,
        "closed_surface_sha256": _sha(closed_path),
        "regions": {
            name: {"triangle_indices": indices}
            for name, indices in region_indices.items()
        },
    }
    manifest_path = cut_directory / "region_manifest_unified.json"
    manifest_path.write_text(
        json.dumps(manifest, indent=2, sort_keys=True) + "\n",
        encoding="utf-8",
    )
    return manifest_path


def _generate_classified_patch_mesh(
    stl: Path, region_manifest: Path, mesh_path: Path,
    mesh_size: float, timeout_seconds: float,
) -> dict:
    """Run Gmsh's parametrizable-patch classifier and mesh the resulting volume."""
    script = (
        ROOT / "grid/stl_to_gmsh/3d/pipe_bend/s_bend/"
        "parametrization/run_gmsh_patch_experiment.py"
    )
    command = [
        sys.executable, str(script),
        "--stl", str(stl),
        "--region-manifest", str(region_manifest),
        "--output", str(mesh_path),
        "--mesh-size", str(mesh_size),
        "--timeout-seconds", str(timeout_seconds),
    ]
    try:
        result = subprocess.run(
            command, check=True, capture_output=True, text=True,
            timeout=timeout_seconds + 15.0,
        )
    except subprocess.TimeoutExpired as error:
        raise RuntimeError(
            f"Gmsh classified-patch parametrization exceeded "
            f"{timeout_seconds + 15.0:g} seconds"
        ) from error
    except subprocess.CalledProcessError as error:
        detail = (error.stderr or error.stdout or str(error)).strip()
        raise RuntimeError(
            f"Gmsh classified-patch parametrization failed: {detail[-5000:]}"
        ) from error

    report_path = mesh_path.with_suffix(".report.json")
    if not report_path.is_file():
        raise RuntimeError(
            "Gmsh classified-patch runner returned without a report; "
            f"stdout={result.stdout[-2000:]}; stderr={result.stderr[-2000:]}"
        )
    report = json.loads(report_path.read_text(encoding="utf-8"))
    if report.get("status") != "PASS":
        raise RuntimeError(
            "Gmsh classified-patch parametrization did not pass: "
            f"{report.get('error', report.get('status'))}"
        )
    report["validated"] = True
    report["mesh_summary"] = report.get("mesh")
    report_path.write_text(
        json.dumps(report, indent=2, sort_keys=True) + "\n",
        encoding="utf-8",
    )
    return report


def _implementation_stage(events_directory: Path, implementation_id: str, stage_id: str, language: str, module: str):
    return ImplementationStageEvent(
        events_directory / f"{stage_id}.events.jsonl", stage_id,
        language=language, implementation_id=implementation_id, module=module,
    )


def _run_native_stl_volume_mesh(
    executable: Path, stl: Path, region_manifest: Path, mesh_path: Path,
    gmsh: str, mesh_size: float, events_directory: Path,
    implementation_id: str, stage_id: str,
) -> dict:
    report_path = mesh_path.with_suffix(".volume-mesh.report.json")
    pipeline_events_path = mesh_path.with_suffix(".events.jsonl")
    command = [
        str(executable), "mesh-stl-volume",
        "--stl", str(stl), "--region-manifest", str(region_manifest),
        "--msh", str(mesh_path), "--gmsh", gmsh, "--msh-version", "4.1",
        "--report", str(report_path), "--events", str(pipeline_events_path),
        "--implementation-events", str(events_directory / f"{stage_id}.events.jsonl"),
        "--implementation-id", implementation_id, "--stage-id", stage_id,
        "--mesh-size-min", format(mesh_size, ".17g"),
        "--mesh-size-max", format(mesh_size, ".17g"),
        "--triangle-provenance",
    ]
    subprocess.run(command, cwd=ROOT, check=True, capture_output=True, text=True)
    report = json.loads(report_path.read_text(encoding="utf-8"))
    if report.get("validated") is not True or report.get("status") != "success":
        raise RuntimeError(f"Native C++ STL volume pipeline did not validate {stl.name}")
    return report


def _run_cpp_s_bend(executable: Path, output: Path) -> None:
    output.parent.mkdir(parents=True, exist_ok=True)
    output.with_suffix(".geometry.json").unlink(missing_ok=True)
    (output.parent / "region_manifest.json").unlink(missing_ok=True)
    subprocess.run(
        [str(executable), "s-bend", "--output", str(output)],
        cwd=ROOT, check=True, capture_output=True, text=True,
    )
    if not output.is_file() or output.stat().st_size == 0:
        raise RuntimeError("Native OneFLOW_Geometry_CLI did not create the S-bend STL")


def run_case(
    case_directory: Path, gmsh: str, route: str, mesh_size: float = 0.30,
    occ_native_elapsed_seconds: float | None = None,
    geometry_executable: Path | None = None,
) -> Path:
    if route not in ROUTES:
        raise ValueError(f"Unsupported S-bend route: {route}")
    executable = shutil.which(gmsh) or gmsh
    case_root = Path(case_directory).expanduser().resolve()
    input_dir = case_root / "input"
    results_dir = case_root / "results"
    input_dir.mkdir(parents=True, exist_ok=True)
    results_dir.mkdir(parents=True, exist_ok=True)
    events_dir = case_root / "events"
    prepare_implementation_event_directory(events_dir)
    implementation_id = f"stl_to_gmsh.s_bend.{route}"
    mesh_path = results_dir / "s_bend.msh"
    route_timeout_seconds = s_bend_gmsh_timeout_seconds(occ_native_elapsed_seconds)
    measured_occ_native_seconds = occ_native_elapsed_seconds
    # Never allow artifacts from an earlier attempt to masquerade as this run.
    for stale in (
        mesh_path,
        mesh_path.with_suffix(".report.json"),
        mesh_path.with_suffix(".native-volume.report.json"),
        mesh_path.with_suffix(".volume-mesh.report.json"),
        mesh_path.with_suffix(".route-report.json"),
    ):
        stale.unlink(missing_ok=True)

    if route in {"occ_native", "occ_to_stl"}:
        geo = input_dir / "s_bend_occ.geo"
        msh_version = 2.2 if route == "occ_to_stl" else 4.1
        with _implementation_stage(
            events_dir, implementation_id, "source_geometry_generation",
            "cpp" if geometry_executable is not None else "python",
            "OneFLOW_Geometry_CLI" if geometry_executable is not None else "run_s_bend_route.build_occ_geo",
        ):
            if geometry_executable is None:
                geo.write_text(
                    build_occ_geo(mesh_size, msh_version=msh_version),
                    encoding="ascii",
                )
            else:
                subprocess.run(
                    [
                        str(geometry_executable), "occ-geo", "--geometry", "s-bend",
                        "--output", str(geo), "--mesh-size", str(mesh_size),
                        "--msh-version", str(msh_version),
                    ],
                    cwd=ROOT, check=True, capture_output=True, text=True,
                )
                if not geo.is_file() or geo.stat().st_size == 0:
                    raise RuntimeError("Native OneFLOW_Geometry_CLI did not create the S-bend OCC GEO description")
        if route == "occ_native":
            volume_report_path = mesh_path.with_suffix(".native-volume.report.json")
            if geometry_executable is None:
                measured_occ_native_seconds = _run_gmsh(
                    executable, geo, mesh_path, 3, "msh4",
                    timeout_seconds=route_timeout_seconds,
                )
                with _implementation_stage(events_dir, implementation_id, "mesh_validation", "python", "run_s_bend_route._validate_native_mesh"):
                    summary = _validate_native_mesh(mesh_path)
                volume_report_path = None
            else:
                validation_events_path = events_dir / "mesh_validation.events.jsonl"
                validation_command = [
                    str(geometry_executable), "mesh-volume", "--geo", str(geo),
                    "--msh", str(mesh_path), "--gmsh", executable, "--msh-version", "4.1",
                    "--report", str(volume_report_path), "--events", str(validation_events_path),
                    "--implementation-id", implementation_id, "--stage-id", "mesh_validation",
                    "--exact-physical-groups", "--require-group", "wall:2",
                    "--require-group", "inflow:2", "--require-group", "outflow:2",
                    "--require-group", "fluid_domain:3",
                ]
                validation_started = time.perf_counter()
                subprocess.run(validation_command, cwd=ROOT, check=True, capture_output=True, text=True)
                measured_occ_native_seconds = time.perf_counter() - validation_started
                native_report = json.loads(volume_report_path.read_text(encoding="utf-8"))
                if native_report.get("validated") is not True or native_report.get("status") != "success":
                    raise RuntimeError("Native C++ volume pipeline did not validate the S-bend OCC mesh")
                summary = native_report.get("mesh_metrics", {})
            report = {
                "schema": "oneflow.s_bend.route-validation", "version": 1,
                "route": route, "geometry_source": "occ_native",
                "geometry": str(geo), "mesh": str(mesh_path),
                "mesh_summary": summary, "validated": True,
                "gmsh_timeout_seconds": route_timeout_seconds,
                "occ_native_elapsed_seconds": measured_occ_native_seconds,
            }
            if volume_report_path is not None:
                report["volume_mesh_report"] = str(volume_report_path)
            mesh_path.with_suffix(".report.json").write_text(
                json.dumps(report, indent=2, sort_keys=True) + "\n", encoding="utf-8"
            )
        else:
            surface_msh = input_dir / "s_bend_occ_surface.msh"
            stl = input_dir / "s_bend_occ.stl"
            for stale_surface in (
                surface_msh, stl, input_dir / "region_manifest.json",
                stl.with_suffix(".geometry.json"),
                input_dir / "s_bend_occ.wall.stl",
                input_dir / "s_bend_occ.inflow.stl",
                input_dir / "s_bend_occ.outflow.stl",
                input_dir / "s_bend_occ.inlet_port.stl",
                input_dir / "s_bend_occ.outlet_port.stl",
            ):
                stale_surface.unlink(missing_ok=True)
            _run_gmsh(
                executable, geo, surface_msh, 2, "msh2",
                timeout_seconds=route_timeout_seconds,
            )
            if geometry_executable is None:
                with _implementation_stage(
                    events_dir, implementation_id, "surface_stl_export",
                    "python", "run_s_bend_route.export_occ_surface",
                ):
                    export_occ_surface(surface_msh, stl)
            else:
                export_command = [
                    str(geometry_executable), "export-named-surface-msh",
                    "--mesh", str(surface_msh), "--output", str(stl),
                    "--msh-version", "2.2",
                    "--map-group", "wall=wall",
                    "--map-group", "inflow=inflow:inlet_port",
                    "--map-group", "outflow=outflow:outlet_port",
                    "--implementation-events", str(events_dir / "surface_stl_export.events.jsonl"),
                    "--implementation-id", implementation_id,
                    "--stage-id", "surface_stl_export",
                ]
                subprocess.run(export_command, cwd=ROOT, check=True, capture_output=True, text=True)
                region_manifest = json.loads(
                    (input_dir / "region_manifest.json").read_text(encoding="utf-8"))
                _write_occ_surface_geometry_manifest(
                    surface_msh, stl,
                    {name: item["triangle_count"] for name, item in region_manifest["regions"].items()},
                )
            if geometry_executable is not None:
                report = _run_native_stl_volume_mesh(
                    geometry_executable, stl, input_dir / "region_manifest.json",
                    mesh_path, executable, mesh_size, events_dir,
                    implementation_id, "volume_mesh_generation",
                )
                summary = report.get("mesh_metrics", {})
            else:
                with _implementation_stage(events_dir, implementation_id, "volume_mesh_generation", "python", "grid.stl_to_gmsh.generate_volume_mesh"):
                    report = generate_volume_mesh(
                        stl, mesh_path, executable, mesh_size, mesh_size,
                        gmsh_timeout_seconds=route_timeout_seconds,
                    )
                if report.get("validated") is not True:
                    raise RuntimeError("OCC-to-STL volume meshing did not pass the shared mesh contract")
    elif route == "manual_stl":
        stl = input_dir / "s_bend_manual.stl"
        with _implementation_stage(
            events_dir, implementation_id, "source_stl_generation",
            "cpp" if geometry_executable is not None else "python",
            "OneFLOW_Geometry_CLI" if geometry_executable is not None else "generate_s_bend",
        ):
            if geometry_executable is None:
                generate_manual_surface(stl)
            else:
                _run_cpp_s_bend(geometry_executable, stl)
        if geometry_executable is not None:
            report = _run_native_stl_volume_mesh(
                geometry_executable, stl, input_dir / "region_manifest.json",
                mesh_path, executable, mesh_size, events_dir,
                implementation_id, "volume_mesh_generation",
            )
            summary = report.get("mesh_metrics", {})
        else:
            with _implementation_stage(events_dir, implementation_id, "volume_mesh_generation", "python", "grid.stl_to_gmsh.generate_volume_mesh"):
                report = generate_volume_mesh(
                    stl, mesh_path, executable, mesh_size, mesh_size,
                    gmsh_timeout_seconds=route_timeout_seconds,
                )
            if report.get("validated") is not True:
                raise RuntimeError("Manual STL volume meshing did not pass the shared mesh contract")
    else:
        source = input_dir / "s_bend_manual_source.stl"
        with _implementation_stage(
            events_dir, implementation_id, "source_stl_generation",
            "cpp" if geometry_executable is not None else "python",
            "OneFLOW_Geometry_CLI" if geometry_executable is not None else "generate_s_bend",
        ):
            if geometry_executable is None:
                generate_manual_surface(source)
            else:
                _run_cpp_s_bend(geometry_executable, source)
        cut_dir = input_dir / "generic_planar_cut"
        if cut_dir.exists():
            shutil.rmtree(cut_dir)
        with _implementation_stage(
            events_dir, implementation_id, "surface_cut",
            "cpp" if geometry_executable is not None else "python",
            "OneFLOW_Geometry_CLI" if geometry_executable is not None else "grid.stl_import.cut_surface_cli",
        ):
            _cut_planes(cut_dir, source, geometry_executable)
        stl = cut_dir / "closed_surface.stl"
        if geometry_executable is not None:
            report = _run_native_stl_volume_mesh(
                geometry_executable, stl, cut_dir / "region_manifest.json",
                mesh_path, executable, mesh_size, events_dir,
                implementation_id, "volume_mesh_generation",
            )
            summary = report.get("mesh_metrics", {})
        else:
            with _implementation_stage(events_dir, implementation_id, "surface_validation", "python", "run_s_bend_route._write_unified_cut_manifest"):
                unified_manifest = _write_unified_cut_manifest(cut_dir)
            with _implementation_stage(events_dir, implementation_id, "volume_mesh_generation", "python", "run_s_bend_route._generate_classified_patch_mesh"):
                report = _generate_classified_patch_mesh(
                    stl, unified_manifest, mesh_path, mesh_size,
                    route_timeout_seconds,
                )
            patch_counts = report.get("patch_entity_counts", {})
            if patch_counts.get("wall", 0) < 1:
                raise RuntimeError("Gmsh classified-patch route produced no wall patches")
            if patch_counts.get("inflow") != 1 or patch_counts.get("outflow") != 1:
                raise RuntimeError(
                    "Gmsh classified-patch route must produce one inflow and one outflow patch; "
                    f"got {patch_counts}"
                )

    if route != "occ_native" and not (
        route in {"occ_to_stl", "manual_stl", "generic_planar_cut"}
        and geometry_executable is not None
    ):
        with _implementation_stage(events_dir, implementation_id, "mesh_validation", "python", "run_s_bend_route._validate_native_mesh"):
            summary = _validate_native_mesh(mesh_path)
    route_report = {
        "schema": "oneflow.s_bend.route-validation", "version": 1,
        "route": route, "geometry_source": route,
        "mesh": str(mesh_path), "mesh_summary": summary,
        "gmsh_timeout_seconds": route_timeout_seconds,
        "occ_native_elapsed_seconds": measured_occ_native_seconds,
        "parametrization_report": report if route == "generic_planar_cut" else None,
        "validated": True,
    }
    mesh_path.with_suffix(".route-report.json").write_text(
        json.dumps(route_report, indent=2, sort_keys=True) + "\n", encoding="utf-8"
    )
    print(f"PASS: S-bend {route} generated and validated {mesh_path}", flush=True)
    return mesh_path


def main(route: str, *, use_cpp_geometry: bool = False) -> int:
    parser = argparse.ArgumentParser(description=f"Run the S-bend {route} geometry-to-MSH route")
    parser.add_argument("--case-directory", type=Path, required=True)
    parser.add_argument("--gmsh", required=True)
    parser.add_argument("--mesh-size", type=float, default=0.30)
    parser.add_argument("--geometry-executable", type=Path)
    args = parser.parse_args()
    try:
        executable = args.geometry_executable
        if use_cpp_geometry and executable is None:
            from grid.stl_to_gmsh.run_pipe_geometry_case import discover_geometry_executable
            executable = discover_geometry_executable()
        if executable is not None:
            executable = executable.expanduser().resolve()
            if not executable.is_file():
                raise FileNotFoundError(f"OneFLOW_Geometry_CLI executable does not exist: {executable}")
        run_case(
            args.case_directory, args.gmsh, route, args.mesh_size,
            geometry_executable=executable,
        )
    except (OSError, ValueError, RuntimeError, subprocess.CalledProcessError) as error:
        parser.exit(2, f"S-bend {route} failed: {error}\n")
    return 0


if __name__ == "__main__":
    raise SystemExit(main("manual_stl"))
