#!/usr/bin/env python3
"""Python Generic Planar Cut route for the OECD/NEA-Vattenfall T-junction."""
from __future__ import annotations

import argparse
import hashlib
import json
import math
import importlib.util
import shutil
import subprocess
import sys
import time
from pathlib import Path

sys.dont_write_bytecode = True

ROOT = Path(__file__).resolve().parents[8]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from grid.stl_import.reader import read_stl
from grid.stl_import.validation import analyze_surface
from grid.stl_to_gmsh.converter import inspect_msh4
from grid.stl_to_gmsh.generate_volume_mesh import generate as generate_volume_mesh
from grid.stl_to_gmsh.pipe_tee_square_occ import OPERATING_MODES
from tools.verification.implementation_events import ImplementationStageEvent
GENERATOR_PATH = ROOT / "grid/stl_to_gmsh/3d/pipe_tee/oecd_nea_vattenfall/geometry/python/generate_pipe_tee.py"
_GENERATOR_SPEC = importlib.util.spec_from_file_location(
    "oneflow_oecd_pipe_tee_generator", GENERATOR_PATH,
)
if _GENERATOR_SPEC is None or _GENERATOR_SPEC.loader is None:
    raise RuntimeError(f"Cannot load OECD T-junction geometry generator: {GENERATOR_PATH}")
_GENERATOR = importlib.util.module_from_spec(_GENERATOR_SPEC)
_GENERATOR_SPEC.loader.exec_module(_GENERATOR)
DEFAULTS = _GENERATOR.DEFAULTS

ROUTE = "generic_planar_cut"
VOLUME_TOPOLOGY = "classify_reparametrize"
# Remesh the classified cut shell at the requested target size. The source
# STL density and the final surface/volume target are independent controls.
DEFAULT_VOLUME_MESH_SIZE = 0.06
# A finer source captures the cylinder curvature for patch classification;
# the final closed-shell surface and volume are remeshed independently.
DEFAULT_SOURCE_SURFACE_MESH_SIZE = 0.03
# Binary STL stores coordinates as float32. This tolerance handles coordinate
# quantization only; it does not control the deliberately inset cut locations.
CUT_TOLERANCE = 1.0e-7
# This benchmark route is a cutting demonstration, not an exact terminal-face
# reconstruction. Move each cut inward by half of its local pipe diameter so
# the new section is visibly distinct from the OCC source end face.
CUT_INSET_DIAMETER_FACTOR = 0.5
EXPECTED_GROUPS = {
    (2, "wall"), (2, "inflow"), (2, "outflow"), (3, "fluid_domain"),
}


def _sha256(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def build_geometry_contract() -> dict:
    """Use the benchmark's nominal fluid-domain dimensions, in metres."""
    return {
        "main_diameter": DEFAULTS["main_diameter"],
        "branch_diameter": DEFAULTS["branch_diameter"],
        "main_inlet_length": DEFAULTS["main_inlet_length"],
        "main_outlet_length": DEFAULTS["main_outlet_length"],
        "branch_inlet_length": DEFAULTS["branch_inlet_length"],
        # STL coordinates are stored as float32; 1 micrometre is a small,
        # explicit geometric tolerance relative to the 100/140 mm bores.
        "containment_tolerance_m": 1.0e-6,
    }


def build_source_parameters(source_surface_mesh_size: float) -> dict:
    """Use the unmodified OECD benchmark dimensions for the source STL."""
    if not math.isfinite(source_surface_mesh_size) or source_surface_mesh_size <= 0.0:
        raise ValueError("source_surface_mesh_size must be positive and finite")
    return {**DEFAULTS, "source_surface_mesh_size": source_surface_mesh_size}


def build_cut_planes(
    operating_mode: str,
    inset_diameter_factor: float = CUT_INSET_DIAMETER_FACTOR,
) -> list[dict]:
    """Return case-owned port planes; zero inset deliberately tests exact end faces."""
    if not math.isfinite(inset_diameter_factor) or inset_diameter_factor < 0.0:
        raise ValueError("cut inset diameter factor must be finite and non-negative")
    if operating_mode not in OPERATING_MODES:
        raise ValueError(f"Unsupported T-junction operating mode: {operating_mode}")
    mapping = OPERATING_MODES[operating_mode]
    main_inset = inset_diameter_factor * DEFAULTS["main_diameter"]
    branch_inset = inset_diameter_factor * DEFAULTS["branch_diameter"]
    coordinates = {
        "main_left": -DEFAULTS["main_inlet_length"] + main_inset,
        "main_right": DEFAULTS["main_outlet_length"] - main_inset,
        "branch": DEFAULTS["branch_inlet_length"] - branch_inset,
    }
    definitions = (
        ("main_left", [coordinates["main_left"], 0.0, 0.0],
         [1.0, 0.0, 0.0], True),
        ("main_right", [coordinates["main_right"], 0.0, 0.0],
         [1.0, 0.0, 0.0], False),
        ("branch", [0.0, 0.0, coordinates["branch"]],
         [0.0, 0.0, 1.0], False),
    )
    return [
        {
            "name": name,
            "point": point,
            "normal": normal,
            "keep_positive": keep_positive,
            "subregion": mapping[name][1],
            "parent_region": mapping[name][0],
        }
        for name, point, normal, keep_positive in definitions
    ]


def _run(command: list[str], label: str, cwd: Path) -> dict:
    try:
        result = subprocess.run(
            command, check=True, capture_output=True, text=True,
            cwd=cwd, timeout=600,
        )
    except (subprocess.CalledProcessError, subprocess.TimeoutExpired) as error:
        detail = (
            getattr(error, "stderr", None)
            or getattr(error, "stdout", None)
            or str(error)
        )
        raise RuntimeError(f"{label} failed: {str(detail)[-8000:]}") from error
    return {
        "stdout_tail": result.stdout[-4000:],
        "stderr_tail": result.stderr[-4000:],
    }


def _validate_mesh(mesh: Path, geometry_contract: dict | None = None) -> dict:
    summary = inspect_msh4(mesh, geometry_contract=geometry_contract)
    actual = {
        (item["dimension"], item["name"])
        for item in summary["physical_groups"]
    }
    if actual != EXPECTED_GROUPS:
        raise RuntimeError(
            f"Generic Planar Cut Physical Groups {sorted(actual)} "
            f"do not match {sorted(EXPECTED_GROUPS)}"
        )
    counts = {
        (item["dimension"], item["name"]): item.get("element_count", 0)
        for item in summary["physical_groups"]
    }
    empty = sorted(
        f"{dimension}:{name}" for dimension, name in EXPECTED_GROUPS
        if counts.get((dimension, name), 0) <= 0
    )
    if empty:
        raise RuntimeError(f"Generic Planar Cut has empty Physical Groups: {empty}")
    if summary["tetrahedron_elements"] <= 0 or summary["triangle_elements"] <= 0:
        raise RuntimeError("Generic Planar Cut must produce TETRA_4 and boundary TRI_3 elements")
    if geometry_contract is not None:
        validation = summary.get("geometry_validation") or {}
        if validation.get("status") != "PASS" or validation.get("outside_samples") != 0:
            raise RuntimeError(
                "Generic Planar Cut tetrahedra failed independent Boolean-union containment validation"
            )
    return summary


def run_case(
    case_directory: Path,
    gmsh: str,
    volume_mesh_size: float = DEFAULT_VOLUME_MESH_SIZE,
    operating_mode: str = "main_left_branch_inlets",
    source_surface_mesh_size: float = DEFAULT_SOURCE_SURFACE_MESH_SIZE,
    cut_inset_diameter_factor: float = CUT_INSET_DIAMETER_FACTOR,
    source_stl_generated: bool = False,
) -> Path:
    if operating_mode not in OPERATING_MODES:
        raise ValueError(f"Unsupported T-junction operating mode: {operating_mode}")
    if not math.isfinite(volume_mesh_size) or volume_mesh_size <= 0.0:
        raise ValueError("volume_mesh_size must be positive and finite")
    if not math.isfinite(source_surface_mesh_size) or source_surface_mesh_size <= 0.0:
        raise ValueError("source_surface_mesh_size must be positive and finite")
    if not math.isfinite(cut_inset_diameter_factor) or cut_inset_diameter_factor < 0.0:
        raise ValueError("cut_inset_diameter_factor must be finite and non-negative")
    executable = shutil.which(gmsh) or (
        str(Path(gmsh).expanduser().resolve())
        if Path(gmsh).expanduser().is_file() else None
    )
    if not executable:
        raise FileNotFoundError(f"Gmsh executable was not found: {gmsh}")

    case_root = Path(case_directory).expanduser().resolve()
    if case_root == ROOT or ROOT in case_root.parents:
        raise ValueError("Generated T-junction assets must stay outside the OneFLOW source tree.")
    inputs, results = case_root / "input", case_root / "results"
    inputs.mkdir(parents=True, exist_ok=True)
    results.mkdir(parents=True, exist_ok=True)

    source_stl = inputs / "oecd_nea_vattenfall_generic_source.stl"
    source_geo = inputs / "oecd_nea_vattenfall_generic_source.geo"
    source_msh = inputs / "oecd_nea_vattenfall_generic_source.surface.msh"
    planes_file = inputs / "generic_planar_cut_planes.json"
    cut_directory = inputs / "generic_planar_cut"
    mesh = results / "pipe_tee_oecd_nea_vattenfall.msh"
    route_report_path = results / "oecd_nea_vattenfall_generic_planar_cut.route-report.json"

    stale_outputs = [
        mesh, mesh.with_suffix(".geo"), mesh.with_suffix(".report.json"),
        route_report_path,
    ]
    if not source_stl_generated:
        stale_outputs.extend((
            source_stl, source_stl.with_suffix(".geometry.json"),
            source_stl.with_name("region_manifest.json"), source_msh,
        ))
    for stale in stale_outputs:
        stale.unlink(missing_ok=True)
    if cut_directory.exists():
        shutil.rmtree(cut_directory)

    stage_timings: dict[str, float] = {}
    events_directory = case_root / "events"
    if events_directory.exists():
        shutil.rmtree(events_directory)
    source_parameters = build_source_parameters(source_surface_mesh_size)
    source_size = source_parameters["source_surface_mesh_size"]

    source_geo = source_stl.with_suffix(".geo")
    source_msh = source_stl.with_suffix(".surface.msh")
    started = time.perf_counter()
    if source_stl_generated:
        if not source_stl.is_file() or source_stl.stat().st_size == 0:
            raise RuntimeError(f"Native C++ source STL is missing or empty: {source_stl}")
        exported = {"surface": {"source": "native_cpp_geometry", "stl_file": str(source_stl)}}
        stage_timings["native_cpp_source_generation"] = 0.0
    else:
        # Reuse the same unextended OCC-to-STL source generator as the temporary
        # Manual STL alias. The generic cutter consumes only the STL triangles;
        # its geometry sidecars and region manifest are deliberately ignored.
        with ImplementationStageEvent(events_directory / "source_stl_generation.events.jsonl",
                                       "source_stl_generation"):
            exported = _GENERATOR.generate(
                source_stl, executable, source_size, operating_mode,
            )
        stage_timings["manual_stl_source_generation"] = time.perf_counter() - started

    planes = build_cut_planes(operating_mode, cut_inset_diameter_factor)
    planes_document = {
        "schema": "oneflow.generic-multi-plane-cut-request",
        "version": 1,
        "planes": planes,
        "tolerance": CUT_TOLERANCE,
    }
    planes_file.write_text(
        json.dumps(planes_document, indent=2, sort_keys=True) + "\n",
        encoding="utf-8",
    )

    started = time.perf_counter()
    cut_execution = _run(
        [
            sys.executable, "-B", "-m", "grid.stl_import.cut_surface_cli",
            "--input", str(source_stl),
            "--output-directory", str(cut_directory),
            "--planes-json", str(planes_file),
            "--tolerance", str(CUT_TOLERANCE),
            "--events-file", str(events_directory / "surface_cut.events.jsonl"),
            "--implementation-id", "oecd_nea_vattenfall.generic_planar_cut",
            "--stage-id", "surface_cut",
        ],
        "Generic multi-plane STL surface cutting",
        ROOT,
    )
    stage_timings["multi_plane_cut"] = time.perf_counter() - started

    cut_report_path = cut_directory / "cut_report.json"
    cut_manifest_path = cut_directory / "region_manifest.json"
    cut_stl = cut_directory / "closed_surface.stl"
    surface_validation_report_path = cut_directory / "surface_validation.report.json"
    with ImplementationStageEvent(
        events_directory / "surface_validation.events.jsonl",
        "surface_validation",
        language="python",
    ):
        for required in (cut_report_path, cut_manifest_path, cut_stl):
            if not required.is_file() or required.stat().st_size == 0:
                raise RuntimeError(f"Generic Planar Cut validation input is missing or empty: {required}")
        cut_report = json.loads(cut_report_path.read_text(encoding="utf-8"))
        cut_manifest = json.loads(cut_manifest_path.read_text(encoding="utf-8"))
        if cut_report.get("analytic_geometry_metadata_read") is not False:
            raise RuntimeError("Generic Planar Cut must not read analytic geometry metadata")
        if cut_report.get("source_region_manifest_read") is not False:
            raise RuntimeError("Generic Planar Cut must not read source region manifests")
        if cut_report.get("closed_surface_is_closed") is not True:
            raise RuntimeError("Generic Planar Cut did not produce a closed surface")

        topology = analyze_surface(read_stl(cut_stl))
        if (
            topology.get("status") != "valid"
            or topology.get("closed") is not True
            or topology.get("edge_manifold") is not True
            or topology.get("consistently_oriented") is not True
            or topology.get("connected_component_count") != 1
            or topology.get("volume_mesh_ready") is not True
        ):
            raise RuntimeError("Generic Planar Cut failed independent closed-shell topology validation")

        regions = cut_manifest.get("regions", {})
        if set(regions) != {"wall", "inflow", "outflow"}:
            raise RuntimeError("Generic Planar Cut did not preserve wall/inflow/outflow regions")
        for name, record in regions.items():
            if int(record.get("triangle_count", 0)) <= 0:
                raise RuntimeError(f"Generic Planar Cut produced an empty {name} region")
        expected_subregions = {
            plane["subregion"]: plane["parent_region"] for plane in planes
        }
        actual_subregions = {
            name: record.get("parent_region")
            for name, record in cut_manifest.get("subregions", {}).items()
        }
        if actual_subregions != expected_subregions:
            raise RuntimeError("Generic Planar Cut subregion-to-parent mapping is invalid")
        if cut_manifest.get("closed_surface_sha256") != _sha256(cut_stl):
            raise RuntimeError("Generic Planar Cut region manifest has a stale closed-surface checksum")

        validation_report = {
            "schema": "oneflow.surface-validation-report",
            "version": 1,
            "status": "PASS",
            "implementation_id": "oecd_nea_vattenfall.generic_planar_cut",
            "stage_id": "surface_validation",
            "language": "python",
            "blind_input": {
                "analytic_geometry_metadata_read": False,
                "source_region_manifest_read": False,
            },
            "closed_surface": {
                "file": str(cut_stl),
                "sha256": _sha256(cut_stl),
                "topology": topology,
            },
            "regions": regions,
            "subregions": cut_manifest.get("subregions", {}),
            "manifest_validation": "PASS",
        }
        surface_validation_report_path.write_text(
            json.dumps(validation_report, indent=2, sort_keys=True) + "\n",
            encoding="utf-8",
        )
    geometry_contract = build_geometry_contract()
    started = time.perf_counter()
    with ImplementationStageEvent(events_directory / "volume_mesh_generation.events.jsonl",
                                   "volume_mesh_generation"):
        volume_report = generate_volume_mesh(
            cut_stl, mesh, executable, volume_mesh_size, volume_mesh_size,
            gmsh_algorithm_3d=10,
            region_surface_topology=VOLUME_TOPOLOGY,
            gmsh_timeout_seconds=600,
            geometry_contract=geometry_contract,
        )
        if volume_report.get("validated") is not True:
            raise RuntimeError("Generic Planar Cut failed the shared region-aware volume-mesh contract")
        summary = _validate_mesh(mesh, geometry_contract)
    stage_timings["volume_mesh_generation"] = time.perf_counter() - started
    print("Generic Planar Cut stage timings (seconds):", flush=True)
    for stage_name, elapsed in stage_timings.items():
        print(f"  {stage_name}: {elapsed:.3f}", flush=True)
    print(f"  source_surface_triangles: {exported['surface'].get('triangle_count', 0)}", flush=True)
    print(f"  cut_source_triangles: {cut_report.get('counts', {}).get('source_triangle_count', 0)}", flush=True)
    print(f"  final_surface_triangles: {summary['triangle_elements']}", flush=True)
    print(f"  final_tetrahedra: {summary['tetrahedron_elements']}", flush=True)
    report = {
        "schema": "oneflow.oecd-nea-vattenfall-tjunction.route-validation",
        "version": 1,
        "route": ROUTE,
        "geometry_source": "unextended Manual STL source + blind-input generic three-plane cut",
        "geometry_variant": "oecd_nea_vattenfall",
        "operating_mode": operating_mode,
        "geometry_parameters": {
            "main_inner_diameter_m": DEFAULTS["main_diameter"],
            "branch_inner_diameter_m": DEFAULTS["branch_diameter"],
            "main_left_terminal_x_m": -DEFAULTS["main_inlet_length"],
            "main_right_terminal_x_m": DEFAULTS["main_outlet_length"],
            "branch_terminal_z_m": DEFAULTS["branch_inlet_length"],
        },
        "source_surface_mesh_size_m": source_size,
        "requested_volume_mesh_size_m": volume_mesh_size,
        "volume_surface_topology": VOLUME_TOPOLOGY,
        "volume_mesh_algorithm_3d": 10,
        "geometry_containment_contract": geometry_contract,
        "source_geometry_file": str(source_geo),
        "source_surface_mesh": str(source_msh),
        "source_surface_stl": str(source_stl),
        "source_surface_sha256": _sha256(source_stl),
        "source_surface_export": exported["surface"],
        "cut_plane_inset": {
            "diameter_factor": cut_inset_diameter_factor,
            "main_inset_m": cut_inset_diameter_factor * DEFAULTS["main_diameter"],
            "branch_inset_m": cut_inset_diameter_factor * DEFAULTS["branch_diameter"],
            "purpose": "deliberately cut inside the source terminal faces for a visibly distinct section",
        },
        "cutting_planes": planes,
        "planes_file": str(planes_file),
        "cut_report": str(cut_report_path),
        "cut_counts": cut_report.get("counts", {}),
        "cut_execution": cut_execution,
        "volume_mesh_report": str(mesh.with_suffix(".report.json")),
        "mesh_file": str(mesh),
        "mesh_sha256": _sha256(mesh),
        "mesh_summary": summary,
        "stage_timings_seconds": stage_timings,
        "validated": True,
    }
    route_report_path.write_text(
        json.dumps(report, indent=2, sort_keys=True) + "\n",
        encoding="utf-8",
    )
    print(f"PASS: OECD/NEA-Vattenfall Generic Planar Cut mesh validated: {mesh}", flush=True)
    return mesh


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--case-directory", type=Path, required=True)
    parser.add_argument("--gmsh", required=True)
    parser.add_argument("--volume-mesh-size", type=float, default=DEFAULT_VOLUME_MESH_SIZE)
    parser.add_argument(
        "--cut-inset-diameter-factor", type=float, default=CUT_INSET_DIAMETER_FACTOR,
        help="inset each port cut by this fraction of its local pipe diameter; use 0 for exact end-face tests",
    )
    parser.add_argument(
        "--source-surface-mesh-size", type=float, default=DEFAULT_SOURCE_SURFACE_MESH_SIZE,
        help="maximum edge size for the analytic source STL; independent of final remesh size",
    )
    parser.add_argument(
        "--operating-mode", choices=tuple(OPERATING_MODES),
        default="main_left_branch_inlets",
    )
    parser.add_argument("--source-stl-generated", action="store_true", help=argparse.SUPPRESS)
    args = parser.parse_args()
    try:
        run_case(
            args.case_directory, args.gmsh, args.volume_mesh_size,
            args.operating_mode, args.source_surface_mesh_size,
            cut_inset_diameter_factor=args.cut_inset_diameter_factor,
            source_stl_generated=args.source_stl_generated,
        )
    except (OSError, ValueError, RuntimeError, subprocess.CalledProcessError) as error:
        parser.exit(2, f"OECD/NEA-Vattenfall Generic Planar Cut failed: {error}\n")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
