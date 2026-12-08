#!/usr/bin/env python3
"""Test classified whole-shell volume reconstruction on the real OECD OCC-to-STL output."""
from __future__ import annotations

import argparse
import hashlib
import json
import shutil
import subprocess
import sys
import time
from pathlib import Path

ROOT = Path(__file__).resolve().parents[7]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

BENCHMARK = (
    ROOT / "grid/stl_to_gmsh/3d/pipe_tee/oecd_nea_vattenfall"
    / "automatic_tetrahedra/benchmark.json"
)
GENERATOR = (
    ROOT / "grid/stl_to_gmsh/3d/pipe_tee/oecd_nea_vattenfall"
    / "geometry/python/generate_pipe_tee.py"
)


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as stream:
        for chunk in iter(lambda: stream.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def load_geometry_contract() -> dict:
    geometry = json.loads(BENCHMARK.read_text(encoding="utf-8"))["geometry"]
    return {
        "main_diameter": float(geometry["main_pipe"]["inner_diameter"]),
        "branch_diameter": float(geometry["branch_pipe"]["inner_diameter"]),
        "main_inlet_length": float(geometry["main_pipe"]["inlet_length"]),
        "main_outlet_length": float(geometry["main_pipe"]["outlet_length"]),
        "branch_inlet_length": float(geometry["branch_pipe"]["inlet_length"]),
        "containment_tolerance_m": 1.0e-6,
    }


def geo_text(
    stl: Path, mesh_min: float, mesh_max: float,
    reconstruction_mode: str = "classified_reconstruction",
) -> str:
    if not (0.0 < mesh_min <= mesh_max):
        raise ValueError("volume mesh sizes must satisfy 0 < min <= max")
    if reconstruction_mode not in {"raw_discrete_shell", "classified_reconstruction"}:
        raise ValueError(f"Unsupported reconstruction mode: {reconstruction_mode}")
    stl_literal = json.dumps(stl.resolve().as_posix())
    topology = (
        "CreateTopology;\\nsurfaceEntities[] = Surface{:};"
        if reconstruction_mode == "raw_discrete_shell"
        else "CreateTopology;\\nClassifySurfaces{40*Pi/180, 1, 1, Pi};\\nCreateGeometry;\\nsurfaceEntities[] = Surface{:};"
    )
    return f"""// Independent experiment: {reconstruction_mode} STL reconstruction.
// All geometry and mesh lengths are expressed in metres.
SetFactory("Built-in");
Mesh.MshFileVersion = 4.1;
Mesh.Binary = 0;
Mesh.ElementOrder = 1;

Merge {stl_literal};

{topology}
Surface Loop(1) = {{surfaceEntities[]}};
Volume(1) = {{1}};
Physical Surface("boundary", 1) = {{surfaceEntities[]}};
Physical Volume("fluid_domain", 1) = {{1}};

Mesh.MeshSizeMin = {mesh_min:.12g};
Mesh.MeshSizeMax = {mesh_max:.12g};
Mesh.MeshSizeFromCurvature = 8;
Mesh.MeshSizeExtendFromBoundary = 1;

Mesh.Algorithm = 6;
Mesh.Algorithm3D = 10;
Mesh.Optimize = 1;
Mesh.OptimizeNetgen = 1;

"""


def gmsh_command(executable: str, geo: Path, log: Path, msh: Path) -> list[str]:
    """Build a non-interactive Gmsh command suitable for headless CI/HPC."""
    return [
        executable, str(geo), "-3", "-nopopup", "-v", "5", "-log", str(log),
        "-format", "msh4", "-o", str(msh),
    ]


def run_case(case_directory: Path, gmsh: str, *, surface_mesh_size: float = 0.05,
             volume_mesh_min: float = 0.015, volume_mesh_max: float = 0.035,
             operating_mode: str = "main_left_branch_inlets",
             reconstruction_mode: str = "classified_reconstruction") -> dict:
    from grid.stl_to_gmsh.converter import inspect_msh4

    case_directory = case_directory.expanduser().resolve()
    case_directory.mkdir(parents=True, exist_ok=True)
    stl = case_directory / "oecd_nea_vattenfall_occ_to_stl.stl"
    surface_report = stl.with_suffix(".geometry.json")
    if reconstruction_mode not in {"raw_discrete_shell", "classified_reconstruction"}:
        raise ValueError(f"Unsupported reconstruction mode: {reconstruction_mode}")
    artifact_prefix = (
        "raw_discrete_shell" if reconstruction_mode == "raw_discrete_shell"
        else "classified_whole_shell"
    )
    geo = case_directory / f"{artifact_prefix}.geo"
    msh = case_directory / f"{artifact_prefix}.msh"
    report_path = case_directory / "experiment-report.json"
    gmsh_log = case_directory / f"{artifact_prefix}.gmsh.log"
    executable = shutil.which(gmsh) or (
        str(Path(gmsh).expanduser().resolve()) if Path(gmsh).is_file() else None
    )
    if not executable:
        raise FileNotFoundError(f"Gmsh executable was not found: {gmsh}")

    contract = load_geometry_contract()
    timings: dict[str, float] = {}
    report = {
        "schema": "oneflow.oecd-occ-to-stl-classified-reconstruction-experiment",
        "version": 2,
        "status": "RUNNING",
        "reconstruction_mode": reconstruction_mode,
        "input": {
            "producer": str(GENERATOR.relative_to(ROOT)).replace("\\", "/"),
            "surface_mesh_size_m": surface_mesh_size,
            "operating_mode": operating_mode,
        },
        "geometry_contract": contract,
        "volume_meshing": {
            "classification_surface_angle_radians": (
                40.0 * 3.141592653589793 / 180.0
                if reconstruction_mode == "classified_reconstruction" else None
            ),
            "classification_curve_angle_radians": (
                3.141592653589793
                if reconstruction_mode == "classified_reconstruction" else None
            ),
            "mesh_size_min_m": volume_mesh_min,
            "mesh_size_max_m": volume_mesh_max,
            "mesh_size_from_curvature": 8,
            "mesh_size_extend_from_boundary": True,
            "algorithm_2d": 6,
            "algorithm_3d": 10,
            "optimize": True,
            "optimize_netgen": True,
        },
        "artifacts": {
            "stl": str(stl),
            "geo": str(geo),
            "msh": str(msh),
            "gmsh_log": str(gmsh_log),
            "report": str(report_path),
        },
    }

    try:
        started = time.perf_counter()
        surface = subprocess.run(
            [
                sys.executable, str(GENERATOR), "--output", str(stl),
                "--gmsh", executable, "--mesh-size", f"{surface_mesh_size:.12g}",
                "--operating-mode", operating_mode,
            ],
            cwd=ROOT, check=True, capture_output=True, text=True, timeout=120,
        )
        timings["occ_to_stl_seconds"] = time.perf_counter() - started
        if not stl.is_file() or not surface_report.is_file():
            raise RuntimeError("OCC-to-STL producer did not create its STL and geometry sidecar")
        surface_metadata = json.loads(surface_report.read_text(encoding="utf-8"))
        if surface_metadata.get("geometry_validation", {}).get("status") != "PASS":
            raise RuntimeError("OCC-to-STL source surface did not pass its analytic geometry validation")
        if surface_metadata.get("stl_sha256") != sha256(stl):
            raise RuntimeError("OCC-to-STL sidecar checksum does not match the produced STL")
        report["surface_producer"] = {
            "returncode": surface.returncode,
            "stdout_tail": surface.stdout[-4000:],
            "stderr_tail": surface.stderr[-4000:],
        }
        report["input"].update({
            "stl_sha256": sha256(stl),
            "stl_bytes": stl.stat().st_size,
            "surface_geometry_validation": surface_metadata["geometry_validation"],
            "surface_triangle_count": surface_metadata["surface"]["triangle_count"],
            "surface_region_triangle_counts": surface_metadata["surface"]["region_triangle_counts"],
        })
        report["timings"] = timings
        report["commands"] = {
            "surface": [sys.executable, str(GENERATOR), "--output", str(stl),
                        "--gmsh", executable, "--mesh-size", f"{surface_mesh_size:.12g}",
                        "--operating-mode", operating_mode],
            "volume": gmsh_command(executable, geo, gmsh_log, msh),
        }

        geo.write_text(
            geo_text(stl, volume_mesh_min, volume_mesh_max, reconstruction_mode),
            encoding="utf-8",
        )
        started = time.perf_counter()
        volume = subprocess.run(
            gmsh_command(executable, geo, gmsh_log, msh),
            cwd=case_directory, check=True, capture_output=True, text=True, timeout=360,
        )
        timings["classified_reconstruction_and_volume_mesh_seconds"] = time.perf_counter() - started
        report["gmsh"] = {
            "returncode": volume.returncode,
            "stdout_tail": volume.stdout[-6000:],
            "stderr_tail": volume.stderr[-6000:],
        }
        if not msh.is_file() or msh.stat().st_size == 0:
            raise RuntimeError("Gmsh completed without producing a non-empty MSH file")

        started = time.perf_counter()
        summary = inspect_msh4(msh, geometry_contract=contract)
        timings["mesh_inspection_and_containment_seconds"] = time.perf_counter() - started
        if summary["tetrahedron_elements"] <= 0 or summary["triangle_elements"] <= 0:
            raise RuntimeError("Classified reconstruction did not produce TETRA_4 and TRI_3 elements")
        validation = summary.get("geometry_validation") or {}
        if validation.get("status") != "PASS" or validation.get("outside_samples") != 0:
            raise RuntimeError(
                f"{reconstruction_mode} tetrahedra failed the independent "
                "Boolean-union containment check"
            )
        expected_groups = {(2, "boundary"), (3, "fluid_domain")}
        actual_groups = {
            (item["dimension"], item["name"])
            for item in summary["physical_groups"]
        }
        if not expected_groups.issubset(actual_groups):
            raise RuntimeError(
                f"Missing experiment Physical Groups: expected {sorted(expected_groups)}, "
                f"found {sorted(actual_groups)}"
            )
        report["mesh"] = summary
        report["mesh_artifact"] = {
            "sha256": sha256(msh),
            "bytes": msh.stat().st_size,
        }
        report["geo_artifact"] = {
            "sha256": sha256(geo),
            "bytes": geo.stat().st_size,
        }
        report["timings"] = timings
        report["status"] = "PASS"
        report["conclusion"] = (
            f"The actual OECD/NEA-Vattenfall OCC-exported STL was processed using "
            f"{reconstruction_mode}; all inspected tetrahedron samples were inside "
            "the benchmark Boolean-union fluid domain."
        )
    except Exception as error:
        report["status"] = "FAIL"
        report["error"] = f"{type(error).__name__}: {error}"
        report["timings"] = timings
        if isinstance(error, subprocess.CalledProcessError):
            report["failed_command"] = error.cmd
            report["returncode"] = error.returncode
            report["stdout_tail"] = (error.stdout or "")[-6000:]
            report["stderr_tail"] = (error.stderr or "")[-6000:]
        if gmsh_log.is_file():
            report["gmsh_log_tail"] = gmsh_log.read_text(encoding="utf-8", errors="replace")[-12000:]
        if isinstance(error, subprocess.TimeoutExpired):
            report["timeout_seconds"] = error.timeout
            report["stdout_tail"] = str(error.stdout or "")[-6000:]
            report["stderr_tail"] = str(error.stderr or "")[-6000:]
        report_path.write_text(json.dumps(report, indent=2, sort_keys=True) + "\n", encoding="utf-8")
        raise
    report_path.write_text(json.dumps(report, indent=2, sort_keys=True) + "\n", encoding="utf-8")
    return report


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--case-directory", type=Path, required=True)
    parser.add_argument("--gmsh", required=True)
    parser.add_argument("--surface-mesh-size", type=float, default=0.05)
    parser.add_argument("--volume-mesh-min", type=float, default=0.015)
    parser.add_argument("--volume-mesh-max", type=float, default=0.035)
    parser.add_argument(
        "--reconstruction-mode",
        choices=("raw_discrete_shell", "classified_reconstruction"),
        default="classified_reconstruction",
    )
    parser.add_argument(
        "--operating-mode",
        choices=("main_left_branch_inlets", "main_inlets", "branch_inlet"),
        default="main_left_branch_inlets",
    )
    args = parser.parse_args()
    try:
        report = run_case(
            args.case_directory, args.gmsh,
            surface_mesh_size=args.surface_mesh_size,
            volume_mesh_min=args.volume_mesh_min,
            volume_mesh_max=args.volume_mesh_max,
            operating_mode=args.operating_mode,
            reconstruction_mode=args.reconstruction_mode,
        )
    except (OSError, ValueError, RuntimeError, subprocess.CalledProcessError, subprocess.TimeoutExpired) as error:
        details = [f"Classified OCC-to-STL reconstruction experiment failed: {error}"]
        if isinstance(error, subprocess.CalledProcessError):
            if error.stdout:
                details.append("Gmsh stdout (tail):\n" + str(error.stdout)[-6000:])
            if error.stderr:
                details.append("Gmsh stderr (tail):\n" + str(error.stderr)[-6000:])
        report_file = args.case_directory.expanduser().resolve() / "experiment-report.json"
        log_file = args.case_directory.expanduser().resolve() / "classified_whole_shell.gmsh.log"
        if log_file.is_file():
            details.append("Gmsh log (tail):\n" + log_file.read_text(encoding="utf-8", errors="replace")[-12000:])
        details.append(f"Diagnostic report: {report_file}")
        parser.exit(2, "\n\n".join(details) + "\n")
    print(json.dumps({
        "status": report["status"],
        "stl_sha256": report["input"]["stl_sha256"],
        "nodes": report["mesh"]["nodes"],
        "triangles": report["mesh"]["triangle_elements"],
        "tetrahedra": report["mesh"]["tetrahedron_elements"],
        "geometry_validation": report["mesh"]["geometry_validation"],
        "timings": report["timings"],
        "report": report["artifacts"]["report"],
    }, indent=2))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
