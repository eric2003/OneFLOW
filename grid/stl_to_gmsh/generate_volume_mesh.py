#!/usr/bin/env python3
"""Generate a 3-D tetrahedral volume mesh directly from a closed STL shell."""
from __future__ import annotations

import argparse
import json
import math
import shutil
import subprocess
import sys
import tempfile
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from grid.stl_to_gmsh.converter import (  # noqa: E402
    MeshGeometryValidationError, Stl2DError, convert, inspect_msh4,
)
from tools.oneflow_gui.user_data_paths import UserDataPaths  # noqa: E402
from tools.oneflow_gui.executable_discovery import discover_gmsh_executable  # noqa: E402
from tools.oneflow_gui.gmsh_runtime import probe_gmsh  # noqa: E402


DEFAULT_SPHERE_STL = (
    ROOT / "grid" / "stl_to_gmsh" / "3d" / "fixtures" / "sphere"
    / "automatic_tetrahedra" / "python" / "input" / "model.stl"
)
DEFAULT_MESH_SIZE = 0.20


def _captured_text(value: object) -> str | None:
    """Return real subprocess text output, ignoring unset/mock placeholders."""
    if isinstance(value, bytes):
        return value.decode("utf-8", errors="replace")
    return value if isinstance(value, str) else None

MAX_GMSH_ATTEMPTS = 3
_WINDOWS_STATUS_HEAP_CORRUPTION = 0xC0000374


def _is_fatal_gmsh_process_failure(error: Exception) -> bool:
    """Identify Windows heap corruption, for which retrying the same process is unsafe."""
    if not isinstance(error, subprocess.CalledProcessError):
        return False
    return (int(error.returncode) & 0xFFFFFFFF) == _WINDOWS_STATUS_HEAP_CORRUPTION


def _run_gmsh_until_valid_mesh(
    command: list[str], output: Path, timeout_seconds: float,
    geometry_contract: dict | None = None,
) -> tuple[subprocess.CompletedProcess, dict, list[dict]]:
    """Run Gmsh once normally; retry only failed/empty-volume attempts, at most twice."""
    attempts: list[dict] = []
    for attempt_number in range(1, MAX_GMSH_ATTEMPTS + 1):
        # Never let a stale mesh from a previous invocation count as this attempt.
        output.unlink(missing_ok=True)
        try:
            result = subprocess.run(
                command, check=True, cwd=output.parent, capture_output=True,
                text=True, timeout=timeout_seconds,
            )
            mesh = inspect_msh4(output, geometry_contract=geometry_contract)
            if mesh["tetrahedron_elements"] <= 0:
                error = RuntimeError(
                    "Gmsh completed but produced no TETRA_4 volume elements"
                )
                # A zero-exit Gmsh run can still emit useful diagnostics. Attach
                # them to the validation error instead of silently discarding them.
                error.stdout = result.stdout
                error.stderr = result.stderr
                raise error
        except (subprocess.CalledProcessError, subprocess.TimeoutExpired, RuntimeError, Stl2DError, FileNotFoundError) as error:
            stdout = _captured_text(getattr(error, "stdout", None))
            stderr = _captured_text(getattr(error, "stderr", None))
            attempts.append({
                "attempt": attempt_number, "status": "FAIL",
                "error_type": type(error).__name__, "error": str(error),
                "stdout_tail": stdout[-20000:] if stdout else None,
                "stderr_tail": stderr[-20000:] if stderr else None,
            })
            # Geometric containment is deterministic for a fixed MSH file.
            # Re-running the same mesher cannot repair a tetrahedron outside
            # the fluid domain, so preserve the evidence and fail immediately.
            if isinstance(error, MeshGeometryValidationError):
                error.gmsh_attempts = attempts
                raise
            # Re-running an identical command after it has consumed its
            # full time budget is not useful recovery: fail fast and preserve
            # the timeout evidence instead of multiplying the wait by 3.
            if (
                isinstance(error, subprocess.TimeoutExpired)
                or _is_fatal_gmsh_process_failure(error)
                or attempt_number == MAX_GMSH_ATTEMPTS
            ):
                error.gmsh_attempts = attempts
                raise
            print(
                f"Gmsh attempt {attempt_number}/{MAX_GMSH_ATTEMPTS} failed; "
                f"retrying with the same command and inputs: {error}",
                file=sys.stderr,
            )
            continue

        stdout = _captured_text(getattr(result, "stdout", None))
        stderr = _captured_text(getattr(result, "stderr", None))
        attempts.append({
            "attempt": attempt_number, "status": "PASS",
            "tetrahedra": mesh["tetrahedron_elements"],
            "nodes": mesh["nodes"],
            "stdout_tail": stdout[-20000:] if stdout else None,
            "stderr_tail": stderr[-20000:] if stderr else None,
        })
        return result, mesh, attempts

    raise RuntimeError("Gmsh exhausted its configured attempts without a valid mesh")

def default_output_path() -> Path:
    """Return the platform-independent OneFLOW user-data output location."""
    return UserDataPaths.discover().mesh_generation / "sphere" / "sphere.msh"


def discover_gmsh() -> str | None:
    """Compatibility wrapper for the shared runtime executable discovery service."""
    executable = discover_gmsh_executable()
    return str(executable) if executable is not None else None


def _verify_gmsh(gmsh: str | None) -> str:
    """Return the executable only after the shared runtime contract verifies it."""
    if gmsh:
        candidate = Path(gmsh).expanduser()
        if not candidate.is_file():
            located = shutil.which(gmsh)
            if located:
                candidate = Path(located)
        candidate = candidate.resolve()
        result = probe_gmsh(discoverer=lambda *_args, **_kwargs: candidate)
    else:
        result = probe_gmsh()

    if result.status == "AVAILABLE" and result.path is not None:
        return str(result.path)
    if result.status == "UNAVAILABLE":
        raise ValueError(
            "Gmsh was not found; install it, add it to PATH, or set GMSH_EXECUTABLE"
        )
    raise RuntimeError(
        "Gmsh runtime validation failed: "
        + (result.detail or "the executable did not satisfy the pinned runtime contract")
    )


def generate(
    stl: Path, output: Path, gmsh: str | None, mesh_size_min: float, mesh_size_max: float,
    boundary_name: str = "wall", volume_name: str = "fluid_domain",
    surface_angle_degrees: float = 40.0, curve_angle_degrees: float = 180.0,
    gmsh_num_threads: int | None = None,
    gmsh_algorithm_3d: int | None = None,
    gmsh_reproducible: bool | None = None,
    gmsh_random_factor_3d: float | None = None,
    gmsh_random_seed: int | None = None,
    gmsh_timeout_seconds: float = 600.0,
    region_surface_topology: str = "reparametrize",
    gmsh_mesh_only_empty: bool = False,
    surface_organization: str = "partitioned",
    geometry_contract: dict | None = None,
    physical_subregions: list[str] | None = None,
) -> dict:
    from grid.stl_to_gmsh.run_report import build_run_report, format_run_summary, stage_result, write_run_report

    stl = stl.expanduser().resolve()
    output = output.expanduser().resolve()
    output.parent.mkdir(parents=True, exist_ok=True)
    geo = output.with_suffix(".geo")
    report_path = output.with_suffix(".report.json")
    # A previous successful report must never describe this new attempt.
    report_path.unlink(missing_ok=True)
    stages = {
        "input": stage_result("NOT_RUN"), "geometry": stage_result("NOT_RUN"),
        "gmsh": stage_result("NOT_RUN"), "mesh_structure": stage_result("NOT_RUN"),
        "geometry_containment": stage_result("NOT_CHECKED",
            "No analytic geometry contract was supplied."),
        "physical_groups": stage_result("NOT_RUN"),
        "mesh_quality": stage_result("NOT_CHECKED",
            "Tetrahedron quality acceptance criteria are not implemented yet."),
        "cfd_validation": stage_result("NOT_RUN",
            "Run Mesh-to-CFD Validation separately; it is outside this mesh-generation command."),
    }
    geometry_report = None
    mesh = None
    gmsh_command: list[str] | None = None
    gmsh_stdout: str | None = None
    gmsh_stderr: str | None = None
    gmsh_attempts: list[dict] = []
    active_stage = "input"

    def make_report(exit_code: int, error: Exception | None = None) -> dict:
        metrics = {}
        if mesh:
            metrics = {"nodes":mesh["nodes"], "elements":mesh["elements"],
                       "surface_triangles":mesh["triangle_elements"],
                       "tetrahedra":mesh["tetrahedron_elements"], "msh_format":mesh["format"]}
            quality = mesh.get("triangle_quality", {})
            if "minimum_quality" in quality:
                metrics["minimum_surface_triangle_quality"] = quality["minimum_quality"]
            if mesh.get("geometry_validation") is not None:
                metrics["geometry_validation"] = mesh["geometry_validation"]
        message = str(error) if error is not None else None
        if isinstance(error, (subprocess.CalledProcessError, subprocess.TimeoutExpired)):
            detail = (_captured_text(error.stderr) or _captured_text(error.stdout) or "")
            detail_lines = detail.strip().splitlines()
            if detail_lines:
                message += "\n" + "\n".join(detail_lines[-12:])
        report = build_run_report(
            "STL -> Gmsh", stages, exit_code, metrics=metrics,
            artifacts={"geometry":str(geo),"mesh":str(output),"report":str(report_path)},
            error=({"type":type(error).__name__,"message":message} if error is not None else None),
        )
        stdout = _captured_text(gmsh_stdout)
        stderr = _captured_text(gmsh_stderr)
        if isinstance(error, (subprocess.CalledProcessError, subprocess.TimeoutExpired)):
            stdout = _captured_text(error.stdout) or stdout
            stderr = _captured_text(error.stderr) or stderr
        report.update({
            "gmsh_stdout_tail": stdout[-20000:] if stdout else None,
            "gmsh_stderr_tail": stderr[-20000:] if stderr else None,
            "input_stl":str(stl), "geometry":str(geo), "mesh":str(output),
            "gmsh_executable":gmsh, "gmsh_num_threads":gmsh_num_threads,
            "gmsh_algorithm_3d":gmsh_algorithm_3d,
            "gmsh_reproducible":gmsh_reproducible,
            "gmsh_random_factor_3d":gmsh_random_factor_3d,
            "gmsh_random_seed":gmsh_random_seed,
            "gmsh_timeout_seconds":gmsh_timeout_seconds,
            "region_surface_topology":region_surface_topology,
            "gmsh_mesh_only_empty":gmsh_mesh_only_empty,
            "surface_organization":surface_organization,
            "geometry_contract":geometry_contract,
            "gmsh_command":gmsh_command,
            "gmsh_attempts":gmsh_attempts,
            "gmsh_max_attempts":MAX_GMSH_ATTEMPTS,
            "mesh_size_min":mesh_size_min,
            "mesh_size_max":mesh_size_max, "geometry_validation":geometry_report,
            "mesh_summary":mesh, "validated":exit_code == 0,
        })
        return report

    try:
        if not stl.is_file():
            raise FileNotFoundError(f"STL input does not exist: {stl}")
        if output.suffix.lower() != ".msh":
            raise ValueError("output path must use the .msh extension")
        if output == stl:
            raise ValueError("output mesh must not overwrite the input STL")
        if (not math.isfinite(mesh_size_min) or mesh_size_min <= 0
                or not math.isfinite(mesh_size_max) or mesh_size_max <= 0):
            raise ValueError("mesh sizes must be positive and finite")
        if mesh_size_min > mesh_size_max:
            raise ValueError("--mesh-size-min must not exceed --mesh-size-max")
        if gmsh_num_threads is not None and (
            isinstance(gmsh_num_threads, bool)
            or not isinstance(gmsh_num_threads, int)
            or gmsh_num_threads < 1
        ):
            raise ValueError("gmsh_num_threads must be a positive integer or None")
        if gmsh_algorithm_3d is not None and gmsh_algorithm_3d not in {1, 3, 4, 7, 9, 10}:
            raise ValueError("gmsh_algorithm_3d must be one of 1, 3, 4, 7, 9, or 10")
        if gmsh_reproducible is not None and not isinstance(gmsh_reproducible, bool):
            raise ValueError("gmsh_reproducible must be a boolean or None")
        if gmsh_random_factor_3d is not None and (
            not math.isfinite(gmsh_random_factor_3d) or gmsh_random_factor_3d < 0
        ):
            raise ValueError("gmsh_random_factor_3d must be finite and non-negative")
        if gmsh_random_seed is not None and (
            isinstance(gmsh_random_seed, bool)
            or not isinstance(gmsh_random_seed, int)
            or gmsh_random_seed < 0
        ):
            raise ValueError("gmsh_random_seed must be a non-negative integer or None")
        if (not math.isfinite(gmsh_timeout_seconds) or gmsh_timeout_seconds <= 0):
            raise ValueError("gmsh_timeout_seconds must be positive and finite")
        if region_surface_topology not in {"reparametrize", "reparametrize_uniform", "preserve", "classify_reparametrize"}:
            raise ValueError(
                "region_surface_topology must be 'reparametrize', 'reparametrize_uniform', 'preserve', or 'classify_reparametrize'"
            )
        if geometry_contract is not None:
            if not isinstance(geometry_contract, dict):
                raise ValueError("geometry_contract must be a dictionary or None")
            required_geometry_values = (
                "main_diameter", "branch_diameter", "main_inlet_length",
                "main_outlet_length", "branch_inlet_length",
            )
            try:
                geometry_values = [float(geometry_contract[key]) for key in required_geometry_values]
                containment_tolerance = float(
                    geometry_contract.get("containment_tolerance_m", 1.0e-7)
                )
            except (KeyError, TypeError, ValueError) as exc:
                raise ValueError("geometry_contract is missing valid T-junction dimensions") from exc
            if not all(math.isfinite(value) and value > 0.0 for value in geometry_values):
                raise ValueError("geometry_contract dimensions must be positive and finite")
            if not math.isfinite(containment_tolerance) or containment_tolerance <= 0.0:
                raise ValueError("geometry_contract containment_tolerance_m must be positive and finite")
        if not isinstance(gmsh_mesh_only_empty, bool):
            raise ValueError("gmsh_mesh_only_empty must be a boolean")
        if surface_organization not in {"partitioned", "unified"}:
            raise ValueError("surface_organization must be 'partitioned' or 'unified'")
        gmsh = _verify_gmsh(gmsh)
        stages["input"] = stage_result("PASS", "Input file, mesh-size parameters, and Gmsh 4.15.2 runtime are valid.")

        active_stage = "geometry"
        manifest_path = stl.with_suffix(".geometry.json")
        geometry_kind = None
        if manifest_path.is_file():
            try:
                geometry_kind = json.loads(manifest_path.read_text(encoding="utf-8")).get("geometry")
            except (OSError, json.JSONDecodeError) as error:
                raise ValueError(f"Cannot read STL geometry manifest: {manifest_path}: {error}") from error
        region_manifest = stl.parent / ("region_manifest_unified.json" if surface_organization == "unified" else "region_manifest.json")
        if surface_organization == "unified" and not region_manifest.is_file():
            raise FileNotFoundError(f"Unified surface organization requires {region_manifest}")
        if region_manifest.is_file():
            volume_mesh_kind = "region_aware_closed_surface_automatic_tetrahedra"
        else:
            volume_mesh_kind = ("cylinder_internal_flow" if geometry_kind == "cylinder_internal_flow"
                                else "closed_surface_automatic_tetrahedra")
        config = {
            "volume_mesh":volume_mesh_kind, "mesh_dimension":3,
            "region_manifest":str(region_manifest) if region_manifest.is_file() else None,
            "surface_organization":surface_organization,
            "mesh_size_min":mesh_size_min, "mesh_size_max":mesh_size_max,
            "surface_name":volume_name, "boundary_name":boundary_name,
            "surface_angle_degrees":surface_angle_degrees,
            "curve_angle_degrees":curve_angle_degrees,
            "region_surface_topology":region_surface_topology,
            "gmsh_mesh_only_empty":gmsh_mesh_only_empty,
            "physical_subregions": physical_subregions or [],
        }
        with tempfile.TemporaryDirectory(prefix="oneflow-stl-to-gmsh-") as temporary:
            sidecar = Path(temporary) / "layout.json"
            sidecar.write_text(json.dumps(config), encoding="utf-8")
            geometry_report = convert(stl, sidecar, geo, tolerance=1.0e-10)
        stages["geometry"] = stage_result("PASS", "STL topology and geometry checks passed.",
            {key:geometry_report[key] for key in ("triangles","euler_characteristic","signed_volume")
             if key in geometry_report})

        active_stage = "gmsh"
        gmsh_command = [gmsh, str(geo)]
        if gmsh_num_threads is not None:
            gmsh_command.extend(["-nt", str(gmsh_num_threads)])
        if gmsh_algorithm_3d is not None:
            gmsh_command.extend(["-setnumber", "Mesh.Algorithm3D", str(gmsh_algorithm_3d)])
        if gmsh_reproducible is not None:
            gmsh_command.extend(["-setnumber", "Mesh.Reproducible", "1" if gmsh_reproducible else "0"])
        if gmsh_random_factor_3d is not None:
            gmsh_command.extend(["-setnumber", "Mesh.RandomFactor3D", str(gmsh_random_factor_3d)])
        if gmsh_random_seed is not None:
            gmsh_command.extend(["-setnumber", "Mesh.RandomSeed", str(gmsh_random_seed)])
        # Apply all option overrides before requesting mesh generation.
        gmsh_command.extend(["-3", "-format", "msh4", "-o", str(output)])
        try:
            gmsh_result, mesh, gmsh_attempts = _run_gmsh_until_valid_mesh(
                gmsh_command, output, gmsh_timeout_seconds, geometry_contract,
            )
        except MeshGeometryValidationError:
            # Gmsh itself completed; the independent geometry acceptance
            # rejected the resulting MSH. Keep those stages distinct.
            stages["gmsh"] = stage_result(
                "PASS", "Gmsh completed and wrote an MSH file; geometric containment rejected it."
            )
            active_stage = "geometry_containment"
            raise
        gmsh_stdout = _captured_text(getattr(gmsh_result, "stdout", None))
        gmsh_stderr = _captured_text(getattr(gmsh_result, "stderr", None))
        stages["gmsh"] = stage_result(
            "PASS", f"Gmsh produced a valid volume mesh on attempt {len(gmsh_attempts)}.",
            {"attempts": len(gmsh_attempts), "max_attempts": MAX_GMSH_ATTEMPTS},
        )

        active_stage = "mesh_structure"
        if mesh["triangle_elements"] <= 0:
            raise RuntimeError("Gmsh output contains no TRI_3 boundary elements")
        stages["mesh_structure"] = stage_result("PASS",
            "MSH 4.1 is readable; volume and boundary elements are present.",
            {"nodes":mesh["nodes"],"elements":mesh["elements"],
             "tetrahedra":mesh["tetrahedron_elements"],
             "surface_triangles":mesh["triangle_elements"]})

        active_stage = "geometry_containment"
        if geometry_contract is not None:
            containment = mesh.get("geometry_validation") or {}
            if containment.get("status") != "PASS" or containment.get("outside_samples") != 0:
                raise RuntimeError(
                    "T-junction tetrahedra failed independent Boolean-union containment validation"
                )
            stages["geometry_containment"] = stage_result(
                "PASS",
                "Tetrahedron vertices, edge midpoints and centroids lie inside the benchmark fluid-domain union.",
                {
                    "checked_tetrahedra": containment.get("checked_tetrahedra", 0),
                    "checked_samples": containment.get("checked_vertices_edge_midpoints_and_centroids", 0),
                    "outside_samples": containment.get("outside_samples", 0),
                    "tolerance_m": geometry_contract.get("containment_tolerance_m"),
                },
            )

        active_stage = "physical_groups"
        groups = {(item["dimension"],item["name"]) for item in mesh["physical_groups"]}
        selected_subregions = set(physical_subregions or [])
        if volume_mesh_kind == "region_aware_closed_surface_automatic_tetrahedra":
            expected = {(2, "wall"), (3, volume_name)}
            if selected_subregions:
                expected.update((2, name) for name in selected_subregions)
            else:
                expected.update({(2, "inflow"), (2, "outflow")})
        elif volume_mesh_kind == "cylinder_internal_flow":
            expected = {(2, "wall"), (2, "inflow"), (2, "outflow"), (3, volume_name)}
        else:
            expected = {(2, boundary_name), (3, volume_name)}
        if groups != expected:
            raise RuntimeError(f"Physical Groups {sorted(groups)} do not match {sorted(expected)}")
        group_counts = {
            (item["dimension"], item["name"]): item.get("element_count", 0)
            for item in mesh["physical_groups"]
        }
        empty_groups = sorted(
            f"{dimension}:{name}" for dimension, name in expected
            if group_counts.get((dimension, name), 0) <= 0
        )
        if empty_groups:
            raise RuntimeError(f"Physical Groups contain no mesh elements: {empty_groups}")
        stages["physical_groups"] = stage_result("PASS",
            "All expected Physical Groups contain mesh elements.",
            {"groups": {
                f"{dimension}:{name}": group_counts[(dimension, name)]
                for dimension, name in sorted(expected)
            }})

        report = make_report(0)
        write_run_report(report_path, report)
        print(format_run_summary(report))
        return report
    except Exception as error:
        gmsh_attempts = getattr(error, "gmsh_attempts", gmsh_attempts)
        stages[active_stage] = stage_result("FAIL", str(error))
        report = make_report(2, error)
        write_run_report(report_path, report)
        print(format_run_summary(report))
        raise
def main() -> int:
    parser = argparse.ArgumentParser(
        description=(
            "Generate a tetrahedral volume mesh from a closed, genus-zero STL shell. "
            "Defaults run the bundled unit-sphere example without extra arguments."
        )
    )
    parser.add_argument(
        "--stl", type=Path, default=DEFAULT_SPHERE_STL,
        help=f"input closed STL surface (default: {DEFAULT_SPHERE_STL})",
    )
    parser.add_argument(
        "--output", type=Path, default=default_output_path(),
        help=f"output .msh file (default: {default_output_path()})",
    )
    parser.add_argument(
        "--mesh-size", type=float,
        help=f"set minimum and maximum size to one value (default: {DEFAULT_MESH_SIZE})",
    )
    parser.add_argument("--mesh-size-min", type=float, help="minimum target characteristic length")
    parser.add_argument("--mesh-size-max", type=float, help="maximum target characteristic length")
    parser.add_argument(
        "--gmsh", default=discover_gmsh(),
        help="Gmsh executable (auto-detected from GMSH_EXECUTABLE, PATH and common install folders)",
    )
    parser.add_argument("--boundary-name", default="wall")
    parser.add_argument("--volume-name", default="fluid_domain")
    parser.add_argument("--surface-angle", type=float, default=40.0)
    parser.add_argument("--curve-angle", type=float, default=180.0)
    parser.add_argument(
        "--gmsh-threads",
        type=int,
        help="limit Gmsh to this many threads (omit to use Gmsh's default)",
    )
    parser.add_argument(
        "--gmsh-algorithm-3d",
        type=int,
        choices=(1, 3, 4, 7, 9, 10),
        help="select Gmsh's 3D meshing algorithm (omit to use Gmsh's default)",
    )
    parser.add_argument("--gmsh-reproducible", action="store_true", default=None,
                        help="enable experimental Mesh.Reproducible (not enabled by default)")
    parser.add_argument("--gmsh-random-factor-3d", type=float,
                        help="override Mesh.RandomFactor3D; omit to use the Gmsh default")
    parser.add_argument("--gmsh-random-seed", type=int,
                        help="override Mesh.RandomSeed; omit to use the Gmsh default")
    parser.add_argument("--gmsh-timeout-seconds", type=float, default=600.0,
                        help="maximum Gmsh process runtime in seconds (default: 600)")
    parser.add_argument(
        "--surface-organization", choices=("partitioned", "unified"), default="partitioned",
        help="organization of named STL boundary regions (default: partitioned)",
    )
    parser.add_argument(
        "--region-surface-topology",
        choices=("reparametrize", "preserve"),
        default="reparametrize",
        help="region-aware STL topology handling (default: reparametrize)",
    )
    parser.add_argument(
        "--gmsh-mesh-only-empty",
        action=argparse.BooleanOptionalAction,
        default=False,
        help="special case: mesh only entities without existing elements; independent of region-surface topology (default: disabled)",
    )
    args = parser.parse_args()

    if args.mesh_size_min is not None or args.mesh_size_max is not None:
        if args.mesh_size is not None:
            parser.error("use --mesh-size OR the --mesh-size-min/--mesh-size-max pair")
        if args.mesh_size_min is None or args.mesh_size_max is None:
            parser.error("provide both --mesh-size-min and --mesh-size-max")
        mesh_size_min, mesh_size_max = args.mesh_size_min, args.mesh_size_max
    elif args.mesh_size is not None:
        mesh_size_min = mesh_size_max = args.mesh_size
    else:
        mesh_size_min = mesh_size_max = DEFAULT_MESH_SIZE

    try:
        generate(
            args.stl, args.output, args.gmsh,
            mesh_size_min, mesh_size_max,
            args.boundary_name, args.volume_name,
            args.surface_angle, args.curve_angle, args.gmsh_threads,
            args.gmsh_algorithm_3d, args.gmsh_reproducible,
            args.gmsh_random_factor_3d, args.gmsh_random_seed,
            args.gmsh_timeout_seconds, args.region_surface_topology,
            args.gmsh_mesh_only_empty, args.surface_organization,
        )
    except (
        OSError, ValueError, Stl2DError,
        subprocess.CalledProcessError, subprocess.TimeoutExpired, RuntimeError,
    ) as error:
        print(f"ERROR: {error}", file=sys.stderr)
        return 2
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
