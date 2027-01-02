#!/usr/bin/env python3
"""Execute and compare Python and native C++ Crawford Y-junction cut cores."""
from __future__ import annotations

import argparse
import hashlib
import json
import shutil
import subprocess
import sys
import tempfile
from pathlib import Path
from typing import Any

sys.dont_write_bytecode = True

ROOT = Path(__file__).resolve().parents[8]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))
CASE_ROOT = Path(__file__).resolve().parents[3]
PYTHON_RUNNER = CASE_ROOT / "automatic_tetrahedra" / "generic_planar_cut" / "python" / "run_case.py"
CPP_RUNNER = CASE_ROOT / "automatic_tetrahedra" / "generic_planar_cut" / "cpp" / "run_case.py"
IMPLEMENTATION_ID = "pipe_y_junction.crawford_2005.generic_planar_cut.hybrid"


def _sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as stream:
        for chunk in iter(lambda: stream.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def _json(path: Path) -> Any:
    return json.loads(path.read_text(encoding="utf-8"))


def _canonical(value: Any) -> str:
    return json.dumps(value, sort_keys=True, separators=(",", ":"), allow_nan=False)


def _surface_signature(path: Path) -> list[tuple[tuple[float, float, float], ...]]:
    from grid.stl_import.reader import read_stl

    triangles = read_stl(path)
    signature = []
    for triangle in triangles:
        points = [tuple(round(float(value), 7) for value in point) for point in triangle]
        signature.append(tuple(sorted(points)))
    return sorted(signature)


def _compare_cut_results(python_root: Path, cpp_root: Path, flow: str) -> dict[str, Any]:
    stem = f"crawford_2005_y_junction_{flow}.generic_planar_cut"
    py_input = python_root / "input" / flow
    cpp_input = cpp_root / "input" / flow
    py_source = py_input / f"{stem}.source.stl"
    cpp_source = cpp_input / f"{stem}.source.stl"
    py_request = py_input / f"{stem}.planes.json"
    cpp_request = cpp_input / f"{stem}.planes.json"
    if _sha256(py_source) != _sha256(cpp_source):
        raise RuntimeError("Python and C++ cores did not receive byte-identical source STL inputs")
    if py_request.read_bytes() != cpp_request.read_bytes():
        raise RuntimeError("Python and C++ cores did not receive byte-identical canonical plane requests")

    py_cut = py_input / f"{stem}.cut"
    cpp_cut = cpp_input / f"{stem}.cut"
    py_manifest = _json(py_cut / "region_manifest.json")
    cpp_manifest = _json(cpp_cut / "region_manifest.json")

    def manifest_semantics(manifest: dict[str, Any]) -> dict[str, Any]:
        # Python and C++ currently serialize equivalent region artifacts with
        # different filenames and different provenance detail. Compare the
        # shared v1 region contract here; compare every named STL's geometry
        # independently below, and compare cut provenance through cut_report.
        if manifest.get("schema") != "oneflow.stl-surface-regions":
            raise RuntimeError("Unexpected region manifest schema")
        if manifest.get("version") != 1:
            raise RuntimeError("Unsupported region manifest version")
        regions = manifest.get("regions")
        subregions = manifest.get("subregions", {})
        if not isinstance(regions, dict) or not isinstance(subregions, dict):
            raise RuntimeError("Region manifest regions/subregions must be objects")

        def records(items: dict[str, Any], *, subregion: bool) -> dict[str, Any]:
            normalized = {}
            for name, record in items.items():
                if not isinstance(record, dict):
                    raise RuntimeError(f"Invalid region manifest record: {name}")
                normalized[name] = {
                    "triangle_count": record.get("triangle_count"),
                }
                if subregion:
                    normalized[name]["parent_region"] = record.get("parent_region")
            return normalized

        return {
            "schema": manifest["schema"],
            "version": manifest["version"],
            "closed_surface_file": manifest.get("closed_surface_file"),
            "regions": records(regions, subregion=False),
            "subregions": records(subregions, subregion=True),
        }

    py_semantics = manifest_semantics(py_manifest)
    cpp_semantics = manifest_semantics(cpp_manifest)
    if _canonical(py_semantics) != _canonical(cpp_semantics):
        differences: list[str] = []

        def collect_differences(left: Any, right: Any, path: str = "$") -> None:
            if len(differences) >= 20:
                return
            if isinstance(left, dict) and isinstance(right, dict):
                for key in sorted(set(left) | set(right)):
                    if key not in left:
                        differences.append(f"{path}.{key}: Python=<missing>, C++={right[key]!r}")
                    elif key not in right:
                        differences.append(f"{path}.{key}: Python={left[key]!r}, C++=<missing>")
                    else:
                        collect_differences(left[key], right[key], f"{path}.{key}")
                    if len(differences) >= 20:
                        return
            elif isinstance(left, list) and isinstance(right, list):
                if len(left) != len(right):
                    differences.append(f"{path}.length: Python={len(left)}, C++={len(right)}")
                for index, (left_item, right_item) in enumerate(zip(left, right)):
                    collect_differences(left_item, right_item, f"{path}[{index}]")
                    if len(differences) >= 20:
                        return
            elif left != right:
                left_text = repr(left)
                right_text = repr(right)
                differences.append(
                    f"{path}: Python={left_text[:240]}, C++={right_text[:240]}"
                )

        collect_differences(py_semantics, cpp_semantics)
        detail = "; ".join(differences) or "difference could not be localized"
        raise RuntimeError(
            "Python/C++ region manifest contract differs; first differences: "
            f"{detail}"
        )

    py_report = _json(py_cut / "cut_report.json")
    cpp_report = _json(cpp_cut / "cut_report.json")
    for field in (
        "counts", "caps", "boundary_vertex_ids", "boundary_edge_ids",
        "boundary_vertex_provenance", "source_edge_records", "source_edge_count",
    ):
        if field in py_report or field in cpp_report:
            python_value = py_report.get(field)
            cpp_value = cpp_report.get(field)
            if _canonical(python_value) != _canonical(cpp_value):
                # Counts and cap decisions are compact and directly actionable.
                # For potentially large provenance arrays, report sizes and retain
                # the full reports in the isolated workspaces rather than flooding CI.
                if field in {"counts", "caps", "source_edge_count"}:
                    detail = (
                        f"Python={_canonical(python_value)}; "
                        f"C++={_canonical(cpp_value)}"
                    )
                else:
                    detail = (
                        f"Python type={type(python_value).__name__}, "
                        f"items={len(python_value) if hasattr(python_value, '__len__') else 'n/a'}; "
                        f"C++ type={type(cpp_value).__name__}, "
                        f"items={len(cpp_value) if hasattr(cpp_value, '__len__') else 'n/a'}"
                    )
                raise RuntimeError(f"Python/C++ cut reports differ in {field}: {detail}")

    def named_surface_files(root: Path, manifest: dict[str, Any]) -> dict[str, Path]:
        named = {"closed_surface": root / manifest["closed_surface_file"]}
        for section in ("regions", "subregions"):
            for name, record in manifest.get(section, {}).items():
                key = f"{section}:{name}"
                if key in named:
                    raise RuntimeError(f"Duplicate semantic STL artifact key: {key}")
                named[key] = root / record["file"]
        missing = [str(path) for path in named.values() if not path.is_file()]
        if missing:
            raise RuntimeError(f"Region manifest references missing STL artifacts: {missing}")
        return named

    py_surfaces = named_surface_files(py_cut, py_manifest)
    cpp_surfaces = named_surface_files(cpp_cut, cpp_manifest)
    if set(py_surfaces) != set(cpp_surfaces):
        raise RuntimeError(
            "Python/C++ cut outputs contain different semantic region/subregion artifacts: "
            f"Python={sorted(py_surfaces)}, C++={sorted(cpp_surfaces)}"
        )
    compared_surfaces = sorted(py_surfaces)
    for key in compared_surfaces:
        if _surface_signature(py_surfaces[key]) != _surface_signature(cpp_surfaces[key]):
            raise RuntimeError(f"Python/C++ cut surface geometry differs: {key}")

    py_route = _json(python_root / "results" / f"{stem}.route-report.json")
    cpp_route = _json(cpp_root / "results" / f"{stem}.route-report.json")
    if py_route.get("validated") is not True or cpp_route.get("validated") is not True:
        raise RuntimeError("Both Python and C++ full route reports must be validated")
    for field in ("flow_configuration", "port_boundary_roles"):
        if py_route.get(field) != cpp_route.get(field):
            raise RuntimeError(f"Python/C++ route reports differ in {field}")
    for route in (py_route, cpp_route):
        summary = route.get("mesh_summary", {})
        if not str(summary.get("format", "")).startswith("4.1"):
            raise RuntimeError("Both implementations must produce Gmsh MSH 4.1")
        if int(summary.get("tetrahedron_elements", 0)) <= 0:
            raise RuntimeError("Both implementations must produce non-empty tetrahedral meshes")

    return {
        "source_stl_sha256": _sha256(py_source),
        "plane_request_sha256": _sha256(py_request),
        "region_manifest_semantics_equal": True,
        "region_manifest_checksums_compared": False,
        "region_manifest_filename_parity": "semantic artifact mapping",
        "cut_report_fields_equal": [
            field for field in ("counts", "caps", "boundary_vertex_provenance", "source_edge_records", "source_edge_count")
            if field in py_report or field in cpp_report
        ],
        "surface_files_compared": compared_surfaces,
        "surface_geometry_equal": True,
        "port_boundary_roles": py_route["port_boundary_roles"],
        "python_mesh_sha256": py_route["mesh_sha256"],
        "cpp_mesh_sha256": cpp_route["mesh_sha256"],
    }


def _publish_core_events(
    source: Path,
    destination: Path,
    execution_leg: str,
    *,
    require_events: bool = True,
) -> list[dict[str, Any]]:
    """Publish every real CORE stage from one isolated Hybrid execution leg."""
    source_events = source / "events"
    event_files = sorted(source_events.rglob("*.events.jsonl")) if source_events.is_dir() else []
    if not event_files:
        if require_events:
            raise RuntimeError(f"Missing {execution_leg} CORE event evidence: {source_events}")
        return []

    destination.mkdir(parents=True, exist_ok=True)
    published: list[dict[str, Any]] = []
    for source_file in event_files:
        records: list[str] = []
        for line in source_file.read_text(encoding="utf-8").splitlines():
            if not line.strip():
                continue
            event = json.loads(line)
            if event.get("language") not in {"cpp", "python"} or event.get("role") != "core":
                raise RuntimeError(
                    f"Unexpected CORE event in {execution_leg}: {source_file}: {event}"
                )
            event["implementation_id"] = IMPLEMENTATION_ID
            event["implementation_mode"] = "hybrid"
            event["execution_leg"] = execution_leg
            records.append(_canonical(event))
            published.append(event)
        if records:
            relative = source_file.relative_to(source_events)
            target_name = f"{execution_leg}__{relative.as_posix().replace('/', '__')}"
            (destination / target_name).write_text(
                "\n".join(records) + "\n", encoding="utf-8"
            )

    if not published and require_events:
        raise RuntimeError(f"Empty {execution_leg} CORE event evidence: {source_events}")

    # Project original CORE lifecycle records into the public log in timestamp order.
    log_path = destination / "implementation_execution.log"
    for event in sorted(published, key=lambda item: item.get("timestamp_unix_ms", 0)):
        label = "START" if event.get("event") == "stage_start" else "END"
        line = (
            f"[IMPLEMENTATION][{label}] mode=HYBRID "
            f"language={str(event['language']).upper()} role=CORE "
            f"stage={event['stage']} status={event['status']} "
            f"implementation_id={IMPLEMENTATION_ID} module={event.get('module', '')} "
            f"execution_leg={execution_leg} message={event.get('message', '')}"
        )
        with log_path.open("a", encoding="utf-8", newline="\n") as stream:
            stream.write(line + "\n")
            stream.flush()
        print(line, flush=True)
    return published


def _prepare_workspace_directories(
    workspace: Path,
) -> tuple[Path, Path, Path]:
    """Create the public OECD-style workspace with exactly three directories."""
    workspace.mkdir(parents=True, exist_ok=True)
    for stale in (workspace / "python", workspace / "cpp", workspace / "hybrid"):
        if stale.exists():
            shutil.rmtree(stale)
    events_workspace = workspace / "events"
    input_workspace = workspace / "input"
    results_workspace = workspace / "results"
    for owned in (events_workspace, input_workspace, results_workspace):
        if owned.exists():
            shutil.rmtree(owned)
        owned.mkdir(parents=True)
    return events_workspace, input_workspace, results_workspace



def _append_execution_log(
    events_directory: Path, event: str, stage: str, status: str, message: str,
) -> None:
    """Append concise route-level evidence, including failures before CORE startup."""
    events_directory.mkdir(parents=True, exist_ok=True)
    line = (
        f"[IMPLEMENTATION][{event}] mode=HYBRID role=IMPLEMENTATION "
        f"stage={stage} status={status} implementation_id={IMPLEMENTATION_ID} "
        f"message={message}"
    )
    with (events_directory / "implementation_execution.log").open(
        "a", encoding="utf-8", newline="\n"
    ) as stream:
        stream.write(line + "\n")
        stream.flush()
    print(line, flush=True)


def run_case(
    case_directory: Path,
    *,
    gmsh: str,
    flow_configuration: str,
    volume_mesh_size_mm: float,
    source_surface_mesh_size_mm: float,
    timeout_seconds: float,
    geometry_executable: Path | None = None,
) -> Path:
    if flow_configuration not in {"dividing", "combining"}:
        raise ValueError("flow_configuration must be dividing or combining")
    workspace = case_directory.expanduser().resolve()
    if workspace == ROOT or ROOT in workspace.parents:
        raise ValueError("Generated Hybrid assets must stay outside the OneFLOW source tree")

    # Establish the public route workspace and its execution log before any
    # executable discovery or child-process work can fail.
    events_workspace, input_workspace, results_workspace = (
        _prepare_workspace_directories(workspace)
    )
    _append_execution_log(
        events_workspace, "START", "hybrid_route_execution", "RUNNING",
        f"Crawford Y-junction {flow_configuration} Hybrid route started.",
    )
    core_temp = None
    try:
        executable = geometry_executable
        if executable is None:
            from tools.oneflow_gui.executable_discovery import discover_geometry_executable
            executable = discover_geometry_executable(ROOT)
        executable = executable.expanduser().resolve()
        if not executable.is_file():
            raise FileNotFoundError(f"OneFLOW_Geometry_CLI does not exist: {executable}")

        # Each CORE gets a complete isolated stl_to_gmsh workspace outside the
        # published Hybrid tree. Only canonical artifacts are published after parity.
        core_temp = tempfile.TemporaryDirectory(prefix="oneflow-y-junction-hybrid-")
        core_temp_workspace = Path(core_temp.name)
        python_workspace = core_temp_workspace / "python"
        cpp_workspace = core_temp_workspace / "cpp"
        python_workspace.mkdir()
        cpp_workspace.mkdir()

        common = [
            "--gmsh", gmsh,
            "--flow-configuration", flow_configuration,
            "--volume-mesh-size-mm", str(volume_mesh_size_mm),
            "--source-surface-mesh-size-mm", str(source_surface_mesh_size_mm),
            "--timeout-seconds", str(timeout_seconds),
        ]
        python_command = [
            sys.executable, "-B", str(PYTHON_RUNNER),
            "--case-directory", str(python_workspace), *common,
        ]
        cpp_command = [
            sys.executable, "-B", str(CPP_RUNNER),
            "--case-directory", str(cpp_workspace), *common,
            "--geometry-executable", str(executable),
        ]
        for stage, label, command, core_workspace, execution_leg in (
            (
                "python_reference_execution", "Python reference route",
                python_command, python_workspace, "python_reference",
            ),
            (
                "cpp_native_execution", "C++ native route",
                cpp_command, cpp_workspace, "cpp_native",
            ),
        ):
            _append_execution_log(
                events_workspace, "START", stage, "RUNNING", f"{label} started.",
            )
            try:
                subprocess.run(command, cwd=ROOT, check=True, timeout=timeout_seconds * 4)
            except BaseException as error:
                # Preserve partial CORE evidence when a child fails mid-route.
                try:
                    _publish_core_events(
                        core_workspace, events_workspace, execution_leg, require_events=False,
                    )
                except (OSError, ValueError, RuntimeError, json.JSONDecodeError) as evidence_error:
                    print(
                        f"WARNING: could not publish partial {execution_leg} CORE events: "
                        f"{evidence_error}", flush=True,
                    )
                _append_execution_log(
                    events_workspace, "END", stage, "FAIL", f"{label} failed: {error}",
                )
                raise
            _publish_core_events(core_workspace, events_workspace, execution_leg)
            _append_execution_log(
                events_workspace, "END", stage, "PASS", f"{label} completed.",
            )

        parity = _compare_cut_results(python_workspace, cpp_workspace, flow_configuration)
        stem = f"crawford_2005_y_junction_{flow_configuration}.generic_planar_cut"
        shutil.copytree(python_workspace / "input", input_workspace, dirs_exist_ok=True)
        shutil.copytree(python_workspace / "results", results_workspace, dirs_exist_ok=True)
        python_mesh = python_workspace / "results" / f"{stem}.msh"
        python_report_path = python_workspace / "results" / f"{stem}.route-report.json"
        final_mesh = results_workspace / f"{stem}.msh"
        shutil.copy2(python_mesh, final_mesh)
        shutil.copy2(python_mesh.with_suffix(".geo"), final_mesh.with_suffix(".geo"))
        shutil.copy2(python_mesh.with_suffix(".report.json"), final_mesh.with_suffix(".report.json"))

        report = _json(python_report_path)
        report.update({
            "implementation": "hybrid",
            "implementation_id": IMPLEMENTATION_ID,
            "hybrid_core_parity": parity,
            "hybrid_core_execution": {
                "python": "isolated temporary workspace; parity passed",
                "cpp": "isolated temporary workspace; parity passed",
                "published_artifacts": "canonical input/ and results/ workspace",
            },
            "source_geometry_file": str(input_workspace / flow_configuration / f"{stem}.source.geo"),
            "source_surface_mesh_file": str(input_workspace / flow_configuration / f"{stem}.source.surface.msh"),
            "source_stl_file": str(input_workspace / flow_configuration / f"{stem}.source.stl"),
            "cut_report": str(input_workspace / flow_configuration / f"{stem}.cut" / "cut_report.json"),
            "surface_validation_report": str(input_workspace / flow_configuration / f"{stem}.cut" / "surface_validation.report.json"),
            "mesh_file": str(final_mesh),
            "mesh_sha256": _sha256(final_mesh),
        })
        final_report = results_workspace / f"{stem}.route-report.json"
        final_report.write_text(json.dumps(report, indent=2, sort_keys=True) + "\n", encoding="utf-8")

        from tools.verification.implementation_detection import scan_implementation_logs
        evidence = scan_implementation_logs(events_workspace)
        if evidence.get("status") != "PASS" or len(evidence.get("implementations", [])) != 1:
            raise RuntimeError(f"Hybrid CORE event evidence is incomplete: {json.dumps(evidence, sort_keys=True)}")
        implementation = evidence["implementations"][0]
        required_stages = {
            "surface_cut", "cut_surface_export",
            "surface_validation", "volume_mesh_generation",
        }
        observed_stages = set(implementation.get("observed_stages", []))
        core_records = [
            json.loads(line)
            for event_file in events_workspace.glob("*.events.jsonl")
            for line in event_file.read_text(encoding="utf-8").splitlines()
            if line.strip()
        ]
        required_language_stages = {
            ("python_reference", "python", "surface_cut"),
            ("python_reference", "python", "surface_validation"),
            ("python_reference", "python", "volume_mesh_generation"),
            ("cpp_native", "cpp", "surface_cut"),
            ("cpp_native", "cpp", "cut_surface_export"),
            ("cpp_native", "python", "surface_validation"),
            ("cpp_native", "python", "volume_mesh_generation"),
        }
        observed_language_stages = {
            (event.get("execution_leg"), event.get("language"), event.get("stage"))
            for event in core_records
        }
        missing_language_stages = sorted(required_language_stages - observed_language_stages)
        if (
            implementation.get("classification") != "Hybrid"
            or implementation.get("languages") != ["cpp", "python"]
            or implementation.get("implementation_ids") != [IMPLEMENTATION_ID]
            or not required_stages.issubset(observed_stages)
            or missing_language_stages
            or any(event.get("implementation_mode") != "hybrid" for event in core_records)
        ):
            raise RuntimeError(
                "Hybrid CORE event evidence does not prove the complete Python/C++ execution "
                f"chain: {json.dumps({'implementation': implementation, 'missing_language_stages': missing_language_stages}, sort_keys=True)}"
            )
        print(
            f"PASS: Crawford Y-junction {flow_configuration} Hybrid Python/C++ CORE parity "
            f"and MSH 4.1 validation: {final_mesh}",
            flush=True,
        )
        _append_execution_log(
            events_workspace, "END", "hybrid_route_execution", "PASS",
            f"Crawford Y-junction {flow_configuration} Hybrid route completed; parity and MSH 4.1 checks passed.",
        )
        return final_mesh
    except BaseException as error:
        _append_execution_log(
            events_workspace, "END", "hybrid_route_execution", "FAIL",
            f"{type(error).__name__}: {error}",
        )
        raise
    finally:
        if core_temp is not None:
            core_temp.cleanup()

def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--case-directory", type=Path, required=True)
    parser.add_argument("--gmsh", default="gmsh")
    parser.add_argument("--flow-configuration", choices=("dividing", "combining"), required=True)
    parser.add_argument("--volume-mesh-size-mm", type=float, default=5.08)
    parser.add_argument("--source-surface-mesh-size-mm", type=float, default=5.08)
    parser.add_argument("--timeout-seconds", type=float, default=120.0)
    parser.add_argument("--geometry-executable", type=Path)
    args = parser.parse_args()
    try:
        run_case(
            args.case_directory,
            gmsh=args.gmsh,
            flow_configuration=args.flow_configuration,
            volume_mesh_size_mm=args.volume_mesh_size_mm,
            source_surface_mesh_size_mm=args.source_surface_mesh_size_mm,
            timeout_seconds=args.timeout_seconds,
            geometry_executable=args.geometry_executable,
        )
    except (OSError, ValueError, RuntimeError, subprocess.CalledProcessError, subprocess.TimeoutExpired) as error:
        parser.exit(2, f"Crawford Y-junction Hybrid Generic Planar Cut failed: {error}\n")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
