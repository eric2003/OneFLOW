"""Build commands for the existing OneFLOW unit and regression test runners."""

from __future__ import annotations

import os
import shlex
import shutil
import subprocess
import sys
from dataclasses import dataclass
from pathlib import Path

from .command_line import format_command_arguments
from .task_types import ExecutionLocation, TaskType, task_definition


def oneflow_executable_path(
    repository_root: Path,
    build_config: str = "Debug",
    *,
    platform_name: str | None = None,
) -> Path:
    """Return the conventional build output for the current platform."""
    if build_config not in {"Debug", "Release"}:
        raise ValueError(f"Unsupported CMake build configuration: {build_config!r}")
    root = Path(repository_root).resolve()
    platform_value = (platform_name or os.name).lower()
    build_directory = root / "build"
    if platform_value in {"nt", "windows"}:
        return build_directory / "bin" / build_config / "OneFLOW.exe"

    single_config_executable = build_directory / "bin" / "OneFLOW"
    if single_config_executable.is_file():
        return single_config_executable

    multi_config_cache = build_directory / "CMakeCache.txt"
    if multi_config_cache.is_file():
        cache_text = multi_config_cache.read_text(encoding="utf-8", errors="replace")
        if "CMAKE_CONFIGURATION_TYPES:" in cache_text:
            return build_directory / "bin" / build_config / "OneFLOW"
    return single_config_executable


def summarize_test_output(
    output_lines: list[str], *, include_failed_cases: bool = True
) -> tuple[str, ...]:
    """Extract framework test counts and actionable failure details from output."""
    import re

    output = "\n".join(output_lines)
    summary: list[str] = []
    unittest_results = re.findall(
        r"Ran (\d+) tests?[^\n]*(?:\n[ \t]*)?(?:\n[ \t]*)?"
        r"(FAILED \(([^)]*)\)|OK(?: \(([^)]*)\))?)",
        output,
    )
    ctest_matches = re.findall(
        r"(\d+)% tests passed, (\d+) tests failed out of (\d+)",
        output,
    )
    if unittest_results:
        total = sum(int(item[0]) for item in unittest_results)
        failed = 0
        skipped = 0
        for _, _, failed_status, ok_status in unittest_results:
            status = failed_status or ok_status or ""

            def status_count(name: str) -> int:
                match = re.search(rf"{name}=(\d+)", status)
                return int(match.group(1)) if match else 0

            failed += status_count("failures") + status_count("errors")
            skipped += status_count("skipped")
        passed = max(total - failed - skipped, 0)
        summary.append(
            f"Python unittest cases: {total} run, {passed} passed, "
            f"{failed} failed, {skipped} skipped."
        )
    if ctest_matches:
        total = sum(int(item[2]) for item in ctest_matches)
        failed = sum(int(item[1]) for item in ctest_matches)
        skipped_block = re.search(
            r"The following tests did not run:\s*((?:\n[ \t]+\d+\s+-[^\n]*)+)",
            output,
        )
        skipped = (
            len(re.findall(r"^\s*\d+\s+-", skipped_block.group(1), re.MULTILINE))
            if skipped_block
            else 0
        )
        passed = max(total - failed - skipped, 0)
        summary.append(
            f"CTest cases: {total} run, {passed} passed, "
            f"{failed} failed, {skipped} skipped."
        )

    failure_markers = (
        "FAIL:",
        "ERROR:",
        "FAILED:",
        "The following tests FAILED:",
        "Traceback (most recent call last):",
        "fatal error",
        "error ",
        "AssertionError:",
    )
    failure_start = next(
        (
            index
            for index, line in enumerate(output_lines)
            if line.lstrip().startswith(failure_markers)
        ),
        None,
    )
    failed_unittest_cases = []
    for line in output_lines:
        match = re.match(r"^\s*(FAIL|ERROR):\s+(.+?)\s*$", line)
        if match:
            case_name = match.group(2)
            if case_name not in failed_unittest_cases:
                failed_unittest_cases.append(case_name)
    if failed_unittest_cases and include_failed_cases:
        summary.append("Failed unittest cases:")
        summary.extend(f"  - {case_name}" for case_name in failed_unittest_cases)

    skipped_unittest_cases = []
    for line in output_lines:
        match = re.match(
            r"^\s*(test\S+)\s+\(([^)]+)\)\s+\.\.\.\s+skipped(?:\s+.+)?$",
            line,
        )
        if match:
            case_name = f"{match.group(1)} ({match.group(2)})"
            if case_name not in skipped_unittest_cases:
                skipped_unittest_cases.append(case_name)
    if skipped_unittest_cases:
        summary.append("Skipped unittest cases:")
        summary.extend(f"  - {case_name}" for case_name in skipped_unittest_cases)

    if failure_start is not None:
        details = output_lines[failure_start:]
        summary.append("Failure details:")
        summary.extend(details[:120])
        if len(details) > 120:
            summary.append(f"... {len(details) - 120} additional lines omitted.")
    return tuple(summary)


def format_final_test_status(passed: bool, report: str) -> str:
    """Format command and framework case counts on the final status line."""
    import re

    status = "PASS" if passed else "FAIL"
    details: list[str] = []
    command_counts = re.search(
        r"Test command summary:\s*\n\s*Total: (\d+)\s*\n"
        r"\s*Passed: (\d+)\s*\n\s*Failed: (\d+)\s*\n"
        r"\s*Not run: (\d+)",
        report,
    )
    if command_counts:
        total, command_passed, command_failed, not_run = map(
            int, command_counts.groups()
        )
        details.append(
            f"Commands: {command_passed} passed, {command_failed} failed, "
            f"{not_run} not run ({total} total)"
        )

    case_patterns = (
        (
            "Python unittest",
            r"Python unittest cases: (\d+) run, (\d+) passed, "
            r"(\d+) failed, (\d+) skipped\.",
        ),
        (
            "CTest",
            r"CTest cases: (\d+) run, (\d+) passed, "
            r"(\d+) failed, (\d+) skipped\.",
        ),
    )
    for label, pattern in case_patterns:
        matches = re.findall(pattern, report)
        if not matches:
            continue
        counts = [sum(int(item[index]) for item in matches) for index in range(4)]
        total, case_passed, case_failed, skipped = counts
        details.append(
            f"{label}: {case_passed} passed, {case_failed} failed, "
            f"{skipped} skipped ({total} total)"
        )

    suffix = " | " + " | ".join(details) if details else ""
    return f"FINAL STATUS: {status}{suffix}"


@dataclass(frozen=True, slots=True)
class TestCommand:
    """One existing test command and the directory in which it must run."""

    label: str
    arguments: tuple[str, ...]
    working_directory: Path
    task_type: TaskType = TaskType.UNIT_TESTS


_PYTHON_UNIT_TESTS = (
    ("Workbench task type tests", ("-m", "unittest", "tools.oneflow_gui.test_task_types")),
    ("Mesh workflow tests", ("-m", "unittest", "discover", "-s", "tools", "-p", "test_mesh_workflow.py")),
    ("Mesh export tests", ("-m", "unittest", "discover", "-s", "tools/mesh_export", "-p", "test_*.py")),
    ("Mesh case catalog tests", ("tools/test_mesh_cases.py",)),
    ("Gmsh to OneFLOW case tests", ("tools/test_gmsh_to_oneflow_case.py",)),
    ("STL-to-Gmsh geometry tests", ("-m", "unittest", "grid.tests.python.stl_to_gmsh.test_stl_to_gmsh_geometry")),
    ("Shared MSH surface export tests", ("-m", "unittest", "grid.tests.python.stl_to_gmsh.test_surface_mesh_export")),
    ("STL mesh validation tests", ("-m", "unittest", "grid.tests.python.stl_to_gmsh.test_mesh_validation")),
    ("STL planar-cut argument tests", ("-m", "unittest", "grid.tests.python.stl_to_gmsh.test_planar_cut")),
    ("Generic STL remeshing baseline tests", ("-m", "unittest", "grid.tests.python.stl_to_gmsh.test_generic_stl_remeshing")),
    ("STL-to-Gmsh run report tests", ("-m", "unittest", "grid.tests.python.stl_to_gmsh.test_run_report")),
    ("Gmsh retry policy tests", ("-m", "unittest", "grid.tests.python.stl_to_gmsh.test_gmsh_retry")),
    ("STL geometry generator tests", ("-m", "unittest", "grid.tests.python.stl_to_gmsh.test_stl_geometry_generation")),
    ("Pipe-bend STL geometry tests", ("-m", "unittest", "grid.tests.python.stl_to_gmsh.test_pipe_bend_geometry")),
    ("Pipe-bend route implementation event tests", ("-m", "unittest", "grid.tests.python.stl_to_gmsh.test_pipe_bend_route_events")),
    ("Pipe-bend Manual STL implementation event tests", ("-m", "unittest", "grid.tests.python.stl_to_gmsh.test_pipe_bend_manual_route_events")),
    ("Pipe-bend Generic Planar Cut contract tests", ("-m", "unittest", "grid.tests.python.stl_to_gmsh.test_pipe_bend_generic_planar_cut")),
    ("Pipe-bend mesh topology option tests", ("-m", "unittest", "grid.tests.python.stl_to_gmsh.test_pipe_bend_mesh_options")),
    ("S-bend STL geometry tests", ("-m", "unittest", "grid.tests.python.stl_to_gmsh.test_s_bend_geometry")),
    ("Shared STL region provenance tests", ("-m", "unittest", "grid.tests.python.stl_to_gmsh.test_region_provenance")),
    ("Variable-diameter pipe geometry tests", ("-m", "unittest", "grid.tests.python.stl_to_gmsh.test_variable_diameter_pipe_geometry")),
    ("Reusable swept-surface geometry tests", ("-m", "unittest", "grid.tests.python.stl_to_gmsh.test_swept_surface")),
    ("Straight circular diffuser geometry tests", ("-m", "unittest", "grid.tests.python.stl_to_gmsh.test_straight_circular_diffuser_geometry")),
    ("Rectangular C-bend diffuser geometry tests", ("-m", "unittest", "grid.tests.python.stl_to_gmsh.test_rectangular_c_bend_diffuser_geometry")),
    ("Straight rectangular duct geometry and route tests", ("-m", "unittest", "grid.tests.python.stl_to_gmsh.test_straight_rectangular_duct")),
    ("Straight hexagonal duct geometry tests", ("-m", "unittest", "grid.tests.python.stl_to_gmsh.test_straight_hexagonal_duct")),
    ("Rectangular straight diffuser geometry tests", ("-m", "unittest", "grid.tests.python.stl_to_gmsh.test_rectangular_straight_diffuser_geometry")),
    ("Rectangular diffuser native C++ route tests", ("-m", "unittest", "grid.tests.python.stl_to_gmsh.test_rectangular_diffuser_cpp")),
    ("Pipe-tee benchmark geometry tests", ("-m", "unittest", "grid.tests.python.stl_to_gmsh.test_pipe_tee_geometry")),
    ("T-junction shared surface region tests", ("-m", "unittest", "grid.tests.python.stl_to_gmsh.test_pipe_tee_surface_regions")),
    ("T-junction surface export contract tests", ("-m", "unittest", "grid.tests.python.stl_to_gmsh.test_pipe_tee_surface_export_contract")),
    ("Native ASCII/Binary STL conversion tests", ("-m", "unittest", "grid.tests.python.stl_to_gmsh.test_stl_format_conversion_cpp")),
    ("Native C++ STL inspection Workbench tests", ("-m", "unittest", "tools.oneflow_gui.test_stl_inspection_dialog")),
    ("Shared Gmsh MSH reader tests", ("-m", "unittest", "grid.tests.python.stl_to_gmsh.test_gmsh_mesh_reader")),
    ("Circular-tee comparison geometry tests", ("-m", "unittest", "grid.tests.python.stl_to_gmsh.test_circular_tee_comparison")),
    ("Circular pipe fixture tests", ("-m", "unittest", "grid.tests.python.stl_to_gmsh.test_circular_pipe_fixture")),
    ("Circular pipe geometry tests", ("-m", "unittest", "grid.tests.python.stl_to_gmsh.test_circular_pipe_geometry")),
    ("Circular-tee Generic Planar Cut placement tests", ("-m", "unittest", "grid.tests.python.stl_to_gmsh.test_circular_tee_cut_planes")),
    ("Cylinder-intersection Gmsh reparametrization tests", ("-m", "unittest", "grid.tests.python.stl_to_gmsh.test_cylinder_intersection_parametrization")),
    ("Isolated horizontal-cylinder STL diagnostic tests", ("-m", "unittest", "grid.tests.python.stl_to_gmsh.test_horizontal_cylinder_diagnostic")),
    ("Square-duct T-junction geometry tests", ("-m", "unittest", "grid.tests.python.stl_to_gmsh.test_square_pipe_tee")),
    ("Square-duct OCC T-junction route tests", ("-m", "unittest", "grid.tests.python.stl_to_gmsh.test_pipe_tee_square_occ")),
    ("Square-duct Generic Planar Cut route tests", ("-m", "unittest", "grid.tests.python.stl_to_gmsh.test_pipe_tee_square_generic_planar_cut")),
    ("Square-duct native C++ route tests", ("-m", "unittest", "grid.tests.python.stl_to_gmsh.test_pipe_tee_square_cpp")),
    ("Pipe Tee cross-over experiment tests", ("-m", "unittest", "grid.tests.python.stl_to_gmsh.test_pipe_tee_cross_over_experiment")),
    ("OECD/NEA-Vattenfall Generic Planar Cut tests", ("-m", "unittest", "grid.tests.python.stl_to_gmsh.test_pipe_tee_generic_planar_cut")),
    ("Pipe Tee cross-over Workbench tests", ("-m", "unittest", "tools.oneflow_gui.test_pipe_tee_cross_over_dialog")),
    ("Circular-duct manual STL T-junction tests", ("-m", "unittest", "grid.tests.python.stl_to_gmsh.test_pipe_tee_circular_manual")),
    ("Circular-duct OCC Native C++ route tests", ("-m", "unittest", "grid.tests.python.stl_to_gmsh.test_circular_tee_occ_native_cpp")),
    ("Circular-duct route validation tests", ("-m", "unittest", "grid.tests.python.stl_to_gmsh.test_circular_tee_route_validation")),
    ("Crawford 2005 Y-junction OCC Native tests", ("-m", "unittest", "grid.tests.python.stl_to_gmsh.test_y_junction_occ_native")),
    ("Crawford 2005 Y-junction OCC-to-STL tests", ("-m", "unittest", "grid.tests.python.stl_to_gmsh.test_y_junction_occ_to_stl")),
    ("Crawford 2005 Y-junction Generic Planar Cut tests", ("-m", "unittest", "grid.tests.python.stl_to_gmsh.test_y_junction_generic_planar_cut")),
    ("Crawford 2005 Y-junction Manual STL tests", ("-m", "unittest", "grid.tests.python.stl_to_gmsh.test_crawford_manual_stl")),
    ("Crawford 2005 Y-junction native C++ tests", ("-m", "unittest", "grid.tests.python.stl_to_gmsh.test_y_junction_cpp_native")),
    ("Circular-duct Manual STL remeshing and volume-mesh tests", ("-m", "unittest", "grid.tests.python.stl_to_gmsh.test_circular_tee_manual_remeshing")),
    ("STL surface validation tests", ("-m", "unittest", "grid.tests.python.stl_import.test_surface_validation")),
    ("STL surface validation contract tests", ("-m", "unittest", "grid.tests.python.stl_import.test_surface_validation_contract")),
    ("Analytic cylinder cutting tests", ("-m", "unittest", "grid.tests.python.stl_import.test_analytic_cylinder_cut")),
    ("Generic STL surface cutting tests", ("-m", "unittest", "grid.tests.python.stl_import.test_generic_stl_surface_cut")),
    ("STL surface-cut topology coincidence tests", ("-m", "unittest", "grid.tests.python.stl_import.test_surface_cut_topology_cases")),
    ("Indexed STL vertex registry tests", ("-m", "unittest", "grid.tests.python.stl_import.test_indexed_surface")),
    ("STL source-to-cut diagnostic tests", ("-m", "unittest", "grid.tests.python.stl_import.test_surface_cut_diagnostics")),
    ("STL port-boundary topology preservation tests", ("-m", "unittest", "grid.tests.python.stl_import.test_port_boundary_topology")),
    ("STL cut-boundary provenance validation tests", ("-m", "unittest", "grid.tests.python.stl_import.test_port_topology_provenance")),
    ("STL existing source-cap topology tests", ("-m", "unittest", "grid.tests.python.stl_import.test_surface_cut_existing_cap")),
    ("STL clipping tolerance-band regression tests", ("-m", "unittest", "grid.tests.python.stl_import.test_surface_cut_tolerance_band")),
    ("Analytic cylinder volume mesh tests", ("-m", "unittest", "grid.tests.python.stl_to_gmsh.test_cylinder_volume_mesh")),
    ("Cylinder cutting Workbench tests", ("-m", "unittest", "tools.oneflow_gui.test_cylinder_cut_dialog")),
    ("Oblique cylinder cutting Workbench tests", ("-m", "unittest", "tools.oneflow_gui.test_oblique_cylinder_cut_dialog")),
    ("Preflight dialog tests", ("-m", "unittest", "tools.oneflow_gui.test_preflight_dialog")),
    ("Native and Python STL-to-Gmsh Case tests", ("-m", "unittest", "grid.tests.python.stl_to_gmsh.test_stl_to_gmsh_cases")),
    ("Mesh-to-CFD workflow contract tests", ("-m", "unittest", "tools.verification.test_mesh_workflow_contracts")),
    ("Mesh-to-CFD Validation tests", ("-m", "unittest", "tools.oneflow_gui.test_mesh_validation")),
    ("MeshSnapshot contract tests", ("-m", "unittest", "tools.mesh_contracts.test_snapshot")),
    ("Pipe geometry family contract tests", ("-m", "unittest", "tools.mesh_contracts.test_pipe_geometry")),
    ("Unstructured CGNS writer architecture tests", ("-m", "unittest", "tools.mesh_contracts.test_unstructured_cgns_writer_architecture")),
    ("Flat-plate layout compiler tests", ("-m", "unittest", "grid.tests.python.mesh_layout.test_compile_flat_plate")),
    ("Explicit layout topology tests", ("-m", "unittest", "grid.tests.python.mesh_layout.test_layout_topology")),
    ("Desktop service tests", ("-m", "unittest", "tools.oneflow_gui.test_services")),
    ("Background task process identity and recovery tests", ("-m", "unittest", "tools.oneflow_gui.test_process_identity")),
    ("Project repository tests", ("-m", "unittest", "tools.oneflow_gui.test_project_repository")),
    ("Case script discovery tests", ("-m", "unittest", "tools.oneflow_gui.test_script_file_discovery")),
    ("Case repository command tests", ("-m", "unittest", "tools.oneflow_gui.test_case_repository")),
    ("Case implementation selection tests", ("-m", "unittest", "tools.oneflow_gui.test_implementation_selection")),
    ("Case implementation audit tests", ("-m", "unittest", "tools.verification.test_case_implementation_audit")),
    ("Development case selector layout tests", ("-m", "unittest", "tools.oneflow_gui.test_case_database_selection_dialog")),
    ("Project window tests", ("-m", "unittest", "tools.oneflow_gui.test_project_window")),
    ("Parameter document tests", ("-m", "unittest", "tools.oneflow_gui.test_parameter_document")),
    ("Logical parameter model tests", ("-m", "unittest", "tools.oneflow_gui.test_parameter_model")),
    ("File-independent parameter resolution tests", ("-m", "unittest", "tools.oneflow_gui.test_parameter_resolution")),
    ("Declarative Case profile tests", ("-m", "unittest", "tools.oneflow_gui.test_case_profile")),
    ("Runtime parameter consumer evidence tests", ("-m", "unittest", "tools.oneflow_gui.test_parameter_consumer_catalog")),
    ("CFD nomenclature knowledge tests", ("-m", "unittest", "tools.verification.test_nomenclature_catalog")),
    ("Parameter catalog database tests", ("-m", "unittest", "tools.oneflow_gui.test_parameter_catalog_store")),
    ("User data path tests", ("-m", "unittest", "tools.oneflow_gui.test_user_data_paths")),
    ("Cross-platform path utility tests", ("-m", "unittest", "tools.oneflow_gui.test_path_utils")),
    ("Python runtime cache isolation tests", ("-m", "unittest", "tools.oneflow_gui.test_python_runtime")),
    ("Application settings tests", ("-m", "unittest", "tools.oneflow_gui.test_application_settings")),
    ("Runtime environment capability assessment tests", ("-m", "unittest", "tools.oneflow_gui.test_runtime_environment")),
    ("Runtime capability snapshot service tests", ("-m", "unittest", "tools.oneflow_gui.test_runtime_capabilities")),
    ("Gmsh runtime probe tests", ("-m", "unittest", "tools.oneflow_gui.test_gmsh_runtime")),
    ("Runtime environment query tests", ("-m", "unittest", "tools.oneflow_gui.test_runtime_environment_dialog")),
    ("Per-run environment evidence tests", ("-m", "unittest", "tools.oneflow_gui.test_run_environment_evidence")),
    ("Run history environment evidence view tests", ("-m", "unittest", "tools.oneflow_gui.test_run_history_dialog")),
    ("Workflow persistence tests", ("-m", "unittest", "tools.oneflow_gui.test_workflow_repository")),
    ("Workspace persistence tests", ("-m", "unittest", "tools.oneflow_gui.test_workspace_repository")),
    ("Workspace execution adapter tests", ("-m", "unittest", "tools.oneflow_gui.test_workspace_workflow_adapter")),
    ("Workflow command tests", ("-m", "unittest", "tools.oneflow_gui.test_workflow_execution")),
    ("Workflow dependency tests", ("-m", "unittest", "tools.oneflow_gui.test_workflow_dependencies")),
    ("Workflow plan tests", ("-m", "unittest", "tools.oneflow_gui.test_workflow_plan")),
    ("Workflow graph runner tests", ("-m", "unittest", "tools.oneflow_gui.test_workflow_graph_runner")),
    ("Workflow process tests", ("-m", "unittest", "tools.oneflow_gui.test_workflow_process")),
    ("Runtime override tests", ("-m", "unittest", "tools.oneflow_gui.test_workflow_runtime_overrides")),
    ("Workflow case staging tests", ("-m", "unittest", "tools.oneflow_gui.test_workflow_case_runtime")),
    ("GUI test command builder tests", ("-m", "unittest", "tools.oneflow_gui.test_test_runner")),
    ("GUI launcher configuration tests", ("-m", "unittest", "tools.oneflow_gui.test_launcher")),
    ("Qt Workbench startup tests", ("-m", "unittest", "tools.oneflow_gui.test_workbench_startup")),
    ("Structured test diagnostic tests", ("-m", "unittest", "tools.oneflow_gui.test_test_diagnostics")),
    ("Numerical verification catalog tests", ("-m", "unittest", "tools.verification.test_curve_catalog")),
    ("Vencat analytic reference tests", ("-m", "unittest", "tools.verification.test_vencat_reference")),
    ("Combined contract catalog tests", ("-m", "unittest", "tools.verification.test_contract_catalog")),
    ("Geometry audit tests", ("-m", "unittest", "tools.verification.test_geometry_audit")),
    ("Geometry implementation audit tests", ("-m", "unittest", "tools.verification.test_geometry_implementation_audit")),
    ("Runtime implementation detection tests", ("-m", "unittest", "tools.verification.test_implementation_detection")),
    ("Implementation stage event lifecycle tests", ("-m", "unittest", "tools.verification.test_implementation_events")),
    ("Python runtime policy audit tests", ("-m", "unittest", "tools.verification.test_python_runtime_policy_audit")),
    ("Python source artifact audit tests", ("-m", "unittest", "tools.verification.test_python_source_artifact_audit")),
    ("CPP Manual STL migration ledger tests", ("-m", "unittest", "tools.verification.test_cpp_manual_stl_migration")),
    ("Geometry compatibility policy tests", ("-m", "unittest", "tools.verification.test_geometry_compatibility_policy")),
    ("Change preflight tests", ("-m", "unittest", "tools.verification.test_preflight")),
    ("Change Gate selection tests", ("-m", "unittest", "tools.verification.test_change_gate")),
    ("Verification execution record tests", ("-m", "unittest", "tools.verification.test_execution_records")),
    ("Contract verification status tests", ("-m", "unittest", "tools.verification.test_contract_verification")),
    ("Python execution capture tests", ("-m", "unittest", "tools.oneflow_gui.test_execution_capture")),
    ("CTest execution evidence tests", ("-m", "unittest", "tools.oneflow_gui.test_ctest_execution_capture")),
    ("Workflow execution evidence tests", ("-m", "unittest", "tools.oneflow_gui.test_workflow_execution_capture")),
    ("Case execution evidence tests", ("-m", "unittest", "tools.oneflow_gui.test_case_execution_capture")),
    ("Case contract residual runner tests", ("-m", "unittest", "tools.oneflow_gui.test_case_contract_run")),
    ("Test worker execution evidence tests", ("-m", "unittest", "tools.oneflow_gui.test_test_dialog_execution_capture")),
    ("CMake test catalog tests", ("-m", "unittest", "tools.verification.test_cmake_test_catalog")),
    ("Configured CTest discovery tests", ("-m", "unittest", "tools.verification.test_ctest_discovery")),
    ("Contract to configured CTest evidence tests", ("-m", "unittest", "tools.verification.test_ctest_evidence")),
    ("Contract Workbench dialog tests", ("-m", "unittest", "tools.oneflow_gui.test_contract_workbench_dialog")),
    ("Mesh Generation Workbench dialog tests", ("-m", "unittest", "tools.oneflow_gui.test_mesh_generation_dialog")),
    ("Native STL conversion dialog tests", ("-m", "unittest", "tools.oneflow_gui.test_stl_format_conversion_dialog")),
    ("Sparse STL surface remeshing tests", ("-m", "unittest", "tools.oneflow_gui.test_stl_surface_remesh")),
    ("Mesh project lifecycle tests", ("-m", "unittest", "tools.oneflow_gui.test_mesh_project")),
    ("Geometry asset store tests", ("-m", "unittest", "tools.oneflow_gui.test_geometry_asset_store")),
    ("Mesh project tests", ("-m", "unittest", "tools.oneflow_gui.test_mesh_project")),
    ("Boundary Conditions Workbench tests", ("-m", "unittest", "tools.oneflow_gui.test_boundary_conditions_workbench")),
    ("Source editor process tests", ("-m", "unittest", "tools.oneflow_gui.test_source_editor")),
    ("Repository test inventory discovery tests", ("-m", "unittest", "tools.oneflow_gui.test_test_inventory")),
    ("Executable discovery tests", ("-m", "unittest", "tools.oneflow_gui.test_executable_discovery")),
    ("Process control tests", ("-m", "unittest", "tools.oneflow_gui.test_process_control")),
    ("Runtime platform boundary tests", ("-m", "unittest", "tools.oneflow_gui.test_platform_boundary")),
    ("Desktop integration tests", ("-m", "unittest", "tools.oneflow_gui.test_desktop_integration")),
    ("Case runner process tests", ("-m", "unittest", "tools.oneflow_gui.test_runner_process")),
    ("Shared process execution tests", ("-m", "unittest", "tools.oneflow_gui.test_process_execution")),
    ("Mesh layout editor document tests", ("-m", "unittest", "grid.tests.python.mesh_layout.test_editor_document")),
    ("Rectangle layout compiler tests", ("-m", "unittest", "grid.tests.python.mesh_layout.test_compile_rectangle")),
    ("Geometry analytic contract tests", ("-m", "unittest", "discover", "-s", "tools", "-p", "test_analytic_contracts.py")),
    ("Geometry scenario persistence tests", ("-m", "unittest", "discover", "-s", "tools", "-p", "test_scenario_contract_persistence.py")),
    ("Geometry scenario import tests", ("-m", "unittest", "discover", "-s", "tools", "-p", "test_scenario_import.py")),
    ("Geometry workbench fixture tests", ("-m", "unittest", "discover", "-s", "tools/geometry_workbench", "-p", "test_workbench_stub.py")),
    ("Background project runner tests", ("-m", "unittest", "tools.oneflow_gui.test_background_project_runner")),
    ("Background task host tests", ("-m", "unittest", "tools.oneflow_gui.test_background_task_host")),
    ("Background task manager tests", ("-m", "unittest", "tools.oneflow_gui.test_background_task_manager")),
    ("Background task registry tests", ("-m", "unittest", "tools.oneflow_gui.test_background_task_registry")),
    ("Portable file lock tests", ("-m", "unittest", "tools.oneflow_gui.test_file_lock")),
    ("Geometry contract bridge tests", ("-m", "unittest", "tools.oneflow_gui.test_geometry_contract_bridge")),
    ("Mesh layout project tests", ("-m", "unittest", "tools.oneflow_gui.test_mesh_layout_projects")),
    ("Project inventory tests", ("-m", "unittest", "tools.oneflow_gui.test_project_inventory")),
    ("Project template tests", ("-m", "unittest", "tools.oneflow_gui.test_project_templates")),
    ("RAE2822 project template tests", ("-m", "unittest", "tools.oneflow_gui.test_rae2822_project_template")),
    ("SA closure curve tests", ("-m", "unittest", "discover", "-s", "tools/verification", "-p", "test_sa_closure_curves.py")),
    ("Tkinter runner tests", ("gui/python/tkinter/test_oneflow_runner.py",)),
)

_PYTHON_TEST_EXCLUSIONS = {
    "tools/oneflow_gui/test_main_window.py": "Qt widget/queue tests; keep in a dedicated headless GUI test group.",
    "tools/oneflow_gui/test_new_project_dialog.py": "Qt dialog tests; keep in a dedicated headless GUI test group.",
    "tools/oneflow_gui/test_workspace_dialog.py": "Qt dialog tests; keep in a dedicated headless GUI test group.",
    "tools/oneflow_gui/test_native_stl_conversion_cli.py": "Requires a built OneFLOW_Geometry_CLI via ONEFLOW_GEOMETRY_EXECUTABLE; executed by the dedicated cross-platform native CLI integration steps in python-tools.yml.",
    "tools/verification/test_latex_preview.py": "Optional Matplotlib rendering dependency; run in the visualization-enabled test environment.",
}


def build_ctest_test_commands(
    repository_root: Path,
    *,
    build_config: str = "Debug",
) -> list[TestCommand]:
    """Return the CTest command when the source build tree has test metadata."""
    if build_config not in {"Debug", "Release"}:
        raise ValueError(f"Unsupported CMake build configuration: {build_config!r}")
    task = task_definition(TaskType.UNIT_TESTS)
    if task.execution_location is not ExecutionLocation.SOURCE_BUILD:
        raise RuntimeError("Unit tests must execute from the source build tree.")
    root = Path(repository_root).resolve()
    build_directory = root / "build"
    if not (build_directory / "CTestTestfile.cmake").is_file():
        return []
    return [
        TestCommand(
            "C++ unit tests (CTest)",
            ("ctest", "--output-on-failure", "--output-junit", str(build_directory / "ctest-results.xml"), "-C", build_config),
            build_directory,
        )
    ]


def build_python_test_commands(
    repository_root: Path,
    python: str | None = None,
) -> list[TestCommand]:
    """Return the explicit Python unittest command registry."""
    task = task_definition(TaskType.UNIT_TESTS)
    if task.execution_location is not ExecutionLocation.SOURCE_BUILD:
        raise RuntimeError("Unit tests must execute from the source build tree.")
    root = Path(repository_root).resolve()
    python_executable = python or sys.executable
    commands = []
    for label, arguments in _PYTHON_UNIT_TESTS:
        if arguments[:2] == ("-m", "unittest"):
            # Keep "discover" in its required position; verbosity follows it.
            if len(arguments) > 2 and arguments[2] == "discover":
                arguments = (*arguments[:3], "-v", *arguments[3:])
            else:
                arguments = (*arguments[:2], "-v", *arguments[2:])
        commands.append(TestCommand(label, (python_executable, *arguments), root))
    return commands


def build_unit_test_commands(
    repository_root: Path,
    python: str | None = None,
    *,
    build_config: str = "Debug",
    include_ctest: bool | None = None,
) -> list[TestCommand]:
    """Return the combined CTest and Python test commands for legacy callers."""
    if build_config not in {"Debug", "Release"}:
        raise ValueError(f"Unsupported CMake build configuration: {build_config!r}")
    root = Path(repository_root).resolve()
    commands = build_ctest_test_commands(root, build_config=build_config)
    if include_ctest is False:
        commands = []
    elif include_ctest is True and not commands:
        build_directory = root / "build"
        commands = [
            TestCommand(
                "C++ unit tests (CTest)",
                ("ctest", "--output-on-failure", "--output-junit", str(build_directory / "ctest-results.xml"), "-C", build_config),
                build_directory,
            )
        ]
    commands.extend(build_python_test_commands(root, python))
    return commands



def build_cmake_command(
    repository_root: Path,
    build_config: str = "Debug",
    *,
    rebuild: bool = False,
) -> TestCommand:
    """Build the selected single- or multi-configuration CMake build tree."""
    if build_config not in {"Debug", "Release"}:
        raise ValueError(f"Unsupported CMake build configuration: {build_config!r}")
    root = Path(repository_root).resolve()
    build_directory = root / "build"
    arguments = ["cmake", "--build", str(build_directory), "--config", build_config]
    if rebuild:
        arguments.append("--clean-first")
    label = f"CMake {'rebuild' if rebuild else 'build'} ({build_config})"
    return TestCommand(label, tuple(arguments), root)


def build_cmake_configure_command(
    repository_root: Path,
    build_config: str = "Debug",
) -> TestCommand:
    """Configure the repository build tree using the selected build configuration."""
    if build_config not in {"Debug", "Release"}:
        raise ValueError(f"Unsupported CMake build configuration: {build_config!r}")
    root = Path(repository_root).resolve()
    build_directory = root / "build"
    arguments = (
        "cmake",
        "..",
        "-D",
        "CMAKE_BUILD_TYPE=" + build_config,
    )
    return TestCommand(f"CMake configure ({build_config})", arguments, build_directory)


def cmake_build_tree_is_configured(build_directory: Path) -> bool:
    """Check for both CMake cache metadata and a generated build-system file."""
    build = Path(build_directory)
    has_cache = (build / "CMakeCache.txt").is_file()
    generated_files = ("build.ninja", "Makefile", "OneFLOW.sln")
    has_build_system = any((build / name).is_file() for name in generated_files)
    has_ctest_configuration = (build / "CTestTestfile.cmake").is_file()
    return has_cache and has_build_system and has_ctest_configuration


def build_default_test_commands(
    repository_root: Path,
    python: str | None = None,
    *,
    build_config: str = "Debug",
    platform_name: str | None = None,
) -> list[TestCommand]:
    """Build the selected executable when needed, then run CTest and Python tests."""
    if build_config not in {"Debug", "Release"}:
        raise ValueError(f"Unsupported CMake build configuration: {build_config!r}")
    root = Path(repository_root).resolve()
    executable = oneflow_executable_path(
        root, build_config, platform_name=platform_name
    )
    commands: list[TestCommand] = []
    if not executable.is_file():
        if not cmake_build_tree_is_configured(root / "build"):
            commands.append(build_cmake_configure_command(root, build_config))
        commands.append(build_cmake_command(root, build_config))
        commands.extend(
            build_unit_test_commands(
                root,
                python,
                build_config=build_config,
                include_ctest=True,
            )
        )
        return commands
    return build_unit_test_commands(root, python, build_config=build_config)


def available_suites(repository_root: Path) -> list[str]:
    """List existing suite manifests without introducing a second suite format."""
    suite_directory = Path(repository_root).resolve() / "test" / "suites"
    if not suite_directory.is_dir():
        return []
    return sorted(
        path.name for path in suite_directory.glob("*.txt") if path.is_file()
    )



def stage_regression_tests(
    repository_root: Path,
    destination: Path,
) -> Path:
    """Replace the dedicated user workspace with a fresh copy of the test tree."""
    task = task_definition(TaskType.CFD_GRID_REGRESSION)
    if task.execution_location is not ExecutionLocation.USER_WORKSPACE:
        raise RuntimeError("CFD/grid regression must execute from a user workspace.")
    root = Path(repository_root).resolve()
    source_test_directory = root / "test"
    if not source_test_directory.is_dir():
        raise FileNotFoundError(f"Test directory not found: {source_test_directory}")

    target = Path(destination).expanduser().resolve()
    try:
        target.relative_to(root)
    except ValueError:
        pass
    else:
        raise ValueError("CFD regression workspace must be outside the source repository")

    if target == root or target in root.parents:
        raise ValueError("CFD regression workspace cannot contain the source repository")

    if target.exists():
        if target.is_dir() and not target.is_symlink():
            shutil.rmtree(target)
        else:
            target.unlink()
    target.parent.mkdir(parents=True, exist_ok=True)
    shutil.copytree(source_test_directory, target)
    return target


def build_regression_command(
    repository_root: Path,
    executable: str | Path,
    suite_name: str,
    *,
    python: str | None = None,
    platform_name: str | None = None,
    test_directory: Path | None = None,
    validate_executable: bool = True,
) -> TestCommand:
    """Invoke test/test.py with an existing suite manifest and the platform MPI command."""
    root = Path(repository_root).resolve()
    regression_directory = (test_directory or (root / "test")).expanduser().resolve()
    suite_directory = (regression_directory / "suites").resolve()
    suite_path = (suite_directory / suite_name).resolve()
    if suite_path.parent != suite_directory or not suite_path.is_file():
        raise ValueError(f"Unknown regression suite: {suite_name!r}")
    executable_path = Path(executable).expanduser().resolve()
    if validate_executable and not executable_path.is_file():
        raise FileNotFoundError(f"OneFLOW executable not found: {executable_path}")

    platform_value = (platform_name or os.name).lower()
    is_windows = platform_value in {"nt", "windows"}
    mpi_command = "mpiexec -n 1" if is_windows else "mpirun -np 1"
    executable_argument = (
        subprocess.list2cmdline([str(executable_path)])
        if is_windows
        else shlex.quote(str(executable_path))
    )
    return TestCommand(
        f"CFD regression suite: {suite_name}",
        (
            python or sys.executable,
            "test.py",
            mpi_command,
            executable_argument,
            f"suites/{suite_name}",
        ),
        regression_directory,
        task_type=TaskType.CFD_GRID_REGRESSION,
    )
