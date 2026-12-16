"""Run the shared native C++ mesh evidence integration through the GUI workflow.

This entry point is intentionally platform-neutral. Windows, Linux and macOS CI
can invoke the same staging, workflow and evidence assertions; only executable
discovery and native library environment setup belong to each runner.
"""

from __future__ import annotations

import argparse
import json
import subprocess
import sys
from pathlib import Path

from tools.oneflow_gui.mesh_project import create_mesh_project_from_stl
from tools.oneflow_gui.mesh_validation import native_mesh_validation_rows


NATIVE_STL_NAME = "pipe_tee_oecd_nea_vattenfall.stl"
NATIVE_MESH_NAME = "pipe_tee_oecd_nea_vattenfall.msh"
PROJECT_NAME = "pipe-tee-oecd-nea-native-cpp-gui-evidence"
MESH_CASE_ID = "stl_to_gmsh_pipe_tee_oecd_nea_vattenfall"
VALIDATOR_ID = "geometry.circular_t_junction.boolean_union_containment"
REPORT_ARTIFACT = "stl_to_gmsh/results/pipe_tee_oecd_nea_vattenfall.report.json"
REQUIRED_STAGES = ("existing_msh_input", "gmsh_to_cgns", "cgns_to_oneflow", "cfd_smoke")


def validate_shared_report(report_path: Path) -> dict:
    """Assert route identity, preserved native report, validator evidence and stages."""
    report = json.loads(report_path.read_text(encoding="utf-8"))
    assert report.get("exit_code") == 0, report
    assert report.get("geometry_source") == "occ_to_stl", report

    artifacts = [
        item
        for item in report.get("artifacts", {}).get("files", [])
        if item.get("path") == REPORT_ARTIFACT
    ]
    assert len(artifacts) == 1, report.get("artifacts")

    rows = native_mesh_validation_rows(report)
    matches = [
        row
        for row in rows
        if row.get("kind") == "validation"
        and row.get("validator_id") == VALIDATOR_ID
        and row.get("status") == "PASS"
    ]
    assert matches, rows

    stages = report.get("stages", {})
    for stage_name in REQUIRED_STAGES:
        stage = stages.get(stage_name)
        assert stage and stage.get("status") == "PASS", (stage_name, stage)

    return report


def run_integration(
    native_case_root: Path,
    stage_root: Path,
    oneflow_executable: Path,
    gmsh: str,
) -> dict:
    """Stage the real native mesh and run the common Mesh-to-CFD GUI consumer."""
    native_stl = native_case_root / "input" / NATIVE_STL_NAME
    native_mesh = native_case_root / "results" / NATIVE_MESH_NAME
    native_report = native_mesh.with_suffix(".report.json")
    for artifact in (native_stl, native_mesh, native_report):
        if not artifact.is_file() or artifact.stat().st_size == 0:
            raise FileNotFoundError(f"Required native C++ artifact is missing or empty: {artifact}")

    project = create_mesh_project_from_stl(
        Path.cwd(),
        native_stl,
        PROJECT_NAME,
        geometry_source="occ_to_stl",
    )
    project_root = Path(project["directory"])
    project_mesh = project_root / "results" / NATIVE_MESH_NAME
    project_report = project_mesh.with_suffix(".report.json")
    project_mesh.parent.mkdir(parents=True, exist_ok=True)
    project_mesh.write_bytes(native_mesh.read_bytes())
    project_report.write_bytes(native_report.read_bytes())

    command = [
        sys.executable,
        "-m",
        "tools.oneflow_gui.mesh_validation",
        "--oneflow-executable",
        str(oneflow_executable),
        "--gmsh",
        str(gmsh),
        "--mesh-case-id",
        MESH_CASE_ID,
        "--implementation-id",
        "cpp",
        "--mesh-file",
        str(project_mesh),
        "--project-directory",
        str(project_root),
        "--stage-root",
        str(stage_root),
        "--operating-mode",
        "main_left_branch_inlets",
        "--cfd-template-id",
        "laminar_flat_plate",
        "--max-steps",
        "2",
    ]
    print("Running shared native mesh evidence workflow:", " ".join(command), flush=True)
    completed = subprocess.run(command, check=False)
    if completed.returncode != 0:
        raise RuntimeError(
            "OECD/NEA native C++ Mesh-to-CFD GUI evidence workflow failed "
            f"with exit code {completed.returncode}."
        )

    shared_report = stage_root / "mesh-validation-report.json"
    if not shared_report.is_file() or shared_report.stat().st_size == 0:
        raise FileNotFoundError(f"Mesh-to-CFD shared report is missing: {shared_report}")
    report = validate_shared_report(shared_report)
    print(
        "PASS: shared GUI consumer preserved and discovered native C++ validator evidence "
        f"for route {report['geometry_source']}.",
        flush=True,
    )
    return report


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--native-case-root", type=Path, required=True)
    parser.add_argument("--stage-root", type=Path, required=True)
    parser.add_argument("--oneflow-executable", type=Path, required=True)
    parser.add_argument("--gmsh", required=True)
    args = parser.parse_args()
    run_integration(
        args.native_case_root,
        args.stage_root,
        args.oneflow_executable,
        args.gmsh,
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
