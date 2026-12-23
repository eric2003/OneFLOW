"""Run the shared native C++ pipeline for a named-region STL volume mesh."""
from __future__ import annotations

import json
import subprocess
from pathlib import Path


def run_native_cpp_stl_volume_mesh(
    executable: Path,
    stl: Path,
    region_manifest: Path,
    mesh: Path,
    gmsh: str,
    mesh_size: float,
    *,
    events_directory: Path,
    implementation_id: str,
    working_directory: Path,
    timeout_seconds: float = 180.0,
) -> tuple[dict, dict]:
    """Generate and validate MSH 4.1, returning the native report and summary."""
    report_path = mesh.with_suffix(".volume-mesh.report.json")
    events_directory = Path(events_directory)
    events_directory.mkdir(parents=True, exist_ok=True)
    events_path = events_directory / "volume_mesh.events.jsonl"
    for stale in (report_path, events_path):
        stale.unlink(missing_ok=True)
    command = [
        str(executable), "mesh-stl-volume",
        "--stl", str(stl), "--region-manifest", str(region_manifest),
        "--msh", str(mesh), "--gmsh", gmsh, "--msh-version", "4.1",
        "--mesh-size-min", format(mesh_size, ".17g"),
        "--mesh-size-max", format(mesh_size, ".17g"),
        "--report", str(report_path), "--events", str(events_path),
        "--implementation-events", str(events_directory / "volume_mesh_generation.events.jsonl"),
        "--implementation-id", implementation_id,
        "--stage-id", "volume_mesh_generation",
        "--working-directory", str(working_directory),
    ]
    subprocess.run(
        command, cwd=working_directory, check=True,
        capture_output=True, text=True, timeout=timeout_seconds,
    )
    report = json.loads(report_path.read_text(encoding="utf-8"))
    if report.get("validated") is not True or report.get("status") != "success":
        raise RuntimeError("Native C++ STL volume pipeline did not validate")
    metrics = report["mesh_metrics"]
    summary = {
        "format_version": metrics.get("format_version"),
        "node_count": metrics.get("node_count", 0),
        "element_count": metrics.get("element_count", 0),
        "tetrahedron_elements": metrics.get("tetra_4_geometry", {}).get("count", 0),
        "physical_group_count": metrics.get("physical_group_count", 0),
        "physical_groups": report.get("physical_groups", []),
        "element_type_counts": metrics.get("element_type_counts", {}),
        "validated": True,
    }
    return report, summary
