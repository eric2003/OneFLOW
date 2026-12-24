#!/usr/bin/env python3
"""Run the registered blind-input oblique-inlet cylinder cutting case."""
from __future__ import annotations
import argparse
import json
import os
import sys
from pathlib import Path

def _repository_root() -> Path:
    """Resolve the checkout by its identity markers, not this file's depth."""
    configured = os.environ.get("ONEFLOW_REPOSITORY_ROOT", "").strip()
    if configured:
        candidate = Path(configured).expanduser().resolve()
        if not (
            (candidate / "oneflow_python_runtime.py").is_file()
            and (candidate / "grid").is_dir()
            and (candidate / "tools").is_dir()
        ):
            raise RuntimeError(
                "ONEFLOW_REPOSITORY_ROOT does not identify a OneFLOW checkout: "
                + str(candidate)
            )
        return candidate

    for candidate in Path(__file__).resolve().parents:
        if (
            (candidate / "oneflow_python_runtime.py").is_file()
            and (candidate / "grid").is_dir()
            and (candidate / "tools").is_dir()
        ):
            return candidate
    raise RuntimeError(
        "Could not locate the OneFLOW repository root from this script. "
        "Set ONEFLOW_REPOSITORY_ROOT to the checkout directory."
    )


ROOT = _repository_root()
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))
_previous_dont_write_bytecode = sys.dont_write_bytecode
sys.dont_write_bytecode = True
try:
    from oneflow_python_runtime import configure_python_runtime
    configure_python_runtime()
finally:
    sys.dont_write_bytecode = _previous_dont_write_bytecode
from tools.oneflow_gui.path_utils import is_path_within
from grid.stl_import.cut_surface_cli import main as cut_surface_main
from grid.stl_to_gmsh.generate_volume_mesh import discover_gmsh, generate
from tools.oneflow_gui.user_data_paths import UserDataPaths

DEFAULT_CASE = Path(__file__).resolve().parent
DEFAULT_OUTPUT = UserDataPaths.discover().mesh_generation / "cylinder_oblique_cut"


def run_case(case_directory: Path, output_directory: Path, gmsh: str) -> dict:
    case, output = case_directory.expanduser().resolve(), output_directory.expanduser().resolve()
    if is_path_within(output, ROOT):
        raise ValueError(f"Generated files must stay outside the source repository: {output}")
    # Prefer assets staged inside the selected implementation workspace.
    # The parent-level location remains a source-tree compatibility fallback.
    config_candidates = (
        case / "script/cutting.json",
        case.parent / "script/cutting.json",
        DEFAULT_CASE.parent / "script/cutting.json",
    )
    config_path = next((path for path in config_candidates if path.is_file()), config_candidates[0])
    source = case / "input/model.stl"
    # The native and Python implementations share one blind STL fixture at
    # the workflow level. A GUI workspace may stage only the selected
    # implementation directory, so resolve the shared source from the
    # repository case when it is not present in the staged Python workspace.
    if not source.is_file():
        repository_source = (
            DEFAULT_CASE.parent / "cpp" / "input" / "model.stl"
        ).resolve()
        if repository_source.is_file():
            source = repository_source
    missing = [
        str(path) for path in (config_path, source) if not path.is_file()
    ]
    if missing:
        raise FileNotFoundError(
            "Incomplete oblique-cut case; missing required assets: "
            + ", ".join(missing)
        )
    config = json.loads(config_path.read_text(encoding="utf-8"))
    planes = config["cutting_planes"]
    inlet, outlet = planes["inlet"], planes["outlet"]
    cut_surface_main([
        "--input", str(source), "--output-directory", str(output),
        "--inlet-point", *(str(v) for v in inlet["point"]),
        "--inlet-normal", *(str(v) for v in inlet["normal"]),
        "--outlet-point", *(str(v) for v in outlet["point"]),
        "--outlet-normal", *(str(v) for v in outlet["normal"]),
        "--inlet-keep", "positive" if inlet.get("keep_positive", True) else "negative",
        "--outlet-keep", "positive" if outlet.get("keep_positive", False) else "negative",
        "--tolerance", str(config.get("tolerance", 1.0e-8)),
    ])
    mesh_config = config["volume_mesh"]
    report = generate(
        output / "closed_surface.stl",
        output / "results/cylinder_oblique_cut.msh",
        gmsh,
        mesh_size_min=float(mesh_config["mesh_size_min"]),
        mesh_size_max=float(mesh_config["mesh_size_max"]),
    )
    expected = {(g["dimension"], g["name"]) for g in mesh_config["expected_physical_groups"]}
    actual = {(g["dimension"], g["name"]) for g in report["mesh_summary"]["physical_groups"]}
    if actual != expected:
        raise RuntimeError(f"Physical Groups {sorted(actual)} do not match {sorted(expected)}")
    return report


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--case-directory", type=Path, default=DEFAULT_CASE)
    parser.add_argument("--output-directory", type=Path, default=DEFAULT_OUTPUT)
    parser.add_argument("--gmsh", default=discover_gmsh())
    args = parser.parse_args()
    if not args.gmsh:
        parser.error("Gmsh was not found; install it or pass --gmsh")
    try:
        report = run_case(args.case_directory, args.output_directory, args.gmsh)
    except (OSError, ValueError, KeyError, RuntimeError) as error:
        parser.exit(2, f"Oblique cylinder cutting failed: {error}\n")
    print(f"PASS: oblique cylinder cut and tetrahedral volume mesh generated: {report['mesh']}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
