#!/usr/bin/env python3
"""Compile and run the C++17 T-junction geometry driver and direct OCC volume meshing."""
from __future__ import annotations

import argparse
import json
import os
import shutil
import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[6]
CASE_DIRECTORY = Path(__file__).resolve().parent
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))
if str(CASE_DIRECTORY) not in sys.path:
    sys.path.insert(0, str(CASE_DIRECTORY))

from run_pipe_tee_case import build_geometry_contract, mesh_occ_volume

SOURCE = ROOT / "grid/stl_to_gmsh/3d/pipe_tee/oecd_nea_vattenfall/geometry/cpp/generate_pipe_tee.cpp"
EXTRACTOR = ROOT / "grid/stl_to_gmsh/3d/pipe_tee/oecd_nea_vattenfall/geometry/python/generate_pipe_tee.py"


def _find_visual_studio_vcvarsall() -> Path | None:
    """Locate the Visual C++ environment setup script without requiring a Developer Prompt."""
    candidates: list[Path] = []
    program_files_x86 = os.environ.get("ProgramFiles(x86)")
    if program_files_x86:
        candidates.append(
            Path(program_files_x86) / "Microsoft Visual Studio" / "Installer" / "vswhere.exe"
        )
    program_files = os.environ.get("ProgramFiles")
    if program_files:
        candidates.append(
            Path(program_files) / "Microsoft Visual Studio" / "Installer" / "vswhere.exe"
        )
    vswhere = next((item for item in candidates if item.is_file()), None)
    if vswhere is None:
        found = shutil.which("vswhere")
        vswhere = Path(found) if found else None

    installations: list[Path] = []
    if vswhere is not None:
        result = subprocess.run(
            [
                str(vswhere), "-latest", "-products", "*",
                "-requires", "Microsoft.VisualStudio.Component.VC.Tools.x86.x64",
                "-property", "installationPath",
            ],
            check=False, capture_output=True, text=True,
        )
        if result.returncode == 0 and result.stdout.strip():
            installations.append(Path(result.stdout.strip().splitlines()[-1]))

    for installation in installations:
        vcvarsall = installation / "VC" / "Auxiliary" / "Build" / "vcvarsall.bat"
        if vcvarsall.is_file():
            return vcvarsall
    return None


def _find_msvc_compiler() -> tuple[str, Path] | None:
    """Return cl.exe and vcvarsall.bat for a normally launched Windows process."""
    vcvarsall = _find_visual_studio_vcvarsall()
    if vcvarsall is None:
        return None
    tools_dir = vcvarsall.parents[2] / "Tools" / "MSVC"
    if not tools_dir.is_dir():
        return None
    versions = sorted(
        (item for item in tools_dir.iterdir() if item.is_dir()),
        key=lambda item: tuple(
            int(part) if part.isdigit() else 0
            for part in item.name.split(".")
        ),
        reverse=True,
    )
    for version in versions:
        compiler = version / "bin" / "Hostx64" / "x64" / "cl.exe"
        if compiler.is_file():
            return str(compiler), vcvarsall
    return None


def discover_compiler() -> str:
    requested = os.environ.get("CXX", "").strip()
    if requested:
        compiler = shutil.which(requested)
        if compiler:
            return compiler
        if os.name == "nt" and Path(requested).name.lower() in {"cl", "cl.exe"}:
            msvc = _find_msvc_compiler()
            if msvc:
                return msvc[0]
        raise RuntimeError(
            f"Configured CXX compiler was not found: {requested}. "
            "Set CXX to an installed compiler or launch from a configured toolchain prompt."
        )
    for name in ("c++", "g++", "clang++"):
        compiler = shutil.which(name)
        if compiler:
            return compiler
    if os.name == "nt":
        msvc = _find_msvc_compiler()
        if msvc:
            return msvc[0]
    raise RuntimeError(
        "No C++17 compiler was found. On Windows, install the Visual Studio "
        "'Desktop development with C++' workload, or set CXX to a compiler path."
    )


def build(build_dir: Path, compiler: str | None = None) -> Path:
    compiler = compiler or discover_compiler()
    build_dir.mkdir(parents=True, exist_ok=True)
    executable = build_dir / ("pipe_tee_generator.exe" if os.name == "nt" else "pipe_tee_generator")
    if Path(compiler).name.lower() in {"cl", "cl.exe"}:
        vcvarsall = _find_visual_studio_vcvarsall() if os.name == "nt" else None
        if os.name == "nt" and vcvarsall is not None:
            # A GUI-launched process normally lacks INCLUDE/LIB/LIBPATH even when
            # Visual Studio Build Tools are installed. Initialize the x64 MSVC
            # environment in the compiler subprocess rather than requiring the
            # user to launch OneFLOW from a Developer Command Prompt.
            compile_command = (
                f'call "{vcvarsall}" x64 >nul && '
                f'"{compiler}" /nologo /std:c++17 /EHsc /O2 '
                f'"{SOURCE}" /Fe:"{executable}"'
            )
            subprocess.run(
                ["cmd.exe", "/d", "/s", "/c", compile_command],
                cwd=build_dir, check=True,
            )
        else:
            command = [
                compiler, "/nologo", "/std:c++17", "/EHsc", "/O2",
                str(SOURCE), f"/Fe:{executable}",
            ]
            subprocess.run(command, cwd=build_dir, check=True)
    else:
        command = [compiler, "-std=c++17", "-O2", str(SOURCE), "-o", str(executable)]
        subprocess.run(command, cwd=build_dir, check=True)
    return executable


def run_case(case_directory: Path, *, gmsh: str, mesh_size: float = 0.05,
             compiler: str | None = None, operating_mode: str = "main_left_branch_inlets",
             meshing_route: str = "direct_occ") -> Path:
    case_directory = case_directory.expanduser().resolve()
    input_dir, results_dir = case_directory / "input", case_directory / "results"
    build_dir = case_directory / ".build"
    input_dir.mkdir(parents=True, exist_ok=True)
    results_dir.mkdir(parents=True, exist_ok=True)
    if operating_mode not in {"main_left_branch_inlets", "main_inlets", "branch_inlet"}:
        raise ValueError(f"Unsupported T-junction operating mode: {operating_mode}")
    if meshing_route not in {"direct_occ", "stl"}:
        raise ValueError(f"Unsupported T-junction meshing route: {meshing_route}")
    executable = build(build_dir, compiler)
    gmsh_executable = shutil.which(gmsh) or gmsh
    benchmark_path = SOURCE.parents[2] / "automatic_tetrahedra" / "benchmark.json"
    benchmark = json.loads(benchmark_path.read_text(encoding="utf-8"))
    geometry = benchmark["geometry"]
    stl = input_dir / "pipe_tee_oecd_nea_vattenfall.stl"
    subprocess.run(
        [str(executable), "--output", str(stl), "--gmsh", gmsh_executable,
         "--python", sys.executable, "--extractor", str(EXTRACTOR),
         "--mesh-size", str(mesh_size),
         "--main-diameter", str(geometry["main_pipe"]["inner_diameter"]),
         "--branch-diameter", str(geometry["branch_pipe"]["inner_diameter"]),
         "--main-inlet-length", str(geometry["main_pipe"]["inlet_length"]),
         "--main-outlet-length", str(geometry["main_pipe"]["outlet_length"]),
         "--branch-inlet-length", str(geometry["branch_pipe"]["inlet_length"]),
         "--operating-mode", operating_mode],
        cwd=ROOT, check=True,
    )
    mesh = results_dir / "pipe_tee_oecd_nea_vattenfall.msh"
    if meshing_route == "stl":
        from grid.stl_to_gmsh.generate_volume_mesh import generate as generate_volume_mesh

        report = generate_volume_mesh(
            stl, mesh, gmsh_executable, mesh_size, mesh_size,
            region_surface_topology="preserve",
            geometry_contract=build_geometry_contract(geometry),
        )
        if report.get("validated") is not True:
            raise RuntimeError(
                "OECD/NEA-Vattenfall native C++ OCC-to-STL volume mesh failed "
                f"analytic containment validation; see {mesh.with_suffix('.report.json')}"
            )
    else:
        mesh_occ_volume(stl.with_suffix(".geo"), mesh, gmsh, geometry, operating_mode)
    return mesh


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--case-directory", type=Path, required=True)
    parser.add_argument("--gmsh", required=True)
    parser.add_argument("--mesh-size", type=float, default=0.05)
    parser.add_argument("--compiler")
    parser.add_argument("--operating-mode", choices=("main_left_branch_inlets", "main_inlets", "branch_inlet"), default="main_left_branch_inlets")
    parser.add_argument("--meshing-route", choices=("direct_occ", "stl"), default="direct_occ")
    args = parser.parse_args()
    try:
        mesh = run_case(
            args.case_directory, gmsh=args.gmsh, mesh_size=args.mesh_size,
            compiler=args.compiler, operating_mode=args.operating_mode,
            meshing_route=args.meshing_route,
        )
    except (OSError, RuntimeError, ValueError, subprocess.CalledProcessError) as error:
        parser.exit(2, f"Native C++ T-junction Case failed: {error}\n")
    print(f"PASS: native C++ T-junction Case generated {mesh}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
