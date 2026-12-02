"""Gmsh-driven remeshing of sparse planar STL surfaces.

The input STL is treated as discrete geometry. Gmsh classifies its facets,
creates parametrizable discrete surfaces, and generates a new 2-D mesh.
No application-side triangle subdivision is performed.
"""
from __future__ import annotations

import argparse
import json
import math
import shutil
import subprocess
from pathlib import Path


def write_two_triangle_rectangle(path: Path, width: float = 10.0, height: float = 4.0) -> None:
    """Write a minimal ASCII STL rectangle consisting of exactly two facets."""
    if not (math.isfinite(width) and math.isfinite(height) and width > 0 and height > 0):
        raise ValueError("Rectangle width and height must be finite and positive.")
    a, b, c, d = (0.0, 0.0, 0.0), (width, 0.0, 0.0), (width, height, 0.0), (0.0, height, 0.0)
    triangles = ((a, b, c), (a, c, d))
    lines = ["solid sparse_rectangle"]
    for tri in triangles:
        lines += ["  facet normal 0 0 1", "    outer loop"]
        lines += [f"      vertex {p[0]:.17g} {p[1]:.17g} {p[2]:.17g}" for p in tri]
        lines += ["    endloop", "  endfacet"]
    lines.append("endsolid sparse_rectangle")
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text("\n".join(lines) + "\n", encoding="ascii")



CASE_CHOICES = (
    ("two_triangle_rectangle", "Two-triangle rectangle", "10 x 4 rectangle with two facets."),
    ("radial_fan_rectangle", "Radial fan / non-uniform boundary", "Centre fan with uneven boundary spacing."),
    ("jittered_rectangle", "Jittered non-uniform rectangle", "Irregular interior nodes, fixed rectangular boundary."),
    ("skewed_rectangle", "Highly skewed / stretched triangles", "Strongly graded rows and columns."),
)


def _write_triangles(path: Path, triangles) -> None:
    lines = ["solid remesh_fixture"]
    for triangle in triangles:
        lines.extend(["  facet normal 0 0 1", "    outer loop"])
        lines.extend(f"      vertex {p[0]:.17g} {p[1]:.17g} {p[2]:.17g}" for p in triangle)
        lines.extend(["    endloop", "  endfacet"])
    lines.append("endsolid remesh_fixture")
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text("\\n".join(lines) + "\\n", encoding="ascii")


def write_radial_fan_rectangle(path: Path, width: float = 10.0, height: float = 4.0) -> None:
    if not (math.isfinite(width) and math.isfinite(height) and width > 0 and height > 0):
        raise ValueError("Rectangle dimensions must be finite and positive.")
    fractions = [0.0, 0.015, 0.035, 0.08, 0.16, 0.31, 0.52, 0.78, 1.0]
    boundary = []
    boundary.extend((width * t, 0.0, 0.0) for t in fractions[:-1])
    boundary.extend((width, height * t, 0.0) for t in fractions[:-1])
    boundary.extend((width * (1.0 - t), height, 0.0) for t in fractions[:-1])
    boundary.extend((0.0, height * (1.0 - t), 0.0) for t in fractions[:-1])
    center = (width * 0.47, height * 0.53, 0.0)
    _write_triangles(path, [(center, boundary[i], boundary[(i + 1) % len(boundary)])
                            for i in range(len(boundary))])


def write_jittered_rectangle(path: Path, width: float = 10.0, height: float = 4.0) -> None:
    import random
    rng = random.Random(20261202)
    nx, ny = 12, 6
    points = {}
    for j in range(ny + 1):
        for i in range(nx + 1):
            x, y = width * i / nx, height * j / ny
            if 0 < i < nx and 0 < j < ny:
                x += rng.uniform(-0.28, 0.28) * width / nx
                y += rng.uniform(-0.28, 0.28) * height / ny
            points[(i, j)] = (x, y, 0.0)
    triangles = []
    for j in range(ny):
        for i in range(nx):
            a, b = points[(i, j)], points[(i + 1, j)]
            c, d = points[(i + 1, j + 1)], points[(i, j + 1)]
            triangles.extend(((a, b, d), (b, c, d)) if (i + j) % 2 else ((a, b, c), (a, c, d)))
    _write_triangles(path, triangles)


def write_skewed_rectangle(path: Path, width: float = 10.0, height: float = 4.0) -> None:
    xs = [0.0, 0.012, 0.025, 0.05, 0.10, 0.20, 0.38, 0.60, 0.78, 0.90, 0.97, 1.0]
    ys = [0.0, 0.015, 0.04, 0.10, 0.24, 0.50, 0.76, 0.90, 0.96, 1.0]
    points = {(i, j): (width * x, height * y, 0.0)
              for j, y in enumerate(ys) for i, x in enumerate(xs)}
    triangles = []
    for j in range(len(ys) - 1):
        for i in range(len(xs) - 1):
            a, b = points[(i, j)], points[(i + 1, j)]
            c, d = points[(i + 1, j + 1)], points[(i, j + 1)]
            triangles.extend(((a, b, c), (a, c, d)))
    _write_triangles(path, triangles)


CASE_WRITERS = {
    "two_triangle_rectangle": write_two_triangle_rectangle,
    "radial_fan_rectangle": write_radial_fan_rectangle,
    "jittered_rectangle": write_jittered_rectangle,
    "skewed_rectangle": write_skewed_rectangle,
}

def write_geo(input_stl: Path, output_msh: Path, geo_path: Path, mesh_size: float,
              min_size: float | None = None, max_size: float | None = None) -> None:
    if not math.isfinite(mesh_size) or mesh_size <= 0:
        raise ValueError("Mesh size must be a finite positive number.")
    lo = mesh_size if min_size is None else min_size
    hi = mesh_size if max_size is None else max_size
    if not (math.isfinite(lo) and math.isfinite(hi) and 0 < lo <= hi):
        raise ValueError("Mesh size bounds must satisfy 0 < min <= max.")
    def quote(p: Path) -> str:
        return p.resolve().as_posix().replace('"', '\\"')
    geo = f'''// Generated by OneFLOW sparse STL surface remeshing.
Merge "{quote(input_stl)}";
Mesh.MeshSizeMin = {lo:.17g};
Mesh.MeshSizeMax = {hi:.17g};
Mesh.MeshSizeFromPoints = 1;
Mesh.MeshSizeFromCurvature = 0;
Mesh.MeshSizeExtendFromBoundary = 1;
Mesh.Algorithm = 6;
ClassifySurfaces{{Pi/4, 1, 1, Pi}};
CreateGeometry;
Mesh 2;
Save "{quote(output_msh)}";
'''
    geo_path.parent.mkdir(parents=True, exist_ok=True)
    geo_path.write_text(geo, encoding="utf-8")


def run(input_stl: Path, output_dir: Path, gmsh: str, mesh_size: float,
        min_size: float | None = None, max_size: float | None = None) -> dict:
    executable = shutil.which(gmsh) if not Path(gmsh).is_file() else str(Path(gmsh))
    if not executable:
        raise FileNotFoundError(f"Gmsh executable not found: {gmsh}")
    if not input_stl.is_file():
        raise FileNotFoundError(f"Input STL does not exist: {input_stl}")
    output_dir.mkdir(parents=True, exist_ok=True)
    stem = input_stl.stem + "_remeshed"
    geo_path = output_dir / f"{stem}.geo"
    msh_path = output_dir / f"{stem}.msh"
    stl_path = output_dir / f"{stem}.stl"
    log_path = output_dir / f"{stem}.log"
    write_geo(input_stl, msh_path, geo_path, mesh_size, min_size, max_size)
    command = [executable, str(geo_path), "-2", "-format", "stl", "-o", str(stl_path)]
    completed = subprocess.run(command, cwd=output_dir, capture_output=True, text=True, timeout=300)
    log = (completed.stdout or "") + (completed.stderr or "")
    log_path.write_text(log, encoding="utf-8")
    if completed.returncode != 0 or not msh_path.is_file() or not stl_path.is_file():
        raise RuntimeError(
            f"Gmsh remeshing failed (exit {completed.returncode}). See {log_path}.\n{log[-4000:]}"
        )
    report = {
        "status": "PASS", "input_stl": str(input_stl.resolve()),
        "output_stl": str(stl_path.resolve()), "output_msh": str(msh_path.resolve()),
        "geo": str(geo_path.resolve()), "log": str(log_path.resolve()),
        "mesh_size": mesh_size, "min_size": min_size or mesh_size,
        "max_size": max_size or mesh_size, "command": command,
        "method": "Gmsh ClassifySurfaces + CreateGeometry + Mesh 2",
        "application_side_triangle_subdivision": False,
    }
    (output_dir / f"{stem}.report.json").write_text(
        json.dumps(report, indent=2), encoding="utf-8"
    )
    return report


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input", type=Path)
    parser.add_argument("--output-dir", type=Path, required=True)
    parser.add_argument("--gmsh", default="gmsh")
    parser.add_argument("--mesh-size", type=float, default=0.5)
    parser.add_argument("--min-size", type=float)
    parser.add_argument("--max-size", type=float)
    parser.add_argument("--create-demo", action="store_true",
                        help="Create a 10 x 4 rectangle STL containing exactly two triangles.")
    parser.add_argument("--case", choices=tuple(CASE_WRITERS),
                        help="Create and remesh one built-in irregular-surface test case.")
    args = parser.parse_args()
    source = args.input
    if args.case:
        source = args.output_dir / "input.stl"
        CASE_WRITERS[args.case](source)
    elif args.create_demo:
        source = args.output_dir / "sparse_rectangle_two_triangles.stl"
        write_two_triangle_rectangle(source)
    if source is None:
        parser.error("Provide --input, --case, or --create-demo.")
    try:
        print(json.dumps(run(source, args.output_dir, args.gmsh, args.mesh_size,
                             args.min_size, args.max_size), indent=2))
    except (OSError, ValueError, RuntimeError, subprocess.TimeoutExpired) as error:
        parser.exit(1, f"ERROR: {error}\\n")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
