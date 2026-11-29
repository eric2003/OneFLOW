#!/usr/bin/env python3
"""Isolated full-route cross-over experiment for the two circular T-tee generators.

This experiment intentionally does not modify or register production Cases.
It reuses the existing route implementations as read-only method references,
while adapting their OCC geometry inputs to the selected target geometry.
"""
from __future__ import annotations

import argparse
import hashlib
import importlib.util
import json
import shutil
import subprocess
import sys
import traceback
from pathlib import Path

ROOT = Path(__file__).resolve().parents[6]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))
TEE_ROOT = ROOT / "grid/stl_to_gmsh/3d/pipe_tee"
CIRCULAR_PY = TEE_ROOT / "circular_duct/geometry/python"
OECD_PY = TEE_ROOT / "oecd_nea_vattenfall/geometry/python"
CIRCULAR_BENCHMARK = TEE_ROOT / "circular_duct/automatic_tetrahedra/benchmark.json"
OECD_BENCHMARK = TEE_ROOT / "oecd_nea_vattenfall/automatic_tetrahedra/benchmark.json"
MODE = "main_left_branch_inlets"


def _load_module(name: str, path: Path):
    spec = importlib.util.spec_from_file_location(name, path)
    if spec is None or spec.loader is None:
        raise ImportError(f"Cannot load experiment method module: {path}")
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def _geometry(geometry_id: str) -> dict:
    source = CIRCULAR_BENCHMARK if geometry_id == "circular_duct" else OECD_BENCHMARK
    data = json.loads(source.read_text(encoding="utf-8"))
    if geometry_id == "circular_duct":
        g = data["geometry"]
        main_d = float(g["main_duct"]["diameter"])
        branch_d = float(g["branch_duct"]["diameter"])
        return {
            "id": geometry_id, "main_diameter": main_d, "branch_diameter": branch_d,
            "main_left": abs(float(g["main_duct"]["x_min"])),
            "main_right": float(g["main_duct"]["x_max"]),
            "branch_end": float(g["branch_duct"]["z_max"]),
            "mesh_size": 0.35 * main_d,
        }
    g = data["geometry"]
    return {
        "id": geometry_id,
        "main_diameter": float(g["main_pipe"]["inner_diameter"]),
        "branch_diameter": float(g["branch_pipe"]["inner_diameter"]),
        "main_left": float(g["main_pipe"]["inlet_length"]),
        "main_right": float(g["main_pipe"]["outlet_length"]),
        "branch_end": float(g["branch_pipe"]["inlet_length"]),
        "mesh_size": 0.35 * float(g["main_pipe"]["inner_diameter"]),
    }


def _surface_mesh_size(geometry: dict, strategy: str) -> float:
    """Apply the selected method's own surface-resolution rule."""
    if strategy == "circular":
        return min(geometry["mesh_size"], 0.25)
    return geometry["mesh_size"]


def _geo_text(geometry: dict, strategy: str) -> str:
    """Create the target geometry using the selected route's OCC meshing conventions."""
    ml, mr = geometry["main_left"], geometry["main_right"]
    rm, rb = geometry["main_diameter"] / 2.0, geometry["branch_diameter"] / 2.0
    lb, h = geometry["branch_end"], _surface_mesh_size(geometry, strategy)
    if strategy == "circular":
        # The original absolute 1e-7 m OCC selector tolerance is not scale-safe
        # when this route is transferred to the much smaller OECD geometry.
        # Adapt only the selector slab; retain Circular STL refinement/orientation.
        eps = max(1.0e-7, h * 1.0e-3)
        groups = """
Physical Surface("main_left", 2) = {left[]};
Physical Surface("main_right", 3) = {right[]};
Physical Surface("branch", 4) = {branch[]};
"""
    else:
        eps = max(1.0e-5, h * 1.0e-3)
        groups = """
Physical Surface("main_inflow", 2) = {left[]};
Physical Surface("outflow", 3) = {right[]};
Physical Surface("branch_inflow", 4) = {branch[]};
"""
    return f'''SetFactory("OpenCASCADE");
Geometry.OCCBooleanPreserveNumbering = 0;
Mesh.MshFileVersion = 2.2;
Mesh.MeshSizeMin = {h:.12g};
Mesh.MeshSizeMax = {h:.12g};
Mesh.MeshSizeFromCurvature = 16;
Mesh.MeshSizeExtendFromBoundary = 1;
Cylinder(1) = {{{-ml:.12g}, 0, 0, {ml + mr:.12g}, 0, 0, {rm:.12g}}};
Cylinder(2) = {{0, 0, 0, 0, 0, {lb:.12g}, {rb:.12g}}};
fluid[] = BooleanUnion{{ Volume{{1}}; Delete; }}{{ Volume{{2}}; Delete; }};
surfaces[] = Boundary{{ Volume{{fluid[]}}; }};
left[] = Surface In BoundingBox{{ {-ml-eps:.12g}, {-rm-eps:.12g}, {-rm-eps:.12g}, {-ml+eps:.12g}, {rm+eps:.12g}, {rm+eps:.12g} }};
right[] = Surface In BoundingBox{{ {mr-eps:.12g}, {-rm-eps:.12g}, {-rm-eps:.12g}, {mr+eps:.12g}, {rm+eps:.12g}, {rm+eps:.12g} }};
branch[] = Surface In BoundingBox{{ {-rb-eps:.12g}, {-rb-eps:.12g}, {lb-eps:.12g}, {rb+eps:.12g}, {rb+eps:.12g}, {lb+eps:.12g} }};
wall[] = surfaces[];
wall[] -= left[];
wall[] -= right[];
wall[] -= branch[];
Physical Surface("wall", 1) = {{wall[]}};
{groups}
Physical Volume("fluid_domain", 1) = {{fluid[]}};
'''


def _sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def run_one(geometry_id: str, strategy: str, output_root: Path, gmsh: str) -> dict:
    geometry = _geometry(geometry_id)
    case_dir = output_root / geometry_id / f"{strategy}_method"
    input_dir, result_dir = case_dir / "input", case_dir / "results"
    input_dir.mkdir(parents=True, exist_ok=True)
    result_dir.mkdir(parents=True, exist_ok=True)
    geo = input_dir / "cross_over_surface.geo"
    surface_msh = input_dir / "cross_over_surface.msh"
    stl = input_dir / "cross_over_surface.stl"
    volume_msh = result_dir / "cross_over_volume.msh"
    geo.write_text(_geo_text(geometry, strategy), encoding="ascii")
    executable = shutil.which(gmsh) or gmsh
    subprocess.run(
        [executable, str(geo), "-2", "-format", "msh2", "-o", str(surface_msh)],
        check=True, cwd=input_dir, capture_output=True, text=True,
    )

    if strategy == "circular":
        method = _load_module("cross_over_circular_method", CIRCULAR_PY / "circular_tee_occ.py")
        method.export_surface(surface_msh, stl, MODE)
    else:
        method = _load_module("cross_over_oecd_method", OECD_PY / "generate_pipe_tee.py")
        method.export_surface(
            surface_msh, stl, mesh_size=_surface_mesh_size(geometry, strategy),
            geometry_parameters={
                "main_diameter": geometry["main_diameter"],
                "branch_diameter": geometry["branch_diameter"],
                "main_inlet_length": geometry["main_left"],
                "main_outlet_length": geometry["main_right"],
                "branch_inlet_length": geometry["branch_end"],
                "mesh_size": _surface_mesh_size(geometry, strategy),
            },
            operating_mode=MODE,
        )

    # The imported exporters write their original Case identity into sidecars.
    # Replace only the experiment sidecar so provenance describes this matrix cell.
    experiment_manifest = {
        "schema": "oneflow.pipe-tee-cross-over-experiment",
        "version": 1,
        "geometry_id": geometry_id,
        "generation_method": strategy,
        "operating_mode": MODE,
        "geometry_parameters_m": geometry,
        "surface_mesh_size_m": _surface_mesh_size(geometry, strategy),
        "volume_mesh_size_m": geometry["mesh_size"],
        "surface_msh_sha256": _sha(surface_msh),
        "stl_sha256": _sha(stl),
        "region_manifest": "region_manifest.json",
        "method_source": (
            "circular_duct/geometry/python/circular_tee_occ.py"
            if strategy == "circular"
            else "oecd_nea_vattenfall/geometry/python/generate_pipe_tee.py"
        ),
        "experimental_only": True,
    }
    stl.with_suffix(".cross-over.json").write_text(
        json.dumps(experiment_manifest, indent=2, sort_keys=True) + "\n", encoding="utf-8"
    )

    from grid.stl_to_gmsh.generate_volume_mesh import generate as generate_volume_mesh
    report = generate_volume_mesh(stl, volume_msh, executable,
                                  geometry["mesh_size"], geometry["mesh_size"])
    result = {
        **experiment_manifest,
        "status": "PROCESS_PASS" if report.get("validated") else "PROCESS_FAIL",
        "volume_mesh": str(volume_msh),
        "volume_report": str(volume_msh.with_suffix(".report.json")),
        "volume_mesh_summary": report.get("mesh_summary"),
        "geometry_validation": report.get("geometry_validation"),
    }
    (result_dir / "cross-over-result.json").write_text(
        json.dumps(result, indent=2, sort_keys=True) + "\n", encoding="utf-8"
    )
    return result


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output-root", type=Path, required=True,
                        help="Dedicated experiment output directory outside the source tree.")
    parser.add_argument("--gmsh", default="gmsh")
    parser.add_argument("--geometry", choices=("circular_duct", "oecd_nea_vattenfall", "all"), default="all")
    parser.add_argument("--strategy", choices=("circular", "oecd", "all"), default="all")
    args = parser.parse_args()
    output_root = args.output_root.expanduser().resolve()
    if output_root == ROOT or ROOT in output_root.parents:
        parser.error("--output-root must be outside the OneFLOW source tree.")
    geometries = ("circular_duct", "oecd_nea_vattenfall") if args.geometry == "all" else (args.geometry,)
    strategies = ("circular", "oecd") if args.strategy == "all" else (args.strategy,)
    results = []
    for geometry_id in geometries:
        for strategy in strategies:
            print(f"=== Cross-over: geometry={geometry_id}, method={strategy} ===", flush=True)
            try:
                results.append(run_one(geometry_id, strategy, output_root, args.gmsh))
            except Exception as error:
                traceback.print_exc()
                results.append({
                    "geometry_id": geometry_id,
                    "generation_method": strategy,
                    "status": "PROCESS_FAIL",
                    "error_type": type(error).__name__,
                    "error": str(error),
                    "experimental_only": True,
                })
    summary = {"schema": "oneflow.pipe-tee-cross-over-matrix", "version": 1,
               "experimental_only": True, "results": results}
    output_root.mkdir(parents=True, exist_ok=True)
    (output_root / "cross-over-matrix.json").write_text(
        json.dumps(summary, indent=2, sort_keys=True) + "\n", encoding="utf-8"
    )
    return 0 if all(item.get("status") == "PROCESS_PASS" for item in results) else 1


if __name__ == "__main__":
    raise SystemExit(main())
