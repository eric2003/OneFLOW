"""Shared volume-mesh execution for straight-duct geometry routes."""

from __future__ import annotations

from pathlib import Path

from grid.stl_to_gmsh.generate_volume_mesh import generate as mesh_stl
from grid.stl_to_gmsh.mesh_validation import validate_msh4_mesh
from grid.stl_to_gmsh.native_cpp_stl_volume_mesh import run_native_cpp_stl_volume_mesh
from tools.verification.implementation_events import ImplementationStageEvent


REQUIRED_GROUPS = {
    (2, "wall"), (2, "inflow"), (2, "outflow"), (3, "fluid_domain"),
}


def generate_and_validate_volume_mesh(
    *,
    source_stl: Path,
    mesh_file: Path,
    gmsh_executable: str,
    mesh_size: float,
    gmsh_algorithm_3d: int,
    region_surface_topology: str,
    events_directory: Path,
    implementation_id: str,
    case_directory: Path,
    input_directory: Path,
    geometry_executable: Path | None,
    generate_volume_mesh: bool,
    native_cpp_volume_mesh: bool,
    native_cpp_wall_patch_count: int,
) -> tuple[dict, dict]:
    """Run the selected volume-meshing backend and validate its MSH4 result.

    Geometry construction, STL export/orientation, and report identity remain
    owned by each duct. This function centralizes only their identical
    volume-mesh, event, physical-group validation, and wall-patch accounting.
    """
    wall_patch_report = None
    if generate_volume_mesh and native_cpp_volume_mesh:
        _, summary = run_native_cpp_stl_volume_mesh(
            geometry_executable, source_stl,
            input_directory / "region_manifest.json", mesh_file,
            gmsh_executable, mesh_size, events_directory=events_directory,
            implementation_id=implementation_id, working_directory=case_directory,
        )
        wall_patch_report = {
            "patch_count": native_cpp_wall_patch_count,
            "strategy": "native_cpp_classify_reparametrize",
            "feature_angle_degrees": 40.0,
        }
    elif generate_volume_mesh:
        with ImplementationStageEvent(
            events_directory / "volume_mesh_generation.events.jsonl",
            "volume_mesh_generation", language="python",
            implementation_id=implementation_id,
            module="grid.stl_to_gmsh.generate_volume_mesh",
        ):
            report = mesh_stl(
                source_stl, mesh_file, gmsh_executable, mesh_size, mesh_size,
                gmsh_num_threads=1, gmsh_algorithm_3d=gmsh_algorithm_3d,
                gmsh_random_factor_3d=0.0, gmsh_random_seed=1,
                gmsh_timeout_seconds=120.0,
                region_surface_topology=region_surface_topology,
            )
        if report.get("validated") is not True:
            raise RuntimeError("Region-aware STL mesher did not validate")
        generated_wall_patches = report["geometry_validation"].get(
            "region_subregion_counts", {}
        ).get("wall", 0)
        wall_patch_report = {
            "patch_count": max(1, generated_wall_patches),
            "strategy": "automatic_feature_angle",
            "feature_angle_degrees": 40.0,
        }

    if generate_volume_mesh and not native_cpp_volume_mesh:
        with ImplementationStageEvent(
            events_directory / "mesh_validation.events.jsonl",
            "mesh_validation", language="python",
            implementation_id=implementation_id,
            module="grid.stl_to_gmsh.mesh_validation",
        ):
            summary = validate_msh4_mesh(mesh_file, REQUIRED_GROUPS)
    return summary, wall_patch_report
