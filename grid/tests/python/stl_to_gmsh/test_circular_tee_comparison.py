"""Tests for the same-scale circular T-junction comparison geometry."""
from __future__ import annotations

import importlib.util
import json
import os
import shutil
import tempfile
import unittest
import sys
from contextlib import contextmanager
sys.dont_write_bytecode = True
from pathlib import Path

ROOT = Path(__file__).resolve().parents[4]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))
GEOMETRY = ROOT / "grid/stl_to_gmsh/3d/pipe_tee/circular_duct/geometry/python"
OCC_PATH = GEOMETRY / "circular_tee_occ.py"
MANUAL_PATH = GEOMETRY / "generate_circular_tee_manual.py"


def load_module(name: str, path: Path):
    spec = importlib.util.spec_from_file_location(name, path)
    assert spec and spec.loader
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


@contextmanager
def _test_output_directory(name: str):
    """Keep expensive Gmsh experiment evidence when CI provides an artifact root."""
    artifact_root = os.environ.get("ONEFLOW_GMSH_DIAGNOSTICS_DIR")
    if artifact_root:
        output = Path(artifact_root) / name
        if output.exists():
            shutil.rmtree(output)
        output.mkdir(parents=True, exist_ok=True)
        yield output
        return
    with tempfile.TemporaryDirectory() as temporary:
        yield Path(temporary)


class CircularTeeComparisonGeometryTest(unittest.TestCase):
    def test_occ_geometry_matches_square_reference_envelope_and_uses_cylinders(self):
        module = load_module("oneflow_circular_tee_occ", OCC_PATH)
        geo = module.geo_text(0.75, "main_left_branch_inlets", preserve_ports=False)
        self.assertIn("Cylinder(1) = {-30, 0, 0, 60, 0, 0, 10};", geo)
        self.assertIn("Cylinder(2) = {0, 0, 0, 0, 0, 40, 8};", geo)
        self.assertIn('Physical Surface("main_left_inflow"', geo)
        self.assertIn('Physical Surface("branch_inflow"', geo)
        self.assertIn('Physical Surface("main_right_outflow"', geo)
        self.assertNotIn("Box(", geo)
        generic_geo = module.geo_text(
            0.25, "main_left_branch_inlets", preserve_ports=True,
            terminal_extension=0.12, mesh_size_from_curvature=False,
        )
        self.assertIn("Cylinder(1) = {-30.12, 0, 0, 60.24, 0, 0, 10};", generic_geo)
        self.assertIn("Cylinder(2) = {0, 0, 0, 0, 0, 40.12, 8};", generic_geo)
        self.assertIn("Mesh.MeshSizeFromCurvature = 0;", generic_geo)
        self.assertIn("Mesh.MeshSizeMin = 0.375;", geo)
        self.assertIn("Mesh.MeshSizeMax = 0.75;", geo)
        self.assertIn("Mesh.MeshSizeMin = 0.125;", generic_geo)
        self.assertIn("Mesh.MeshSizeMax = 0.25;", generic_geo)
        self.assertIn("Mesh.Algorithm = 6;", geo)
        self.assertIn("Mesh.Algorithm3D = 10;", geo)

    def test_manual_surface_uses_same_scale_dimensions_and_is_closed(self):
        module = load_module("oneflow_circular_tee_manual", MANUAL_PATH)
        with tempfile.TemporaryDirectory() as directory:
            result = module.generate_surface(
                Path(directory), 0.06, "main_left_branch_inlets"
            )
            manifest = json.loads(
                result["geometry_manifest"].read_text(encoding="utf-8")
            )
            self.assertEqual(manifest["geometry_variant"], "circular_duct")
            self.assertEqual(
                manifest["parameters"]["main_pipe_diameter"], 1.0
            )
            self.assertEqual(
                manifest["parameters"]["branch_pipe_diameter"], 1.0
            )
            self.assertEqual(manifest["parameters"]["main_length"], 4.0)
            self.assertEqual(
                manifest["parameters"]["branch_extension_above_main"], 2.0
            )
            self.assertEqual(manifest["generator"]["surface_topology"]["euler_characteristic"], 2)
            self.assertEqual(
                manifest["generator"]["kind"],
                "analytic_cylinder_intersection_parametric_triangulation",
            )
            discretization = manifest["generator"]["discretization"]
            self.assertLessEqual(discretization["actual_max_edge_length"], 0.06 * 1.05)
            # The branch-wall patch collapses to a point at the intersection.
            # Its circumferential row count must shrink with physical arc
            # length instead of retaining many nearly coincident vertices.
            self.assertGreater(discretization["minimum_edge_length"], 0.06 * 0.10)
            self.assertEqual(discretization["edge_count_below_10_percent_target"], 0)
            self.assertGreater(discretization["median_edge_length"], 0.0)
            self.assertGreaterEqual(discretization["p95_edge_length"], discretization["median_edge_length"])
            self.assertGreater(discretization["junction_curve_segments_per_half"], 8)
            self.assertGreater(manifest["surface"]["triangle_count"], 1000)
            self.assertTrue(result["region_manifest"].is_file())
            from grid.stl_import.reader import read_stl
            triangles = read_stl(result["stl"])
            coordinates = [point for triangle in triangles for point in triangle]
            self.assertAlmostEqual(min(point[0] for point in coordinates), -2.0, places=6)
            self.assertAlmostEqual(max(point[0] for point in coordinates), 2.0, places=6)
            self.assertAlmostEqual(max(point[2] for point in coordinates), 2.5, places=6)
            self.assertEqual(manifest["parameters"]["source_terminal_extension"], 0.0)


    def test_generic_multi_plane_cut_preserves_three_named_ports_for_all_modes(self):
        from grid.stl_import.reader import read_stl
        from grid.stl_import.surface_cut import cut_closed_surface_by_planes
        from grid.stl_import.surface_regions import write_multi_cut_artifacts
        from grid.stl_to_gmsh.converter import validate_closed_genus_zero_surface
        occ = load_module("oneflow_circular_tee_occ_multi_cut", OCC_PATH)
        plane_module = load_module("oneflow_circular_tee_cut_planes", GEOMETRY / "cut_planes.py")
        OPERATING_MODES = occ.OPERATING_MODES
        build_circular_tee_cut_planes = plane_module.build_circular_tee_cut_planes

        manual = load_module("oneflow_circular_tee_manual_multi_cut", MANUAL_PATH)
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            generated = manual.generate_surface(
                root / "source", 0.08, "main_left_branch_inlets", terminal_extension=0.12
            )
            source_manifest = json.loads(
                generated["geometry_manifest"].read_text(encoding="utf-8")
            )
            self.assertEqual(source_manifest["parameters"]["source_terminal_extension"], 0.12)
            source = read_stl(generated["stl"])
            planes = build_circular_tee_cut_planes()
            self.assertEqual({plane["name"] for plane in planes}, {"main_left", "main_right", "branch"})
            for mode, mapping in OPERATING_MODES.items():
                result = cut_closed_surface_by_planes(source, planes, tolerance=1.0e-8)
                self.assertTrue(result["closed_surface_is_closed"], mode)
                self.assertEqual(set(result["cap_triangles"]), {"main_left", "main_right", "branch"})
                self.assertTrue(all(result["planes"][name]["cap_generated"] for name in result["planes"]))
                topology = validate_closed_genus_zero_surface(result["closed_triangles"], 1.0e-8)
                self.assertEqual(topology["euler_characteristic"], 2)
                self.assertGreater(topology["signed_volume"], 0.0)
                coordinates = [point for triangle in result["closed_triangles"] for point in triangle]
                self.assertAlmostEqual(min(point[0] for point in coordinates), -2.0, delta=1.0e-7)
                self.assertAlmostEqual(max(point[0] for point in coordinates), 2.0, delta=1.0e-7)
                self.assertAlmostEqual(max(point[2] for point in coordinates), 2.5, delta=1.0e-7)
                port_subregions = {
                    mapping[port][1]: result["cap_triangles"][port]
                    for port in ("main_left", "main_right", "branch")
                }
                parents = {
                    mapping[port][1]: mapping[port][0]
                    for port in ("main_left", "main_right", "branch")
                }
                artifacts = write_multi_cut_artifacts(
                    root / mode, result["side_triangles"], port_subregions, parents
                )
                manifest = json.loads(Path(artifacts["region_manifest"]).read_text(encoding="utf-8"))
                self.assertEqual(set(manifest["regions"]), {"wall", "inflow", "outflow"})
                self.assertEqual(set(manifest["subregions"]), set(parents))
                for port, parent in parents.items():
                    self.assertEqual(manifest["subregions"][port]["parent_region"], parent)
                self.assertEqual(
                    len(read_stl(Path(artifacts["closed_surface"]))),
                    len(result["closed_triangles"]),
                )

    def test_occ_native_and_occ_to_stl_routes_generate_valid_volume_meshes(self):
        original_path = sys.path[:]
        try:
            automatic = ROOT / "grid/stl_to_gmsh/3d/pipe_tee/circular_duct/automatic_tetrahedra"
            sys.path[:0] = [str(GEOMETRY), str(automatic)]
            from run_routes import run_route
            gmsh = shutil.which("gmsh")
            if os.environ.get("ONEFLOW_RUN_GMSH_TESTS") != "1" or not gmsh:
                self.skipTest("Circular T-junction OCC routes run in the dedicated geometry CI job")
            routes = ("occ_native", "occ_to_stl")
            with _test_output_directory("circular-tee-occ-routes") as root:
                for route in routes:
                    with self.subTest(route=route):
                        mesh = run_route(
                            route, root / route, gmsh, 0.75,
                            "main_left_branch_inlets",
                        )
                        self.assertTrue(mesh.is_file(), route)
                        report_path = mesh.with_name("circular_tee.route-report.json")
                        report = json.loads(report_path.read_text(encoding="utf-8"))
                        self.assertTrue(report["validated"], route)
                        self.assertEqual(report["route"], route)
                        self.assertEqual(report["geometry_variant"], "circular_duct")
                        self.assertEqual(report["operating_mode"], "main_left_branch_inlets")
                        summary = report["mesh_summary"]
                        self.assertGreater(summary["tetrahedron_elements"], 0, route)
                        self.assertGreater(summary["triangle_elements"], 0, route)
                        actual = {
                            (item["dimension"], item["name"])
                            for item in summary["physical_groups"]
                        }
                        if route == "occ_native":
                            self.assertEqual(
                                actual,
                                {
                                    (2, "wall"), (2, "main_left_inflow"),
                                    (2, "branch_inflow"), (2, "main_right_outflow"),
                                    (3, "fluid_domain"),
                                },
                            )
                            self.assertEqual(
                                report["surface_remeshing"]["region_surface_topology"], "native"
                            )
                            self.assertIsNone(report["surface_file"])
                        else:
                            self.assertEqual(
                                actual,
                                {
                                    (2, "wall"), (2, "inflow"),
                                    (2, "outflow"), (3, "fluid_domain"),
                                },
                            )
                            self.assertEqual(
                                report["surface_remeshing"]["region_surface_topology"],
                                "reparametrize",
                            )
                            exported = report["surface_export"]
                            self.assertTrue(Path(exported["stl"]).is_file())
                            self.assertTrue(Path(exported["geometry_manifest"]).is_file())
                            self.assertTrue(Path(exported["region_manifest"]).is_file())
                            self.assertEqual(
                                report["surface_remeshing"]["region_surface_topology"],
                                "reparametrize",
                            )
        finally:
            sys.path[:] = original_path

    def test_all_four_routes_generate_consistent_coarse_volume_meshes(self):
        import os
        import shutil

        original_path = sys.path[:]
        try:
            automatic = ROOT / "grid/stl_to_gmsh/3d/pipe_tee/circular_duct/automatic_tetrahedra"
            sys.path[:0] = [str(GEOMETRY), str(automatic)]
            from run_routes import ROUTES, run_route
            if os.environ.get("ONEFLOW_RUN_GMSH_TESTS") != "1" or not shutil.which("gmsh"):
                self.skipTest("Circular T-junction Gmsh integration runs in the dedicated geometry CI job")
            with _test_output_directory("circular-tee-four-routes") as root:
                summaries = {}
                for route in ("occ_native", "occ_to_stl"):
                    mesh = run_route(
                        route, root / route, shutil.which("gmsh"), 0.75,
                        "main_left_branch_inlets",
                    )
                    self.assertTrue(mesh.is_file(), route)
                    report = json.loads(
                        mesh.with_name("circular_tee.route-report.json").read_text(encoding="utf-8")
                    )
                    self.assertTrue(report["validated"], route)
                    self.assertEqual(report["route"], route)
                    self.assertEqual(report["geometry_source"], route)
                    if route == "manual_stl":
                        self.assertAlmostEqual(
                            report["surface_remeshing"]["target_mesh_size"], 0.5
                        )
                        self.assertAlmostEqual(
                            report["surface_remeshing"]["effective_volume_mesh_size"], 0.5
                        )
                    if route == "generic_planar_cut":
                        self.assertEqual(report["geometry_input_policy"], "blind_input_no_geometry_metadata")
                    self.assertEqual(report["geometry_variant"], "circular_duct")
                    self.assertEqual(report["operating_mode"], "main_left_branch_inlets")
                    summary = report["mesh_summary"]
                    self.assertGreater(summary["tetrahedron_elements"], 0, route)
                    self.assertGreater(summary["triangle_elements"], 0, route)
                    if route == "occ_native":
                        expected = {
                            (2, "wall"), (2, "main_left_inflow"),
                            (2, "branch_inflow"), (2, "main_right_outflow"),
                            (3, "fluid_domain"),
                        }
                        self.assertEqual(
                            report["surface_remeshing"]["region_surface_topology"], "native"
                        )
                    else:
                        expected = {
                            (2, "wall"), (2, "inflow"), (2, "outflow"),
                            (3, "fluid_domain"),
                        }
                        self.assertEqual(
                            report["surface_remeshing"]["region_surface_topology"], "reparametrize"
                        )
                    actual = {
                        (item["dimension"], item["name"])
                        for item in summary["physical_groups"]
                    }
                    self.assertEqual(actual, expected, route)
                    summaries[route] = summary
                    if route == "generic_planar_cut":
                        cut = report["cut_report"]
                        self.assertFalse(cut["analytic_geometry_metadata_read"])
                        self.assertFalse(cut["source_region_manifest_read"])
                        self.assertEqual(
                            set(cut["cutting_planes"]), {"main_left", "main_right", "branch"}
                        )
                        self.assertTrue(
                            all(item["cap_generated"] for item in cut["cutting_planes"].values())
                        )
                        self.assertEqual(cut["source_shell_terminal_extension"], 0.12)
                        self.assertEqual(cut["source_geometry_method"], "Gmsh OpenCASCADE BooleanUnion")
                        self.assertEqual(cut["source_surface_refinement_levels"], 0)
                        self.assertFalse(cut["source_mesh_size_from_curvature"])
                        self.assertLessEqual(cut["source_surface_mesh_size"], 0.25)
                        self.assertTrue(Path(cut["planes_file"]).is_file())
                        self.assertTrue(Path(cut["input_stl"]).is_file())
                self.assertEqual(set(summaries), {"occ_native", "occ_to_stl"})
        finally:
            sys.path[:] = original_path

    def test_four_circular_comparison_routes_use_coarse_volume_mesh_size(self):
        benchmark = json.loads(
            (ROOT / "grid/stl_to_gmsh/3d/pipe_tee/circular_duct/automatic_tetrahedra/benchmark.json")
            .read_text(encoding="utf-8")
        )
        self.assertEqual(benchmark["meshing"]["initial_volume_mesh_size"], 3.0)
        self.assertEqual(benchmark["meshing"]["minimum_mesh_size"], 1.5)
        self.assertEqual(benchmark["meshing"]["maximum_mesh_size"], 3.0)
        self.assertEqual(benchmark["status"]["generic_planar_cut"], "deferred_new_geometry_contract")
        self.assertEqual(benchmark["meshing"]["generic_planar_cut_source_terminal_extension"], 0)
        self.assertEqual(
            benchmark["meshing"]["generic_planar_cut_plane_locations"],
            {"main_left_x": -30, "main_right_x": 30, "branch_z": 40},
        )
        self.assertEqual(benchmark["geometry"]["main_duct"]["length"], 60)
        self.assertEqual(benchmark["geometry"]["main_duct"]["radius"], 10)
        self.assertEqual(
            benchmark["geometry"]["branch_duct"]["length_from_main_axis"], 40
        )
        self.assertEqual(benchmark["geometry"]["branch_duct"]["radius"], 8)


if __name__ == "__main__":
    unittest.main()
