"""Contract tests for the OECD/NEA-Vattenfall Generic Planar Cut route."""
from __future__ import annotations

import importlib.util
import json
import math
from pathlib import Path
import unittest

from grid.stl_to_gmsh.converter import _classification_angles, Stl2DError

ROOT = Path(__file__).resolve().parents[4]
RUNNER = (
    ROOT / "grid/stl_to_gmsh/3d/pipe_tee/oecd_nea_vattenfall/"
    "automatic_tetrahedra/generic_planar_cut/run_case.py"
)
SPEC = importlib.util.spec_from_file_location("oecd_generic_planar_cut", RUNNER)
assert SPEC and SPEC.loader
MODULE = importlib.util.module_from_spec(SPEC)
SPEC.loader.exec_module(MODULE)


class OECDGenericPlanarCutTest(unittest.TestCase):
    def test_volume_mesh_remeshes_cut_surface_to_target_density(self):
        contract = MODULE.build_geometry_contract()
        self.assertEqual(MODULE.VOLUME_TOPOLOGY, "classify_reparametrize")
        benchmark = json.loads((ROOT / "grid/stl_to_gmsh/3d/pipe_tee/oecd_nea_vattenfall/automatic_tetrahedra/benchmark.json").read_text(encoding="utf-8"))
        route_contract = benchmark["geometry_sources"]["generic_planar_cut"]
        self.assertEqual(route_contract["surface_topology"], MODULE.VOLUME_TOPOLOGY)
        self.assertIn("same unextended OCC-to-STL source", route_contract["description"])
        self.assertEqual(contract["main_diameter"], 0.14)
        self.assertEqual(contract["branch_diameter"], 0.10)
        self.assertEqual(contract["main_inlet_length"], 1.22)
        self.assertEqual(contract["main_outlet_length"], 1.22)
        self.assertEqual(contract["branch_inlet_length"], 0.693)
        self.assertEqual(contract["containment_tolerance_m"], 1.0e-6)

    def test_native_cpp_generic_planar_cut_entry_uses_shared_native_volume_mesher(self):
        route_directory = (
            ROOT / "grid/stl_to_gmsh/3d/pipe_tee/oecd_nea_vattenfall/"
            "automatic_tetrahedra/generic_planar_cut"
        )
        entry_source = (route_directory / "cpp/run_cpp_case.py").read_text(encoding="utf-8")
        shared_source = (route_directory / "run_cpp_case.py").read_text(encoding="utf-8")
        self.assertIn("SHARED_RUNNER", entry_source)
        self.assertIn('parents[1] / "run_cpp_case.py"', entry_source)
        self.assertIn("sys.dont_write_bytecode = True", shared_source)
        self.assertIn('"mesh-stl-volume"', shared_source)
        self.assertIn('"--region-manifest"', shared_source)
        self.assertIn('"--tjunction-containment-tolerance"', shared_source)
        self.assertIn('"--main-diameter"', shared_source)
        self.assertIn('"--cut-inset-diameter-factor"', shared_source)
        self.assertNotIn("build_cut_planes", shared_source)
        self.assertNotIn("from run_case import", shared_source)
        self.assertNotIn("generate_volume_mesh", shared_source)
        self.assertIn("def build_geometry_contract(geometry: dict)", shared_source)
        self.assertNotIn('"--main-left-point"', shared_source)
        self.assertIn('cut_report.get("cutting_planes")', shared_source)
        self.assertIn('"native_cpp_cut_report"', shared_source)
        self.assertIn("native_cpp_stl_volume_mesher", shared_source)
        self.assertNotIn("generate_volume_mesh(", shared_source)

    def test_classification_angles_match_reparametrization_reference(self):
        surface_degrees, curve_degrees, surface_radians, curve_radians = _classification_angles({})
        self.assertEqual(surface_degrees, 40.0)
        self.assertEqual(curve_degrees, 180.0)
        self.assertAlmostEqual(surface_radians, math.radians(40.0))
        self.assertAlmostEqual(curve_radians, math.pi)
        with self.assertRaises(Stl2DError):
            _classification_angles({"surface_angle_degrees": 0.0})

    def test_source_geometry_uses_unmodified_benchmark_terminal_dimensions(self):
        benchmark = json.loads(
            (
                ROOT / "grid/stl_to_gmsh/3d/pipe_tee/oecd_nea_vattenfall/"
                "automatic_tetrahedra/benchmark.json"
            ).read_text(encoding="utf-8")
        )["geometry"]
        parameters = MODULE.build_source_parameters(0.030)
        self.assertEqual(parameters["main_diameter"], benchmark["main_pipe"]["inner_diameter"])
        self.assertEqual(parameters["branch_diameter"], benchmark["branch_pipe"]["inner_diameter"])
        self.assertEqual(parameters["main_inlet_length"], benchmark["main_pipe"]["inlet_length"])
        self.assertEqual(parameters["main_outlet_length"], benchmark["main_pipe"]["outlet_length"])
        self.assertEqual(parameters["branch_inlet_length"], benchmark["branch_pipe"]["inlet_length"])
        self.assertEqual(parameters["source_surface_mesh_size"], 0.030)
        self.assertEqual(MODULE.DEFAULT_SOURCE_SURFACE_MESH_SIZE, 0.030)
        self.assertEqual(MODULE.DEFAULT_VOLUME_MESH_SIZE, 0.060)

    def test_cut_planes_use_inset_locations_and_preserve_exact_end_face_option(self):
        self.assertEqual(MODULE.CUT_TOLERANCE, 1.0e-7)
        self.assertFalse(hasattr(MODULE, "SOURCE_TERMINAL_EXTENSION"))
        inset_points = {
            "main_left": (-1.150, 0.0, 0.0),
            "main_right": (1.150, 0.0, 0.0),
            "branch": (0.0, 0.0, 0.643),
        }
        exact_points = {
            "main_left": (-1.220, 0.0, 0.0),
            "main_right": (1.220, 0.0, 0.0),
            "branch": (0.0, 0.0, 0.693),
        }
        for mode, mapping in MODULE.OPERATING_MODES.items():
            with self.subTest(mode=mode):
                for factor, expected_points in ((0.5, inset_points), (0.0, exact_points)):
                    planes = MODULE.build_cut_planes(mode, inset_diameter_factor=factor)
                    self.assertEqual({plane["name"] for plane in planes}, set(expected_points))
                    for plane in planes:
                        for actual, expected in zip(plane["point"], expected_points[plane["name"]]):
                            self.assertAlmostEqual(actual, expected, places=14)
                        self.assertEqual(plane["subregion"], mapping[plane["name"]][1])
                        self.assertEqual(plane["parent_region"], mapping[plane["name"]][0])
                        self.assertEqual(len(plane["normal"]), 3)
                        self.assertTrue(all(math.isfinite(value) for value in plane["normal"]))

    def test_source_geo_uses_oecd_lengths_and_coarse_mesh_target(self):
        parameters = MODULE.build_source_parameters(0.030)
        source = MODULE._GENERATOR._geo_text(parameters)
        self.assertIn("Cylinder(1) = {-1.22, 0, 0, 2.44, 0, 0, 0.07};", source)
        self.assertIn("Cylinder(2) = {0, 0, 0, 0, 0, 0.693, 0.05};", source)
        self.assertIn("Mesh.MeshSizeMin = 0.03;", source)
        self.assertIn("Mesh.MeshSizeMax = 0.03;", source)
        self.assertIn("Mesh.MeshSizeFromCurvature = 16;", source)
        self.assertIn("BooleanUnion", source)

    def test_native_cpp_cut_cli_owns_parameter_validation_and_plane_construction(self):
        source = (ROOT / "tools/geometry_cli/OneFLOW_Geometry_CLI.cpp").read_text(encoding="utf-8")
        self.assertIn('option == "--main-diameter"', source)
        self.assertIn('option == "--cut-inset-diameter-factor"', source)
        self.assertIn("leftPoint = {-mainInletLength + mainInset, 0.0, 0.0};", source)
        self.assertIn("rightPoint = {mainOutletLength - mainInset, 0.0, 0.0};", source)
        self.assertIn("branchPoint = {0.0, 0.0, branchInletLength - branchInset};", source)
        self.assertIn("native_tjunction_parameters", source)
        self.assertIn("cut inset collapses or reverses", source)

    def test_native_cpp_route_consumes_native_msh_report_without_python_reader(self):
        route_directory = (
            ROOT / "grid/stl_to_gmsh/3d/pipe_tee/oecd_nea_vattenfall/"
            "automatic_tetrahedra/generic_planar_cut"
        )
        shared_source = (route_directory / "run_cpp_case.py").read_text(encoding="utf-8")
        self.assertIn("def _native_mesh_summary(report: dict)", shared_source)
        self.assertIn("_native_mesh_summary(volume_report)", shared_source)
        self.assertNotIn("_validate_mesh", shared_source)
        self.assertNotIn("inspect_msh4", shared_source)
        self.assertNotIn("grid.stl_to_gmsh.converter", shared_source)
        self.assertIn('"tetrahedral_topology"', shared_source)
        self.assertIn('"physical_groups"', shared_source)
        self.assertIn('"geometry_validation"', shared_source)

    def test_native_cpp_route_uses_native_stl_inspector_not_python_mesh_reader(self):
        route_directory = (
            ROOT / "grid/stl_to_gmsh/3d/pipe_tee/oecd_nea_vattenfall/"
            "automatic_tetrahedra/generic_planar_cut"
        )
        shared_source = (route_directory / "run_cpp_case.py").read_text(encoding="utf-8")
        self.assertIn('"inspect-stl"', shared_source)
        self.assertIn('"is_closed_genus_zero_shell"', shared_source)
        self.assertNotIn("grid.stl_import.reader", shared_source)
        self.assertNotIn("grid.stl_import.validation", shared_source)
        self.assertNotIn("analyze_surface(", shared_source)
        self.assertNotIn("read_stl(", shared_source)

    def test_catalog_registers_python_generic_planar_cut_case(self):
        catalog = json.loads((ROOT / "grid/case_catalog.json").read_text(encoding="utf-8"))
        cases = {item["id"]: item for item in catalog["cases"]}
        case = cases["stl_to_gmsh_pipe_tee_oecd_nea_vattenfall_generic_planar_cut"]
        self.assertEqual(case["geometry_variant"], "oecd_nea_vattenfall")
        self.assertEqual(case["geometry_source"], "generic_planar_cut")
        implementation = case["execution"]["implementations"][0]
        self.assertEqual(implementation["kind"], "python")
        self.assertEqual(implementation["label"], "Python")
        self.assertTrue((ROOT / implementation["script"]).is_file())
        expected = json.loads((ROOT / case["directory"] / "expected.json").read_text(encoding="utf-8"))
        self.assertEqual(expected["artifact"]["mesh_file"], "pipe_tee_oecd_nea_vattenfall.msh")
        self.assertEqual(
            case["required_physical_groups"],
            [
                {"name": "wall", "dimension": 2},
                {"name": "inflow", "dimension": 2},
                {"name": "outflow", "dimension": 2},
                {"name": "fluid_domain", "dimension": 3},
            ],
        )


    def test_case1_debug_route_is_not_registered(self):
        catalog = json.loads((ROOT / "grid/case_catalog.json").read_text(encoding="utf-8"))
        case_ids = {item["id"] for item in catalog["cases"]}
        self.assertNotIn(
            "stl_to_gmsh_pipe_tee_oecd_nea_vattenfall_generic_planar_cut_case1",
            case_ids,
        )
        debug_directory = (
            ROOT / "grid/stl_to_gmsh/3d/pipe_tee/oecd_nea_vattenfall/"
            "automatic_tetrahedra/generic_planar_cut_case1"
        )
        self.assertFalse(debug_directory.exists())


if __name__ == "__main__":
    unittest.main()
