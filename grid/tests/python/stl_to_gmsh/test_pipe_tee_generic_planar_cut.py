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
        self.assertEqual(parameters["mesh_size"], 0.030)
        self.assertEqual(MODULE.DEFAULT_SOURCE_MESH_SIZE, 0.030)
        self.assertEqual(MODULE.DEFAULT_MESH_SIZE, 0.060)

    def test_cut_planes_match_exact_oecd_port_end_planes_for_all_modes(self):
        self.assertEqual(MODULE.CUT_TOLERANCE, 1.0e-7)
        self.assertFalse(hasattr(MODULE, "SOURCE_TERMINAL_EXTENSION"))
        expected_points = {
            "main_left": (-1.220, 0.0, 0.0),
            "main_right": (1.220, 0.0, 0.0),
            "branch": (0.0, 0.0, 0.693),
        }
        for mode, mapping in MODULE.OPERATING_MODES.items():
            with self.subTest(mode=mode):
                planes = MODULE.build_cut_planes(mode)
                self.assertEqual({plane["name"] for plane in planes}, set(expected_points))
                for plane in planes:
                    self.assertEqual(tuple(plane["point"]), expected_points[plane["name"]])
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


    def test_case1_uses_exact_source_stl_terminal_coordinates_only(self):
        source_coordinates = {
            "main_left": -1.2200000286102295,
            "main_right": 1.2200000286102295,
            "branch": 0.6930000185966492,
        }
        planes = MODULE.build_cut_planes(
            "main_left_branch_inlets",
            terminal_coordinates=source_coordinates,
        )
        expected = {
            "main_left": source_coordinates["main_left"],
            "main_right": source_coordinates["main_right"],
            "branch": source_coordinates["branch"],
        }
        for plane in planes:
            self.assertEqual(plane["point"][
                {"main_left": 0, "main_right": 0, "branch": 2}[plane["name"]]
            ], expected[plane["name"]])
        nominal = MODULE.build_cut_planes("main_left_branch_inlets")
        for actual, baseline in zip(planes, nominal):
            self.assertEqual(actual["name"], baseline["name"])
            self.assertEqual(actual["normal"], baseline["normal"])
            self.assertEqual(actual["keep_positive"], baseline["keep_positive"])
            self.assertEqual(actual["subregion"], baseline["subregion"])
            self.assertEqual(actual["parent_region"], baseline["parent_region"])

    def test_case1_reads_terminal_extrema_from_source_stl_triangles(self):
        source_triangles = [
            ((-1.2200000286102295, 0.0, 0.0), (-1.2200000286102295, 0.1, 0.0), (-1.2200000286102295, 0.0, 0.1)),
            ((1.2200000286102295, 0.0, 0.0), (1.2200000286102295, 0.1, 0.0), (1.2200000286102295, 0.0, 0.1)),
            ((0.0, 0.0, 0.6930000185966492), (0.1, 0.0, 0.6930000185966492), (0.0, 0.1, 0.6930000185966492)),
        ]
        from unittest.mock import patch
        with patch.object(MODULE, "read_stl", return_value=source_triangles):
            coordinates = MODULE.build_source_terminal_coordinates(Path("source.stl"))
        self.assertEqual(coordinates, {
            "main_left": -1.2200000286102295,
            "main_right": 1.2200000286102295,
            "branch": 0.6930000185966492,
        })

    def test_case1_is_registered_as_python_only_gui_case(self):
        catalog = json.loads((ROOT / "grid/case_catalog.json").read_text(encoding="utf-8"))
        cases = {item["id"]: item for item in catalog["cases"]}
        case = cases["stl_to_gmsh_pipe_tee_oecd_nea_vattenfall_generic_planar_cut_case1"]
        self.assertIn("Generic Planar Cut case1", case["title"])
        self.assertEqual(case["geometry_variant"], "oecd_nea_vattenfall")
        self.assertEqual(case["geometry_source"], "generic_planar_cut")
        self.assertEqual(case["execution"]["kind"], "python")
        self.assertEqual(
            [item["kind"] for item in case["execution"]["implementations"]],
            ["python"],
        )
        self.assertTrue((ROOT / case["execution"]["script"]).is_file())
        self.assertTrue((ROOT / case["directory"] / "expected.json").is_file())
        self.assertEqual(case["execution"]["script"].endswith("generic_planar_cut_case1/run_case.py"), True)



if __name__ == "__main__":
    unittest.main()
