from __future__ import annotations
import importlib.util, json, math, tempfile, unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[4]
GENERATOR = ROOT / "grid/stl_to_gmsh/3d/variable_section_duct/rectangular_straight_diffuser/geometry/python/generate_diffuser.py"
SPEC = importlib.util.spec_from_file_location("rectangular_straight_diffuser_test", GENERATOR)
if SPEC is None or SPEC.loader is None:
    raise RuntimeError("Cannot load rectangular straight diffuser generator")
MODULE = importlib.util.module_from_spec(SPEC)
SPEC.loader.exec_module(MODULE)

class RectangularStraightDiffuserGeometryTest(unittest.TestCase):
    def test_station_layout_and_endpoint_sections(self):
        stations = MODULE.build_stations()
        p = MODULE.DEFAULT_PARAMETERS
        self.assertEqual(len(stations), p["inlet_divisions"]+p["diffuser_divisions"]+p["outlet_divisions"]+1)
        self.assertAlmostEqual(stations[0][0][0], -p["inlet_length"])
        self.assertAlmostEqual(stations[-1][0][0], p["diffuser_length"]+p["outlet_length"])
        self.assertEqual(stations[0][3], MODULE._section(p["inlet_width"], p["inlet_height"]))
        self.assertEqual(stations[-1][3], MODULE._section(p["outlet_width"], p["outlet_height"]))

    def test_width_and_height_can_change_independently(self):
        p = {"inlet_width": 1.0, "outlet_width": 3.0, "inlet_height": .5,
             "outlet_height": .5, "diffuser_divisions": 4}
        stations = MODULE.build_stations(p)[2:7]
        widths = [s[3][1][0]-s[3][0][0] for s in stations]
        self.assertEqual([round(v, 8) for v in widths], [1, 1.5, 2, 2.5, 3])
        self.assertTrue(all(math.isclose(s[3][2][1]-s[3][1][1], .5) for s in stations))

        height_only = MODULE.build_stations({
            "inlet_width": 1.0, "outlet_width": 1.0,
            "inlet_height": .5, "outlet_height": 1.0,
            "diffuser_divisions": 4,
        })[2:7]
        heights = [s[3][2][1]-s[3][1][1] for s in height_only]
        widths = [s[3][1][0]-s[3][0][0] for s in height_only]
        self.assertEqual([round(v, 8) for v in heights], [.5, .625, .75, .875, 1.0])
        self.assertTrue(all(math.isclose(width, 1.0) for width in widths))

    def test_analytic_volume_and_watertight_shell(self):
        from grid.stl_to_gmsh.swept_surface import build_swept_section_surface, inspect_swept_surface
        vertices, faces, _ = build_swept_section_surface(MODULE.build_stations())
        metrics = inspect_swept_surface(vertices, faces)
        self.assertTrue(metrics["watertight"], metrics)
        expected = MODULE.analytic_volume()
        self.assertLess(abs(metrics["signed_volume"]-expected)/expected, .01)

    def test_configuration_drives_inspectable_occ_native_geometry(self):
        geometry_path = ROOT / "grid/stl_to_gmsh/3d/variable_section_duct/rectangular_straight_diffuser/geometry/python/rectangular_diffuser.py"
        config_path = ROOT / "grid/stl_to_gmsh/3d/variable_section_duct/rectangular_straight_diffuser/geometry/configs/generic.json"
        spec = importlib.util.spec_from_file_location("rectangular_diffuser_config_geometry_test", geometry_path)
        self.assertIsNotNone(spec)
        self.assertIsNotNone(spec.loader)
        geometry = importlib.util.module_from_spec(spec)
        spec.loader.exec_module(geometry)
        config = geometry.load_config(config_path)
        geo = geometry.build_occ_geo(config, config["discretization"]["mesh_size"])
        self.assertIn('SetFactory("OpenCASCADE")', geo)
        self.assertIn("ThruSections(1)", geo)
        for declaration in (
            'Physical Surface("wall", 1)',
            'Physical Surface("inflow", 2)',
            'Physical Surface("outflow", 3)',
            'Physical Volume("fluid_domain", 1)',
        ):
            self.assertIn(declaration, geo)
        self.assertNotIn("STL", geo.upper())

    def test_occ_native_route_is_registered_as_a_direct_occ_execution(self):
        route = ROOT / "grid/stl_to_gmsh/3d/variable_section_duct/rectangular_straight_diffuser/occ_native/automatic_tetrahedra/run_case.py"
        source = route.read_text(encoding="utf-8")
        self.assertIn("build_occ_geo", source)
        self.assertIn("inspect_msh4", source)
        self.assertIn('"route": "occ_native"', source)
        self.assertNotIn("generate_manual_surface", source)

    def test_invalid_values_are_rejected(self):
        for values, message in (({"inlet_width": 0}, "inlet_width"),
                                ({"diffuser_divisions": 0}, "diffuser_divisions"),
                                ({"outlet_height": float("nan")}, "outlet_height")):
            with self.subTest(values=values), self.assertRaisesRegex(ValueError, message):
                MODULE.build_stations(values)

    def test_generation_writes_six_distinct_patches_and_grouped_regions(self):
        with tempfile.TemporaryDirectory() as temp:
            output = Path(temp)/"diffuser.stl"
            result = MODULE.generate(output)
            patches = json.loads(result["surface_patch_manifest_path"].read_text())
            self.assertEqual(set(patches["patches"]), set(MODULE.SURFACE_PATCHES))
            self.assertEqual(set(patches["physical_groups"]["wall"]), set(MODULE.WALL_PATCHES))
            self.assertTrue(all((output.parent/item["file"]).is_file() for item in patches["patches"].values()))
            regions = json.loads(result["region_manifest_path"].read_text())
            self.assertEqual(set(regions["regions"]), {"wall", "inflow", "outflow"})
            self.assertEqual(sum(x["triangle_count"] for x in regions["regions"].values()),
                             result["surface"]["triangle_count"])
            geometry = json.loads(result["manifest"].read_text())
            self.assertEqual(geometry["asset_id"], "geometry.variable_section_duct.rectangular_straight_diffuser")

if __name__ == "__main__":
    unittest.main()
