from __future__ import annotations
import importlib.util, json, math, tempfile, unittest
from pathlib import Path
ROOT = Path(__file__).resolve().parents[4]
GENERATOR = ROOT / "grid/stl_to_gmsh/3d/straight_duct/hexagonal_duct/geometry/python/generate_hexagonal_duct.py"
spec = importlib.util.spec_from_file_location("straight_hexagonal_duct_generator", GENERATOR)
module = importlib.util.module_from_spec(spec)
spec.loader.exec_module(module)

class StraightHexagonalDuctTest(unittest.TestCase):
    def test_regular_hexagonal_sweep_is_watertight_and_matches_analytic_volume(self):
        length, across_flats, divisions = 1.7, 0.6, 5
        with tempfile.TemporaryDirectory() as temporary:
            output = Path(temporary) / "hexagonal.stl"
            result = module.generate(output, length=length, across_flats=across_flats, axial_divisions=divisions)
            self.assertTrue(result["surface"]["watertight"], result["surface"])
            expected_volume = length * math.sqrt(3.0) * across_flats**2 / 2.0
            self.assertAlmostEqual(result["surface"]["signed_volume"], expected_volume, places=9)
            self.assertEqual(result["surface"]["connected_component_count"], 1)
            self.assertEqual(result["surface"]["boundary_or_nonmanifold_edge_count"], 0)
            self.assertEqual(result["surface"]["triangle_count"], 12 * divisions + 8)
            manifest = json.loads(result["manifest"].read_text(encoding="utf-8"))
            self.assertEqual(manifest["asset_id"], "geometry.straight_duct.hexagonal_duct")
            self.assertEqual(manifest["parameters"]["across_flats"], across_flats)
            self.assertEqual(manifest["intended_gmsh_physical_groups"]["surface"], ["wall", "inflow", "outflow"])
            regions = json.loads((output.parent / "region_manifest.json").read_text(encoding="utf-8"))
            self.assertEqual(set(regions["regions"]), {"wall", "inflow", "outflow"})
            self.assertEqual(sum(v["triangle_count"] for v in regions["regions"].values()), result["surface"]["triangle_count"])
            self.assertEqual(regions["regions"]["wall"]["triangle_count"], 12 * divisions)
            self.assertEqual(regions["regions"]["inflow"]["triangle_count"], 4)
            self.assertEqual(regions["regions"]["outflow"]["triangle_count"], 4)
            for record in regions["regions"].values():
                self.assertTrue((output.parent / record["file"]).is_file())

    def test_regular_hexagon_uses_across_flats_as_the_configured_measure(self):
        across_flats = 0.8
        section = module.build_stations(across_flats=across_flats)[0][3]
        side_length = across_flats / math.sqrt(3.0)
        for index, point in enumerate(section):
            following = section[(index + 1) % len(section)]
            self.assertAlmostEqual(math.dist(point, following), side_length, places=12)
        self.assertAlmostEqual(math.sqrt(3.0) * side_length, across_flats, places=12)

    def test_invalid_dimensions_are_rejected(self):
        with self.assertRaisesRegex(ValueError, "across_flats"):
            module.build_stations(across_flats=0.0)
        with self.assertRaisesRegex(ValueError, "axial_divisions"):
            module.build_stations(axial_divisions=0)

    def test_mesh_generation_stage_is_registered_and_truthfully_incomplete(self):
        from tools.oneflow_gui.mesh_stage_registry import build_stage_generator_command, discover_mesh_stage_cases
        cases = discover_mesh_stage_cases(ROOT)
        case = next(item for item in cases if item["id"] == "straight_duct_hexagonal_duct")
        self.assertEqual(case["group"], "Straight Ducts")
        self.assertEqual(case["stages"][0]["status"], "READY")
        self.assertEqual(case["stages"][1]["status"], "IN_PROGRESS")
        self.assertEqual(case["generator"]["script"], GENERATOR.relative_to(ROOT).as_posix())
        script, arguments, output = build_stage_generator_command(case, ROOT, Path("temporary"))
        self.assertEqual(script, GENERATOR)
        self.assertEqual(output.name, "straight_hexagonal_duct.stl")
        self.assertIn("--across-flats", arguments)
        self.assertIn("1", arguments)

if __name__ == "__main__": unittest.main()
