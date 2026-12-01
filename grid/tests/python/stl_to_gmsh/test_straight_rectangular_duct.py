from __future__ import annotations
import importlib.util,json,tempfile,unittest
from pathlib import Path
ROOT=Path(__file__).resolve().parents[4]
GEN=ROOT/"grid/stl_to_gmsh/3d/pipe/straight_rectangular_duct/geometry/python/generate_rectangular_duct.py"
spec=importlib.util.spec_from_file_location("rectangular_duct_generator_test",GEN)
module=importlib.util.module_from_spec(spec);spec.loader.exec_module(module)
class StraightRectangularDuctTest(unittest.TestCase):
 def test_polygon_sweep_generates_watertight_rectangular_shell_and_regions(self):
  with tempfile.TemporaryDirectory() as tmp:
   out=Path(tmp)/"rectangular.stl";result=module.generate(out)
   self.assertTrue(result["surface"]["watertight"],result["surface"])
   self.assertAlmostEqual(result["surface"]["signed_volume"],4.0*1.0*.8,places=9)
   manifest=json.loads(result["manifest"].read_text())
   self.assertEqual(manifest["geometry"],"straight_rectangular_duct")
   regions=json.loads((out.parent/"region_manifest.json").read_text())
   self.assertEqual(set(regions["regions"]),{"wall","inflow","outflow"})
   self.assertEqual(sum(x["triangle_count"] for x in regions["regions"].values()),result["surface"]["triangle_count"])
 def test_all_four_routes_are_registered_for_mesh_to_cfd(self):
  catalog=json.loads((ROOT/"grid/case_catalog.json").read_text())
  routes={"occ_native","occ_to_stl","manual_stl","generic_circular_cut"}
  entries=[x for x in catalog["cases"] if x.get("geometry_variant")=="rectangular_duct"]
  self.assertEqual({x["geometry_source"] for x in entries},routes)
  for entry in entries:
   self.assertEqual(entry["mesh_validation"],"cfd_smoke")
   self.assertEqual(entry["required_physical_groups"],[
    {"name":"wall","dimension":2},{"name":"inflow","dimension":2},
    {"name":"outflow","dimension":2},{"name":"fluid_domain","dimension":3}])
   script=ROOT/entry["execution"]["script"]
   self.assertTrue(script.is_file(),script)
   self.assertTrue((script.parent/"expected.json").is_file())
 def test_geometry_stage_is_registered_for_mesh_generation(self):
  from tools.oneflow_gui.mesh_stage_registry import discover_mesh_stage_cases
  cases=discover_mesh_stage_cases(ROOT)
  case=next(x for x in cases if x["id"]=="pipe_straight_rectangular_duct")
  self.assertEqual(case["generator"]["script"],"grid/stl_to_gmsh/3d/pipe/straight_rectangular_duct/geometry/python/generate_rectangular_duct.py")
  self.assertEqual(case["stages"][0]["status"],"READY")
if __name__=="__main__":unittest.main()
