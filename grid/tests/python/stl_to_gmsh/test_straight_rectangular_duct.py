from __future__ import annotations
import importlib.util,json,shutil,tempfile,unittest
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
  self.assertEqual({x["id"].replace("stl_to_gmsh_rectangular_duct_","") for x in entries},routes)
  for entry in entries:
   self.assertEqual(entry["mesh_validation"],"cfd_smoke")
   self.assertEqual(entry["required_physical_groups"],[
    {"name":"wall","dimension":2},{"name":"inflow","dimension":2},
    {"name":"outflow","dimension":2},{"name":"fluid_domain","dimension":3}])
   script=ROOT/entry["execution"]["script"]
   self.assertTrue(script.is_file(),script)
   self.assertTrue((script.parent/"expected.json").is_file())
  from tools.oneflow_gui.mesh_validation import build_mesh_validation_cases, mesh_validation_workspace
  workspaces=set()
  for entry in entries:
   steps=build_mesh_validation_cases(ROOT,entry["id"],"laminar_flat_plate")
   self.assertEqual(steps[0]["outputs"][0]["path"],"results/rectangular_duct.msh")
   self.assertEqual(steps[-1]["id"],"oneflow_cfd_solve")
   workspaces.add(str(mesh_validation_workspace(ROOT,entry["id"])))
  self.assertEqual(len(workspaces),4)
  generic=next(x for x in entries if x["id"].endswith("generic_circular_cut"))
  self.assertEqual(generic["geometry_source"],"manual_stl")
  self.assertEqual(generic["surface_operation"],"generic_circular_cut")

 @unittest.skipUnless(shutil.which("gmsh"),"Gmsh integration requires the Gmsh executable")
 def test_all_four_routes_generate_valid_volume_meshes(self):
  shared=ROOT/"grid/stl_to_gmsh/3d/pipe/straight_rectangular_duct/run_case.py"
  route_spec=importlib.util.spec_from_file_location("rectangular_duct_route_runner",shared)
  route_module=importlib.util.module_from_spec(route_spec);route_spec.loader.exec_module(route_module)
  for route in ("occ_native","occ_to_stl","manual_stl","generic_circular_cut"):
   with self.subTest(route=route),tempfile.TemporaryDirectory() as tmp:
    mesh=route_module.run_case(Path(tmp),shutil.which("gmsh"),.4,route)
    self.assertTrue(mesh.is_file())
    report=json.loads((mesh.parent/"rectangular_duct.route-report.json").read_text())
    self.assertTrue(report["validated"])
    self.assertEqual(report["route"],route)
    groups={(x["dimension"],x["name"]) for x in report["mesh_summary"]["physical_groups"]}
    self.assertEqual(groups,{(2,"wall"),(2,"inflow"),(2,"outflow"),(3,"fluid_domain")})
    self.assertGreater(report["mesh_summary"]["tetrahedron_elements"],0)
 def test_geometry_stage_is_registered_for_mesh_generation(self):
  from tools.oneflow_gui.mesh_stage_registry import discover_mesh_stage_cases
  cases=discover_mesh_stage_cases(ROOT)
  case=next(x for x in cases if x["id"]=="pipe_straight_rectangular_duct")
  self.assertEqual(case["generator"]["script"],"grid/stl_to_gmsh/3d/pipe/straight_rectangular_duct/geometry/python/generate_rectangular_duct.py")
  self.assertEqual(case["stages"][0]["status"],"READY")
if __name__=="__main__":unittest.main()
