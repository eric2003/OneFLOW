from __future__ import annotations
import importlib.util, json, tempfile, unittest
from pathlib import Path
from grid.stl_to_gmsh.pipe_tee_surface_regions import sha256_file
from grid.stl_to_gmsh import pipe_tee_square_occ
ROOT=Path(__file__).resolve().parents[4]
SCRIPT=ROOT/"grid/stl_to_gmsh/3d/pipe_tee/square_duct/geometry/python/generate_square_tee.py"
SPEC=importlib.util.spec_from_file_location("generate_square_tee",SCRIPT)
MODULE=importlib.util.module_from_spec(SPEC)
assert SPEC.loader is not None
SPEC.loader.exec_module(MODULE)
class SquarePipeTeeGeometryTest(unittest.TestCase):
 def test_occ_surface_generation_defaults_to_msh41_and_uses_shared_reader(self):
  geo=pipe_tee_square_occ.geo_text(0.2,"main_left_branch_inlets",preserve_ports=True)
  self.assertIn("Mesh.MshFileVersion = 4.1;",geo)
  self.assertIn("read_msh_surface",Path(pipe_tee_square_occ.__file__).read_text(encoding="utf-8"))
 def test_manual_shell_is_closed_and_preserves_three_ports(self):
  with tempfile.TemporaryDirectory() as temp:
   result=MODULE.generate(Path(temp)/"square_tee.stl","main_inlets")
   self.assertEqual(result["surface"]["invalid_edge_count"],0)
   self.assertAlmostEqual(result["surface"]["signed_volume_m3"],6.0,places=5)
   self.assertEqual(set(result["surface"]["port_subregion_triangle_counts"]),{"main_left_inflow","main_right_inflow","branch_outflow"})
   manifest=json.loads(result["region_manifest"].read_text(encoding="utf-8"))
   self.assertEqual(set(manifest["regions"]),{"wall","inflow","outflow"})
   port_subregions={name:record for name,record in manifest["subregions"].items() if record.get("parent_region") != "wall"}
   wall_patches={name:record for name,record in manifest["subregions"].items() if record.get("parent_region") == "wall"}
   self.assertEqual(set(port_subregions),{"main_left_inflow","main_right_inflow","branch_outflow"})
   self.assertTrue(wall_patches)
   self.assertEqual(sum(record["triangle_count"] for record in wall_patches.values()),manifest["regions"]["wall"]["triangle_count"])
   for record in (*manifest["regions"].values(),*manifest["subregions"].values()):
    patch=Path(temp)/record["file"]; self.assertTrue(patch.is_file()); self.assertEqual(sha256_file(patch),record["sha256"])
 def test_main_left_branch_inlets_mode_keeps_three_port_names(self):
  with tempfile.TemporaryDirectory() as temp:
   result=MODULE.generate(Path(temp)/"square_tee.stl","main_left_branch_inlets")
   self.assertEqual(set(result["surface"]["port_subregion_triangle_counts"]),{"main_left_inflow","branch_inflow","main_right_outflow"})
   manifest=json.loads(result["region_manifest"].read_text(encoding="utf-8"))
   self.assertEqual(set(manifest["regions"]),{"wall","inflow","outflow"})
   port_subregions={name:record for name,record in manifest["subregions"].items() if record.get("parent_region") != "wall"}
   wall_patches={name:record for name,record in manifest["subregions"].items() if record.get("parent_region") == "wall"}
   self.assertEqual(set(port_subregions),{"main_left_inflow","branch_inflow","main_right_outflow"})
   self.assertTrue(wall_patches)
   self.assertEqual(sum(record["triangle_count"] for record in wall_patches.values()),manifest["regions"]["wall"]["triangle_count"])
 def test_branch_inlet_mode_keeps_three_port_names(self):
  with tempfile.TemporaryDirectory() as temp:
   result=MODULE.generate(Path(temp)/"square_tee.stl","branch_inlet")
   self.assertEqual(set(result["surface"]["port_subregion_triangle_counts"]),{"branch_inflow","main_left_outflow","main_right_outflow"})
if __name__=="__main__": unittest.main()
