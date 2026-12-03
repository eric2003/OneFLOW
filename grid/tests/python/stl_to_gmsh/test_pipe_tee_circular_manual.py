from __future__ import annotations

import importlib.util
import json
import shutil
import tempfile
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[4]
SCRIPT = (
    ROOT / "grid/stl_to_gmsh/3d/pipe_tee/oecd_nea_vattenfall/"
    "automatic_tetrahedra/run_pipe_tee_manual_stl_case.py"
)
SPEC = importlib.util.spec_from_file_location("run_pipe_tee_manual_stl_case", SCRIPT)
MODULE = importlib.util.module_from_spec(SPEC)
assert SPEC.loader is not None
SPEC.loader.exec_module(MODULE)


class CircularPipeTeeManualStlTest(unittest.TestCase):
    def test_manual_surface_is_closed_and_preserves_circular_port_regions(self):
        with tempfile.TemporaryDirectory() as temporary:
            result = MODULE.generate_surface(
                Path(temporary), 0.04, "main_left_branch_inlets"
            )
            geometry = json.loads(
                result["geometry_manifest"].read_text(encoding="utf-8")
            )
            regions = json.loads(
                result["region_manifest"].read_text(encoding="utf-8")
            )
            self.assertEqual(geometry["geometry_source"], "manual_stl")
            self.assertEqual(geometry["geometry_variant"], "circular_duct")
            self.assertAlmostEqual(
                geometry["parameters"]["main_pipe_inner_diameter"], 0.14
            )
            self.assertAlmostEqual(
                geometry["parameters"]["branch_inner_diameter"], 0.10
            )
            self.assertAlmostEqual(geometry["parameters"]["main_inlet_length"], 1.22)
            self.assertAlmostEqual(geometry["parameters"]["branch_length"], 0.693)
            self.assertEqual(
                geometry["generator"]["surface_topology"]["euler_characteristic"], 2
            )
            self.assertGreater(geometry["generator"]["surface_topology"]["signed_volume"], 0.0)
            self.assertEqual(
                {name: item["parent_region"] for name, item in regions["subregions"].items()},
                {
                    "main_left_inflow": "inflow",
                    "branch_inflow": "inflow",
                    "main_right_outflow": "outflow",
                },
            )
            self.assertTrue(all(
                item["triangle_count"] > 0 for item in regions["regions"].values()
            ))

    @unittest.skipUnless(
        shutil.which("gmsh") or shutil.which("gmsh.exe"),
        "Gmsh is required for the manual circular T-junction volume-mesh integration test",
    )
    def test_manual_stl_route_generates_named_tetrahedral_volume_mesh(self):
        from grid.stl_to_gmsh.converter import inspect_msh4

        with tempfile.TemporaryDirectory() as temporary:
            mesh = MODULE.run_case(
                Path(temporary), shutil.which("gmsh") or shutil.which("gmsh.exe"),
                0.04, "main_inlets",
            )
            summary = inspect_msh4(mesh)
            from grid.stl_import.reader import read_stl

            source_stl = Path(temporary) / "input" / "pipe_tee_oecd_nea_vattenfall_manual.stl"
            source_triangle_count = len(read_stl(source_stl))
            self.assertEqual(summary["triangle_elements"], source_triangle_count)
            generated_geo = mesh.with_suffix(".geo").read_text(encoding="utf-8")
            self.assertIn("CreateTopology{0,1};", generated_geo)
            self.assertNotIn("CreateGeometry;", generated_geo)
            groups = {
                (item["dimension"], item["name"])
                for item in summary["physical_groups"]
            }
            self.assertEqual(groups, {
                (2, "wall"), (2, "inflow"), (2, "outflow"), (3, "fluid_domain"),
            })
            self.assertGreater(summary["tetrahedron_elements"], 0)
            geometry = json.loads(
                (Path(temporary) / "input" /
                 "pipe_tee_oecd_nea_vattenfall_manual.geometry.json").read_text(
                    encoding="utf-8"
                )
            )
            self.assertEqual(geometry["geometry_source"], "manual_stl")
            self.assertEqual(geometry["geometry_variant"], "circular_duct")


if __name__ == "__main__":
    unittest.main()
