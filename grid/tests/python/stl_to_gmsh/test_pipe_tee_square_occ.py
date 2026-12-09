from __future__ import annotations

import importlib.util
import json
import shutil
import tempfile
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[4]
SCRIPT = ROOT / "grid/stl_to_gmsh/3d/pipe_tee/square_duct/automatic_tetrahedra/run_square_tee_occ_case.py"
SPEC = importlib.util.spec_from_file_location("run_square_tee_occ_case", SCRIPT)
MODULE = importlib.util.module_from_spec(SPEC)
assert SPEC.loader is not None
SPEC.loader.exec_module(MODULE)


class SquarePipeTeeOccTest(unittest.TestCase):
    def test_occ_to_stl_export_delegates_common_regions_and_keeps_wall_patches(self):
        from unittest.mock import patch
        from grid.stl_to_gmsh import pipe_tee_square_occ as module

        nodes = {
            1: (0.0, 0.0, 0.0), 2: (1.0, 0.0, 0.0),
            3: (1.0, 1.0, 0.0), 4: (0.0, 1.0, 0.0),
            5: (0.0, 0.0, 1.0), 6: (1.0, 0.0, 1.0),
            7: (0.0, 1.0, 1.0), 8: (0.0, 0.0, 2.0),
            9: (1.0, 0.0, 2.0), 10: (0.0, 1.0, 2.0),
            11: (0.0, 0.0, 3.0), 12: (1.0, 0.0, 3.0),
            13: (0.0, 1.0, 3.0),
        }
        groups = {
            "wall": [(1, 2, 3), (1, 3, 4)],
            "main_left": [(5, 6, 7)],
            "main_right": [(8, 9, 10)],
            "branch": [(11, 12, 13)],
        }
        with tempfile.TemporaryDirectory() as temporary:
            root = Path(temporary)
            msh = root / "surface.msh"
            msh.write_text("synthetic MSH2 fixture", encoding="ascii")
            output = root / "square_tee.stl"
            with (
                patch.object(module, "_parse_msh2", return_value=(nodes, groups)),
                patch.object(module, "_subdivide_surface", side_effect=lambda n, g, levels: (n, g)),
                patch.object(module, "_orient_surface_groups", side_effect=lambda _n, g: g),
                patch.object(
                    module, "export_pipe_tee_surface_regions",
                    wraps=module.export_pipe_tee_surface_regions,
                ) as shared_exporter,
            ):
                exported = module.export_surface(
                    msh, output, "main_left_branch_inlets", refinement_levels=0,
                )

            self.assertTrue(output.is_file())
            self.assertTrue(exported["region_manifest"].is_file())
            self.assertTrue(exported["geometry_manifest"].is_file())
            kwargs = shared_exporter.call_args.kwargs
            self.assertEqual(set(shared_exporter.call_args.args[2]),
                             {"main_left", "main_right", "branch"})
            self.assertEqual(shared_exporter.call_args.args[3], "main_left_branch_inlets")
            self.assertEqual(set(kwargs["additional_subregions"]), {"wall_planar_000"})
            manifest = json.loads(
                exported["region_manifest"].read_text(encoding="utf-8")
            )
            self.assertEqual(
                set(manifest["subregions"]),
                {"main_left_inflow", "main_right_outflow", "branch_inflow", "wall_planar_000"},
            )
            geometry = json.loads(
                exported["geometry_manifest"].read_text(encoding="utf-8")
            )
            self.assertEqual(geometry["surface"]["wall_planar_patch_count"], 1)
            self.assertEqual(geometry["surface"]["triangle_count"], 5)
        self.assertFalse(hasattr(module, "_write_stl"))
        self.assertFalse(hasattr(module, "_sha"))

    def test_planar_patch_grouping_splits_sharp_edges_and_disconnected_faces(self):
        from grid.stl_to_gmsh.region_surface_patches import (
            group_coplanar_connected_triangles,
        )

        triangles = [
            ((0.0, 0.0, 0.0), (1.0, 0.0, 0.0), (1.0, 1.0, 0.0)),
            ((0.0, 0.0, 0.0), (1.0, 1.0, 0.0), (0.0, 1.0, 0.0)),
            ((1.0, 0.0, 0.0), (1.0, 1.0, 0.0), (1.0, 1.0, 1.0)),
            ((1.0, 0.0, 0.0), (1.0, 1.0, 1.0), (1.0, 0.0, 1.0)),
            ((3.0, 0.0, 0.0), (4.0, 0.0, 0.0), (3.0, 1.0, 0.0)),
        ]
        groups = group_coplanar_connected_triangles(triangles)
        self.assertEqual(sorted(len(group) for group in groups), [1, 2, 2])
        self.assertEqual(sorted(index for group in groups for index in group),
                         list(range(len(triangles))))

    def test_geo_contract_has_connected_occ_union_and_three_stable_ports(self):
        from grid.stl_to_gmsh.pipe_tee_square_occ import geo_text

        text = geo_text(0.75, "main_left_branch_inlets", preserve_ports=True)
        self.assertIn('BooleanUnion{ Volume{1}; Delete; }{ Volume{2}; Delete; }', text)
        self.assertIn('Physical Surface("main_left", 2)', text)
        self.assertIn('Physical Surface("main_right", 3)', text)
        self.assertIn('Physical Surface("branch", 4)', text)
        self.assertIn('Physical Volume("fluid_domain", 1)', text)

    def test_operating_modes_define_three_distinct_physical_port_groups(self):
        from grid.stl_to_gmsh.pipe_tee_square_occ import expected_physical_groups

        expected = {
            "main_left_branch_inlets": {
                (2, "main_left_inflow"), (2, "branch_inflow"), (2, "main_right_outflow"),
            },
            "main_inlets": {
                (2, "main_left_inflow"), (2, "main_right_inflow"), (2, "branch_outflow"),
            },
            "branch_inlet": {
                (2, "main_left_outflow"), (2, "main_right_outflow"), (2, "branch_inflow"),
            },
        }
        for mode, ports in expected.items():
            self.assertEqual(
                expected_physical_groups(mode),
                {(2, "wall"), *ports, (3, "fluid_domain")},
            )

    @unittest.skipUnless(shutil.which("gmsh"), "Gmsh is required for Square Duct Manual STL integration tests")
    def test_manual_stl_route_preserves_three_mode_specific_port_groups(self):
        manual_script = (
            ROOT / "grid/stl_to_gmsh/3d/pipe_tee/square_duct/"
            "automatic_tetrahedra/run_square_tee_case.py"
        )
        manual_spec = importlib.util.spec_from_file_location("square_tee_manual_case", manual_script)
        self.assertIsNotNone(manual_spec)
        manual_module = importlib.util.module_from_spec(manual_spec)
        manual_spec.loader.exec_module(manual_module)
        with tempfile.TemporaryDirectory() as temporary:
            mesh = manual_module.run_case(
                Path(temporary), gmsh=shutil.which("gmsh"), mesh_size=0.75,
                operating_mode="main_inlets",
            )
            summary = MODULE.inspect_msh4(mesh)
            groups = {(item["dimension"], item["name"]) for item in summary["physical_groups"]}
            self.assertEqual(
                groups,
                {(2, "wall"), (2, "main_left_inflow"), (2, "main_right_inflow"),
                 (2, "branch_outflow"), (3, "fluid_domain")},
            )
            self.assertGreater(summary["tetrahedron_elements"], 0)

    @unittest.skipUnless(shutil.which("gmsh"), "Gmsh is required for OCC T-junction integration tests")
    def test_direct_occ_route_generates_tetrahedral_volume_mesh(self):
        import json
        from grid.stl_to_gmsh.converter import inspect_msh4

        with tempfile.TemporaryDirectory() as temporary:
            mesh = MODULE.run_case(
                Path(temporary), shutil.which("gmsh"), 1.0,
                "main_inlets", "direct_occ",
            )
            summary = inspect_msh4(mesh)
            groups = {(item["dimension"], item["name"]) for item in summary["physical_groups"]}
            self.assertEqual(groups, {
                (2, "wall"), (2, "main_left_inflow"), (2, "main_right_inflow"),
                (2, "branch_outflow"), (3, "fluid_domain"),
            })
            self.assertGreater(summary["tetrahedron_elements"], 0)
            self.assertGreater(summary["triangle_elements"], 0)
            validation = json.loads(
                mesh.with_suffix(".geometry-validation.json").read_text(encoding="utf-8")
            )
            self.assertEqual(validation["geometry_source"], "occ_native")
            self.assertEqual(validation["boundary_geometry"]["status"], "PASS")
            self.assertAlmostEqual(validation["boundary_geometry"]["boundary_area"], 26.0, places=7)

    @unittest.skipUnless(shutil.which("gmsh"), "Gmsh is required for manual STL boundary validation")
    def test_manual_stl_route_preserves_analytic_square_tee_boundary(self):
        import json
        import runpy

        runner = (
            ROOT / "grid/stl_to_gmsh/3d/pipe_tee/square_duct"
            / "automatic_tetrahedra" / "run_square_tee_case.py"
        )
        run_case = runpy.run_path(str(runner))["run_case"]
        with tempfile.TemporaryDirectory() as temporary:
            mesh = run_case(Path(temporary), shutil.which("gmsh"), 0.75, "main_inlets")
            report = json.loads(
                mesh.with_suffix(".geometry-validation.json").read_text(encoding="utf-8")
            )
            self.assertEqual(report["geometry_source"], "manual_stl")
            manifest = json.loads(
                (mesh.parent.parent / "input" / "region_manifest.json").read_text(encoding="utf-8")
            )
            wall_patches = {
                name: item for name, item in manifest["subregions"].items()
                if name.startswith("wall_planar_")
            }
            self.assertTrue(wall_patches)
            self.assertEqual(
                sum(item["triangle_count"] for item in wall_patches.values()),
                manifest["regions"]["wall"]["triangle_count"],
            )
            self.assertEqual(report["boundary_geometry"]["status"], "PASS")
            self.assertAlmostEqual(report["boundary_geometry"]["boundary_area"], 26.0, places=7)
            self.assertEqual(
                report["boundary_geometry"]["coordinate_bounds"],
                {"xmin": -2.0, "xmax": 2.0, "ymin": -0.5,
                 "ymax": 0.5, "zmin": -0.5, "zmax": 2.5},
            )

    @unittest.skipUnless(shutil.which("gmsh"), "Gmsh is required for OCC-to-STL T-junction integration tests")
    def test_occ_to_stl_route_preserves_three_port_subregions(self):
        import json
        from grid.stl_to_gmsh.converter import inspect_msh4

        with tempfile.TemporaryDirectory() as temporary:
            mesh = MODULE.run_case(
                Path(temporary), shutil.which("gmsh"), 1.0,
                "branch_inlet", "stl",
            )
            summary = inspect_msh4(mesh)
            groups = {(item["dimension"], item["name"]) for item in summary["physical_groups"]}
            self.assertEqual(groups, {
                (2, "wall"), (2, "main_left_outflow"), (2, "main_right_outflow"),
                (2, "branch_inflow"), (3, "fluid_domain"),
            })
            self.assertGreater(summary["tetrahedron_elements"], 0)
            manifest = json.loads(
                (Path(temporary) / "input" / "region_manifest.json").read_text(encoding="utf-8")
            )
            self.assertGreater(manifest["regions"]["wall"]["triangle_count"], 0)
            self.assertGreater(manifest["regions"]["inflow"]["triangle_count"], 0)
            self.assertGreater(manifest["regions"]["outflow"]["triangle_count"], 0)
            port_subregions = {
                name: item for name, item in manifest["subregions"].items()
                if not name.startswith("wall_planar_")
            }
            self.assertEqual(
                {name: item["parent_region"] for name, item in port_subregions.items()},
                {
                    "branch_inflow": "inflow",
                    "main_left_outflow": "outflow",
                    "main_right_outflow": "outflow",
                },
            )
            wall_patches = {
                name: item for name, item in manifest["subregions"].items()
                if name.startswith("wall_planar_")
            }
            self.assertTrue(wall_patches)
            self.assertEqual(
                sum(item["triangle_count"] for item in wall_patches.values()),
                manifest["regions"]["wall"]["triangle_count"],
            )

            validation = json.loads(
                mesh.with_suffix(".geometry-validation.json").read_text(encoding="utf-8")
            )
            self.assertEqual(validation["boundary_geometry"]["status"], "PASS")
            self.assertAlmostEqual(validation["boundary_geometry"]["boundary_area"], 26.0, places=7)
            self.assertAlmostEqual(validation["boundary_geometry"]["face_areas"]["y_min"], 6.0, places=7)
            self.assertAlmostEqual(validation["boundary_geometry"]["face_areas"]["y_max"], 6.0, places=7)



if __name__ == "__main__":
    unittest.main()
