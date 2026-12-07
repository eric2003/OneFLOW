"""Contract tests for selectable Gmsh-driven STL surface remeshing."""
from __future__ import annotations

import json
import os
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")

from PySide6.QtCore import Qt
from PySide6.QtWidgets import QApplication, QPushButton, QTreeWidget
from grid.stl_to_gmsh.remesh_sparse_surface import (
    CASE_CHOICES,
    read_msh_surface_statistics,
    read_stl_surface_statistics,
    audit_stl_surface_topology,
    validate_wall_remesh_topology,
    CIRCULAR_TEE_WALL_SOURCE_EDGE_LENGTH,
    write_geo,
    write_jittered_rectangle,
    write_radial_fan_rectangle,
    write_skewed_rectangle,
    write_two_triangle_rectangle,
    write_circular_tee_intersection_wall,
)
from tools.oneflow_gui.mesh_generation_dialog import MeshGenerationDialog
from tools.oneflow_gui.stl_surface_remesh_dialog import StlSurfaceRemeshDialog

_APP = QApplication.instance() or QApplication([])


def facet_count(path: Path) -> int:
    return path.read_text(encoding="ascii").count("facet normal")


class SparseSurfaceRemeshTest(unittest.TestCase):
    def test_two_triangle_demo_and_geo_delegate_remeshing_to_gmsh(self):
        with tempfile.TemporaryDirectory() as temp:
            root = Path(temp)
            source = root / "rectangle.stl"
            write_two_triangle_rectangle(source, 10.0, 4.0)
            self.assertEqual(facet_count(source), 2)
            geo = root / "rectangle.geo"
            write_geo(source, root / "rectangle.msh", geo, 0.25,
                      output_stl=root / "rectangle_remeshed.stl")
            geo_text = geo.read_text(encoding="utf-8")
            self.assertIn("ClassifySurfaces", geo_text)
            self.assertIn("CreateGeometry", geo_text)
            self.assertIn("Mesh 2", geo_text)
            self.assertIn("Mesh.MeshSizeMax = 0.25", geo_text)
            self.assertNotIn("For ", geo_text)
            self.assertIn("Mesh.MeshSizeFromPoints = 1", geo_text)
            self.assertIn("Mesh.MeshSizeExtendFromBoundary = 1", geo_text)
            self.assertIn("Mesh.MshFileVersion = 4.1", geo_text)
            legacy_geo = root / "legacy.geo"
            write_geo(source, root / "legacy.msh", legacy_geo, 0.25, msh_version="2.2")
            self.assertIn("Mesh.MshFileVersion = 2.2", legacy_geo.read_text(encoding="utf-8"))
            self.assertIn('Save "', geo_text)
            self.assertIn("rectangle_remeshed.stl", geo_text)

    def test_irregular_fixtures_are_distinct_planar_triangle_surfaces(self):
        writers = (
            ("radial", write_radial_fan_rectangle),
            ("jittered", write_jittered_rectangle),
            ("skewed", write_skewed_rectangle),
        )
        with tempfile.TemporaryDirectory() as temp:
            for name, writer in writers:
                with self.subTest(case=name):
                    path = Path(temp) / f"{name}.stl"
                    writer(path)
                    text = path.read_text(encoding="ascii")
                    self.assertGreater(facet_count(path), 2)
                    self.assertIn("endsolid", text)
                    self.assertNotIn("nan", text.lower())
                    self.assertNotIn("inf", text.lower())
                    self.assertGreater(text.count("\n"), 10)
                    self.assertEqual(text.splitlines()[0].strip(), "solid remesh_fixture")
                    stats = read_stl_surface_statistics(path)
                    self.assertGreater(stats["triangle_count"], 2)
                    self.assertAlmostEqual(stats["surface_area"], 40.0, places=6)

    def test_input_stl_statistics_capture_nonuniform_fixture_quality(self):
        with tempfile.TemporaryDirectory() as temp:
            rectangle = Path(temp) / "rectangle.stl"
            radial = Path(temp) / "radial.stl"
            write_two_triangle_rectangle(rectangle, 10.0, 4.0)
            write_radial_fan_rectangle(radial, 10.0, 4.0)
            rectangle_stats = read_stl_surface_statistics(rectangle)
            radial_stats = read_stl_surface_statistics(radial)
            self.assertEqual(rectangle_stats["triangle_count"], 2)
            self.assertEqual(radial_stats["triangle_count"], 32)
            self.assertAlmostEqual(rectangle_stats["surface_area"], 40.0)
            self.assertAlmostEqual(radial_stats["surface_area"], 40.0)
            self.assertGreater(
                radial_stats["edge_length"]["coefficient_of_variation"], 0.0
            )

    def test_mesh_statistics_measure_edge_uniformity_and_triangle_quality(self):
        with tempfile.TemporaryDirectory() as temp:
            mesh = Path(temp) / "known.msh"
            mesh.write_text(
                "$MeshFormat\n2.2 0 8\n$EndMeshFormat\n"
                "$Nodes\n4\n"
                "1 0 0 0\n2 1 0 0\n3 1 1 0\n4 0 1 0\n$EndNodes\n"
                "$Elements\n2\n"
                "1 2 2 0 1 1 2 3\n"
                "2 2 2 0 1 1 3 4\n$EndElements\n",
                encoding="ascii",
            )
            stats = read_msh_surface_statistics(mesh)
            self.assertEqual(stats["node_count"], 4)
            self.assertEqual(stats["triangle_count"], 2)
            self.assertAlmostEqual(stats["surface_area"], 1.0)
            self.assertAlmostEqual(stats["triangle_quality"]["min"], 0.8660254037844386)
            self.assertGreater(stats["edge_length"]["coefficient_of_variation"], 0.0)
            self.assertEqual(stats["spatial_distribution"]["unique_edge_count"], 5)
            self.assertEqual(
                stats["spatial_distribution"]["method"],
                "unique-edge-midpoint 4x4x4 bounding-box bins",
            )

    def test_spatial_diagnostics_locate_short_edges_and_compare_target_size(self):
        with tempfile.TemporaryDirectory() as temp:
            source = Path(temp) / "graded.stl"
            source.write_text(
                "solid graded\n"
                "facet normal 0 0 1\nouter loop\n"
                "vertex 0 0 0\nvertex 0.1 0 0\nvertex 0 1 0\n"
                "endloop\nendfacet\n"
                "facet normal 0 0 1\nouter loop\n"
                "vertex 10 0 0\nvertex 12 0 0\nvertex 10 2 0\n"
                "endloop\nendfacet\nendsolid graded\n",
                encoding="ascii",
            )
            stats = read_stl_surface_statistics(source, reference_length=1.0)
            spatial = stats["spatial_distribution"]
            self.assertEqual(spatial["method"], "unique-edge-midpoint 4x4x4 bounding-box bins")
            self.assertEqual(len(spatial["shortest_edges"]), 6)
            self.assertAlmostEqual(spatial["shortest_edges"][0]["length"], 0.1)
            self.assertGreater(spatial["edge_length_bands"]["below_0.5_reference"]["count"], 0)
            self.assertGreater(spatial["occupied_spatial_cell_count"], 1)
            self.assertLessEqual(len(spatial["densest_spatial_cells"]), 8)
            self.assertEqual(len(spatial["shortest_edges"][0]["midpoint"]), 3)
            self.assertEqual(len(spatial["densest_spatial_cells"][0]["bounds"]), 3)
            self.assertEqual(spatial["unique_edge_count"], 6)

    def test_msh41_reader_parses_ascii_node_and_element_blocks(self):
        with tempfile.TemporaryDirectory() as temp:
            mesh = Path(temp) / "known_v41.msh"
            mesh.write_text(
                "$MeshFormat\n4.1 0 8\n$EndMeshFormat\n"
                "$Nodes\n1 4 1 4\n"
                "2 1 0 4\n"
                "1 2 3 4\n"
                "0 0 0\n1 0 0\n1 1 0\n0 1 0\n"
                "$EndNodes\n"
                "$Elements\n1 2 1 2\n"
                "2 1 2 2\n"
                "1 1 2 3\n2 1 3 4\n"
                "$EndElements\n",
                encoding="ascii",
            )
            stats = read_msh_surface_statistics(mesh)
            self.assertEqual(stats["node_count"], 4)
            self.assertEqual(stats["triangle_count"], 2)
            self.assertAlmostEqual(stats["surface_area"], 1.0)
            self.assertAlmostEqual(stats["triangle_quality"]["min"], 0.8660254037844386)

    def test_circular_tee_fixture_cli_imports_from_outside_repository(self):
        repository_root = Path(__file__).resolve().parents[2]
        script = repository_root / "grid" / "stl_to_gmsh" / "remesh_sparse_surface.py"
        with tempfile.TemporaryDirectory() as temp:
            output = Path(temp) / "output"
            result = subprocess.run(
                [
                    sys.executable, str(script), "--output-dir", str(output),
                    "--gmsh", "oneflow-gmsh-executable-that-does-not-exist",
                    "--case", "circular_tee_intersection_wall",
                ],
                cwd=temp, capture_output=True, text=True, timeout=120,
            )
            self.assertNotEqual(result.returncode, 0)
            self.assertIn("Gmsh executable not found", result.stderr)
            self.assertTrue((output / "input.stl").is_file())
            self.assertTrue((output / "input.fixture.json").is_file())

    def test_circular_tee_fixture_contains_only_the_intersecting_cylinder_wall(self):
        with tempfile.TemporaryDirectory() as temp:
            source = Path(temp) / "circular_tee_wall.stl"
            write_circular_tee_intersection_wall(source)
            stats = read_stl_surface_statistics(source)
            metadata = json.loads(source.with_suffix(".fixture.json").read_text(encoding="utf-8"))
            self.assertGreater(stats["triangle_count"], 1000)
            self.assertLess(stats["triangle_count"], 20000)
            self.assertGreater(stats["surface_area"], 0.0)
            self.assertEqual(metadata["case"], "circular_tee_intersection_wall")
            self.assertEqual(metadata["source_edge_length"], CIRCULAR_TEE_WALL_SOURCE_EDGE_LENGTH)
            self.assertEqual(
                metadata["source_discretization"]["requested_max_edge_length"], CIRCULAR_TEE_WALL_SOURCE_EDGE_LENGTH
            )
            self.assertLessEqual(
                metadata["source_discretization"]["actual_max_edge_length"], CIRCULAR_TEE_WALL_SOURCE_EDGE_LENGTH * 1.05
            )
            self.assertEqual(metadata["scope"], "wall_only_surface_remeshing; three port boundaries remain open")
            topology = validate_wall_remesh_topology(source, source)
            self.assertEqual(topology["status"], "PASS")
            self.assertEqual(topology["expected_open_boundaries"], 3)
            self.assertTrue(Path(metadata["source_geometry_manifest"]).is_file())
            self.assertTrue(Path(metadata["source_region_manifest"]).is_file())

    def test_stl_topology_audit_reports_open_loops_and_rejects_duplicate_faces(self):
        with tempfile.TemporaryDirectory() as temp:
            root = Path(temp)
            square = root / "square.stl"
            square.write_text(
                "solid square\n"
                "facet normal 0 0 1\nouter loop\n"
                "vertex 0 0 0\nvertex 1 0 0\nvertex 1 1 0\n"
                "endloop\nendfacet\n"
                "facet normal 0 0 1\nouter loop\n"
                "vertex 0 0 0\nvertex 1 1 0\nvertex 0 1 0\n"
                "endloop\nendfacet\nendsolid square\n",
                encoding="ascii",
            )
            audit = audit_stl_surface_topology(square)
            self.assertEqual(audit["boundary_edge_count"], 4)
            self.assertEqual(audit["boundary_component_count"], 1)
            self.assertTrue(audit["boundary_is_closed_loops"])
            self.assertEqual(audit["nonmanifold_edge_count"], 0)
            self.assertEqual(audit["face_component_count"], 1)
            with self.assertRaisesRegex(RuntimeError, "exactly three"):
                validate_wall_remesh_topology(square, square)

            duplicate = root / "duplicate.stl"
            duplicate.write_text(
                square.read_text(encoding="ascii").replace(
                    "endsolid square",
                    "facet normal 0 0 1\nouter loop\n"
                    "vertex 0 0 0\nvertex 1 0 0\nvertex 1 1 0\n"
                    "endloop\nendfacet\nendsolid square",
                ),
                encoding="ascii",
            )
            self.assertEqual(audit_stl_surface_topology(duplicate)["duplicate_triangle_count"], 1)

    def test_fixture_registry_has_five_selectable_cases(self):
        self.assertEqual(
            [case[0] for case in CASE_CHOICES],
            [
                "two_triangle_rectangle",
                "radial_fan_rectangle",
                "jittered_rectangle",
                "skewed_rectangle",
                "circular_tee_intersection_wall",
            ],
        )

    def test_gui_exposes_multi_case_selection_and_custom_stl_input(self):
        root = Path(__file__).resolve().parents[2]
        hub = MeshGenerationDialog(root)
        dialog = StlSurfaceRemeshDialog(root, hub)
        try:
            button = next(
                item for item in hub.findChildren(QPushButton)
                if item.objectName() == "stlSurfaceRemeshingButton"
            )
            self.assertIn("Reparameterization", button.text())
            self.assertIsNotNone(dialog.findChild(QPushButton, "surfaceRemeshCreateDemo"))
            self.assertIsNotNone(dialog.findChild(QPushButton, "surfaceRemeshRun"))
            self.assertIsNotNone(dialog.findChild(QTreeWidget, "surfaceRemeshCaseTree"))
            self.assertEqual(len(dialog.case_items), 40)
            self.assertEqual(len(dialog._selected_cases()), 6)
            self.assertEqual(
                dialog.case_items[
                    "circular_tee_historical_known_good_baseline"
                ].parent().text(0),
                "Historical known-good reference",
            )
            self.assertEqual(
                dialog.case_items[
                    "circular_tee_radius_10_9"
                ].parent().text(0),
                "Circular T-junction — 10/8 mm reference and radius-ratio studies",
            )
            self.assertEqual(
                dialog.case_items[
                    "oecd_nea_vattenfall_wall_ratio_baseline_force"
                ].parent().parent().text(0),
                "T-Junction: OECD/NEA–Vattenfall",
            )
            self.assertEqual(
                dialog.case_items[
                    "oecd_nea_vattenfall_wall_ratio_baseline_force"
                ].parent().text(0),
                "Truncated OECD/NEA–Vattenfall geometry — similarity baseline (210/250 mm)",
            )
            self.assertEqual(
                dialog.case_items[
                    "oecd_nea_vattenfall_wall_baseline"
                ].parent().parent().text(0),
                "T-Junction: OECD/NEA–Vattenfall",
            )
            self.assertEqual(
                dialog.case_items[
                    "oecd_nea_vattenfall_wall_baseline"
                ].parent().text(0),
                "Engineering geometry — 70/50 mm (1220/693 mm lengths)",
            )
            self.assertIn("circular_tee_historical_known_good_baseline", dialog._selected_cases())
            self.assertNotIn("circular_tee_current_baseline", dialog._selected_cases())
            self.assertNotIn("circular_tee_classifier_default", dialog._selected_cases())
            dialog._set_cases_checked(False)
            self.assertEqual(dialog._selected_cases(), [])
            dialog.case_items["radial_fan_rectangle"].setCheckState(
                0, Qt.CheckState.Checked
            )
            self.assertEqual(dialog._selected_cases(), ["radial_fan_rectangle"])
            self.assertIn(
                "--case radial_fan_rectangle",
                " ".join(dialog._arguments(case_id="radial_fan_rectangle")),
            )
            self.assertIn("--create-demo", " ".join(dialog._arguments(demo=True)))
            historical_args = dialog._comparison_arguments(
                "circular_tee_historical_known_good_baseline"
            )
            self.assertIn("--geometry-variant historical_equal_radius", " ".join(historical_args))
            self.assertIn("--routes force_parametrizable_patches", " ".join(historical_args))
            self.assertIn("--source-edge-lengths 0.12", " ".join(historical_args))
            self.assertIn("--target-mesh-size 0.03", " ".join(historical_args))
            current_args = dialog._comparison_arguments("circular_tee_current_baseline")
            self.assertIn("--geometry-variant current_unequal_radius", " ".join(current_args))
            self.assertIn("--source-edge-lengths 1.5", " ".join(current_args))
            self.assertIn("--target-mesh-size 0.75", " ".join(current_args))
            all_args = dialog._comparison_arguments("circular_tee_compare_all")
            self.assertIn("--routes force_parametrizable_patches classifier_default make_simply_connected_topology", " ".join(all_args))
            for case_id, source_size, target_size in (
                ("circular_tee_density_coarse", "2.0", "1.0"),
                ("circular_tee_density_baseline", "1.5", "0.75"),
                ("circular_tee_density_fine", "1.0", "0.5"),
            ):
                args = dialog._comparison_arguments(case_id)
                command = " ".join(args)
                self.assertIn("--geometry-variant current_unequal_radius", command)
                self.assertIn(f"--source-edge-lengths {source_size}", command)
                self.assertIn(f"--target-mesh-size {target_size}", command)
                self.assertIn(
                    "--routes force_parametrizable_patches classifier_default make_simply_connected_topology",
                    command,
                )
            ratio_baseline_cases = (
                (
                    "oecd_nea_vattenfall_wall_ratio_baseline_force",
                    "force_parametrizable_patches",
                ),
                (
                    "oecd_nea_vattenfall_wall_ratio_baseline_classifier",
                    "classifier_default",
                ),
                (
                    "oecd_nea_vattenfall_wall_ratio_baseline_simply_connected",
                    "make_simply_connected_topology",
                ),
                (
                    "oecd_nea_vattenfall_wall_ratio_baseline_compare_all",
                    "force_parametrizable_patches classifier_default make_simply_connected_topology",
                ),
            )
            for case_id, routes in ratio_baseline_cases:
                args = dialog._comparison_arguments(case_id)
                command = " ".join(args)
                self.assertIn(
                    "--geometry-variant oecd_nea_vattenfall_70_50_ratio_baseline",
                    command,
                )
                self.assertIn("--source-edge-lengths 10.5", command)
                self.assertIn("--target-mesh-size 5.25", command)
                self.assertIn(f"--routes {routes}", command)
                self.assertIn("oecd_nea_vattenfall_circular_tee_wall", command)

            length_cases = (
                ("oecd_nea_vattenfall_length_similarity_210_250", 210.0, 250.0),
                ("oecd_nea_vattenfall_length_similarity_420_500", 420.0, 500.0),
                ("oecd_nea_vattenfall_length_similarity_840_1000", 840.0, 1000.0),
                ("oecd_nea_vattenfall_length_similarity_1680_2000", 1680.0, 2000.0),
                ("oecd_nea_vattenfall_length_main_210_250", 210.0, 250.0),
                ("oecd_nea_vattenfall_length_main_420_250", 420.0, 250.0),
                ("oecd_nea_vattenfall_length_main_840_250", 840.0, 250.0),
                ("oecd_nea_vattenfall_length_main_1220_250", 1220.0, 250.0),
                ("oecd_nea_vattenfall_length_main_1680_250", 1680.0, 250.0),
                ("oecd_nea_vattenfall_length_main_2440_250", 2440.0, 250.0),
                ("oecd_nea_vattenfall_length_branch_1220_250", 1220.0, 250.0),
                ("oecd_nea_vattenfall_length_branch_1220_500", 1220.0, 500.0),
                ("oecd_nea_vattenfall_length_branch_1220_693", 1220.0, 693.0),
                ("oecd_nea_vattenfall_length_branch_1220_1000", 1220.0, 1000.0),
                ("oecd_nea_vattenfall_length_branch_1220_1386", 1220.0, 1386.0),
                ("oecd_nea_vattenfall_length_branch_1220_2000", 1220.0, 2000.0),
                ("oecd_nea_vattenfall_length_engineering_1220_693", 1220.0, 693.0),
            )
            for case_id, main_half, branch_length in length_cases:
                args = dialog._comparison_arguments(case_id)
                command = " ".join(args)
                self.assertIn("--geometry-variant oecd_nea_vattenfall_70_50_ratio_baseline", command)
                self.assertIn(f"--main-half-length {main_half}", command)
                self.assertIn(f"--branch-length {branch_length}", command)
                self.assertIn("--source-edge-lengths 10.5", command)
                self.assertIn("--target-mesh-size 5.25", command)
                self.assertIn("--routes force_parametrizable_patches classifier_default make_simply_connected_topology", command)
                self.assertIn("oecd_nea_vattenfall_circular_tee_wall", command)
            self.assertEqual(
                dialog.case_items["oecd_nea_vattenfall_length_similarity_420_500"].parent().text(0),
                "A. Similarity-preserving length sequence",
            )
            self.assertIn("Lmain,half/Rmain = 6.00", dialog.case_items["oecd_nea_vattenfall_length_similarity_420_500"].toolTip(0))
            self.assertIn("Lbranch/Rbranch = 10.00", dialog.case_items["oecd_nea_vattenfall_length_similarity_420_500"].toolTip(0))
            self.assertEqual(
                dialog.case_items["oecd_nea_vattenfall_length_similarity_420_500"].text(1),
                "420 / 500",
            )
            self.assertEqual(
                dialog.case_items["oecd_nea_vattenfall_length_similarity_420_500"].text(2),
                "6.00 / 10.00",
            )
            self.assertEqual(
                dialog.case_items["oecd_nea_vattenfall_length_engineering_1220_693"].text(2),
                "17.43 / 13.86",
            )
            self.assertEqual(
                dialog.case_items["oecd_nea_vattenfall_length_main_420_250"].parent().text(0),
                "B. Main-pipe length sequence — branch fixed at 250 mm",
            )
            self.assertEqual(
                dialog.case_items["oecd_nea_vattenfall_length_branch_1220_500"].parent().text(0),
                "C. Branch length sequence — main half-length fixed at 1220 mm",
            )
            self.assertEqual(
                dialog.case_items["oecd_nea_vattenfall_length_engineering_1220_693"].parent().text(0),
                "D. OECD/NEA–Vattenfall engineering reference",
            )
            for case_id, source_size, target_size in (
                ("oecd_nea_vattenfall_wall_coarse", "30.0", "15.0"),
                ("oecd_nea_vattenfall_wall_baseline", "20.0", "10.0"),
                ("oecd_nea_vattenfall_wall_fine", "15.0", "7.5"),
            ):
                args = dialog._comparison_arguments(case_id)
                command = " ".join(args)
                self.assertIn("--geometry-variant oecd_nea_vattenfall_70_50", command)
                self.assertIn(f"--source-edge-lengths {source_size}", command)
                self.assertIn(f"--target-mesh-size {target_size}", command)
                self.assertIn("oecd_nea_vattenfall_circular_tee_wall", command)
                self.assertIn(
                    "--routes force_parametrizable_patches classifier_default make_simply_connected_topology",
                    command,
                )
            for case_id, geometry_variant in (
                ("circular_tee_radius_10_9", "near_equal_radius_9"),
                ("circular_tee_radius_10_9_9", "near_equal_radius_9_9"),
                ("circular_tee_radius_10_10", "current_equal_radius_small_scale"),
            ):
                args = dialog._comparison_arguments(case_id)
                command = " ".join(args)
                self.assertIn(f"--geometry-variant {geometry_variant}", command)
                self.assertIn(
                    "--routes force_parametrizable_patches classifier_default make_simply_connected_topology",
                    command,
                )
        finally:
            dialog.close()
            hub.close()


if __name__ == "__main__":
    unittest.main()
