from __future__ import annotations

import json
import importlib.util
import os
import shutil
import tempfile
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[4]
RUNNER_PATH = (
    ROOT / "grid/stl_to_gmsh/3d/pipe_tee/circular_duct/parametrization/"
    "compare_cylinder_intersection.py"
)
SPEC = importlib.util.spec_from_file_location(
    "oneflow_cylinder_intersection_parametrization", RUNNER_PATH
)
RUNNER = importlib.util.module_from_spec(SPEC)
SPEC.loader.exec_module(RUNNER)


class CylinderIntersectionParametrizationTest(unittest.TestCase):
    def test_known_good_baseline_and_candidate_routes_are_explicit(self):
        self.assertEqual(
            RUNNER.ROUTE_CHOICES,
            (
                "force_parametrizable_patches",
                "classifier_default",
                "make_simply_connected_topology",
            ),
        )
        with tempfile.TemporaryDirectory() as temporary:
            with self.assertRaisesRegex(ValueError, "unknown routes"):
                RUNNER.run_comparison(
                    Path(temporary),
                    source_edge_lengths=(1.5,),
                    target_mesh_size=0.75,
                    routes=("unknown_route",),
                )

    def test_historical_equal_radius_source_stl_is_generated_with_three_clean_ports(self):
        generator = RUNNER._load_generator("historical_equal_radius")
        from grid.stl_to_gmsh.remesh_sparse_surface import audit_stl_surface_topology

        with tempfile.TemporaryDirectory() as temporary:
            generated = generator.generate_surface(
                Path(temporary) / "historical-equal-radius",
                0.12,
                "main_left_branch_inlets",
            )
            geometry = json.loads(
                generated["geometry_manifest"].read_text(encoding="utf-8")
            )
            self.assertEqual(generator.MAIN_RADIUS, 0.5)
            self.assertEqual(generator.BRANCH_RADIUS, 0.5)
            self.assertEqual(generator.MAIN_HALF_LENGTH, 2.0)
            self.assertEqual(generator.BRANCH_LENGTH, 2.5)
            self.assertEqual(geometry["units"], "m")
            self.assertEqual(geometry["parameters"]["main_pipe_diameter"], 1.0)
            self.assertEqual(geometry["parameters"]["branch_pipe_diameter"], 1.0)
            self.assertEqual(geometry["parameters"]["main_length"], 4.0)
            self.assertEqual(geometry["parameters"]["branch_end_plane_z"], 2.5)
            self.assertEqual(
                geometry["generator"]["surface_method"],
                "analytic_cylinder_intersection_parametric_triangulation",
            )
            wall_stl = generated["stl"].with_name("circular_tee_manual.wall.stl")
            topology = audit_stl_surface_topology(wall_stl)
            self.assertEqual(topology["face_component_count"], 1, topology)
            self.assertEqual(topology["boundary_component_count"], 3, topology)
            self.assertEqual(topology["nonmanifold_edge_count"], 0, topology)
            self.assertTrue(topology["boundary_is_closed_loops"], topology)

    def test_historical_equal_radius_geometry_is_a_first_class_variant(self):
        self.assertEqual(
            RUNNER.GEOMETRY_VARIANT_CHOICES,
            (
                "current_unequal_radius",
                "near_equal_radius_9",
                "near_equal_radius_9_9",
                "current_equal_radius_small_scale",
                "oecd_nea_vattenfall_70_50_ratio_baseline",
                "oecd_nea_vattenfall_70_50",
                "historical_equal_radius",
            ),
        )
        self.assertEqual(
            RUNNER.SMALL_SCALE_GEOMETRY_VARIANTS,
            {
                "current_unequal_radius": (10.0, 8.0),
                "near_equal_radius_9": (10.0, 9.0),
                "near_equal_radius_9_9": (10.0, 9.9),
                "current_equal_radius_small_scale": (10.0, 10.0),
            },
        )

    def test_small_scale_radius_ratio_source_stls_preserve_three_port_loops(self):
        from grid.stl_to_gmsh.remesh_sparse_surface import audit_stl_surface_topology

        for variant, (main_radius, branch_radius) in RUNNER.SMALL_SCALE_GEOMETRY_VARIANTS.items():
            with self.subTest(variant=variant), tempfile.TemporaryDirectory() as temporary:
                generator = RUNNER._load_generator(variant)
                generator.MAIN_RADIUS = main_radius
                generator.BRANCH_RADIUS = branch_radius
                generated = generator.generate_surface(
                    Path(temporary) / "source",
                    1.5,
                    "main_left_branch_inlets",
                    validate_closed_shell=False,
                )
                self.assertEqual(generator.MAIN_RADIUS, main_radius)
                self.assertEqual(generator.BRANCH_RADIUS, branch_radius)
                self.assertAlmostEqual(
                    generator.BRANCH_RADIUS / generator.MAIN_RADIUS,
                    branch_radius / main_radius,
                )
                wall_stl = generated["stl"].with_name("circular_tee_manual.wall.stl")
                topology = audit_stl_surface_topology(wall_stl)
                self.assertEqual(topology["face_component_count"], 1, topology)
                self.assertEqual(topology["boundary_component_count"], 3, topology)
                self.assertEqual(topology["nonmanifold_edge_count"], 0, topology)
                self.assertTrue(topology["boundary_is_closed_loops"], topology)

    @unittest.skipUnless(
        os.environ.get("ONEFLOW_RUN_GMSH_TESTS") == "1",
        "Set ONEFLOW_RUN_GMSH_TESTS=1 to run the historical Gmsh baseline",
    )
    def test_historical_equal_radius_known_good_baseline_remains_runnable(self):
        try:
            import gmsh  # noqa: F401
        except ImportError:
            self.skipTest("Gmsh Python module is unavailable")

        with tempfile.TemporaryDirectory() as temporary:
            report = RUNNER.run_comparison(
                Path(temporary),
                geometry_variant="historical_equal_radius",
                routes=("force_parametrizable_patches",),
            )
            self.assertEqual(report["geometry_variant"], "historical_equal_radius")
            self.assertEqual(report["analytic_geometry"]["main_radius"], 0.5)
            self.assertEqual(report["analytic_geometry"]["branch_radius"], 0.5)
            self.assertEqual(report["source_edge_lengths"], [0.12])
            self.assertEqual(report["target_mesh_size"], 0.03)
            self.assertEqual(report["length_units"], "m")
            self.assertEqual(report["analytic_geometry"]["units"], "m")
            historical_route = report["experiments"][0]["routes"]["force_parametrizable_patches"]
            self.assertEqual(historical_route["length_units"], "m")
            self.assertEqual(historical_route["analytic_geometry"]["units"], "m")
            self.assertEqual(report["baseline_status"], "PASS", report)
            self._assert_remesh_report(report)

    @unittest.skipUnless(
        os.environ.get("ONEFLOW_RUN_GMSH_TESTS") == "1",
        "Set ONEFLOW_RUN_GMSH_TESTS=1 to run the Gmsh surface-reparametrization experiment",
    )
    def test_gmsh_reparametrizes_and_refines_cylinder_intersection_wall(self):
        try:
            import gmsh  # noqa: F401
        except ImportError:
            self.skipTest("Gmsh Python module is unavailable")

        artifact_root = os.environ.get("ONEFLOW_GMSH_DIAGNOSTICS_DIR")
        if artifact_root:
            output = Path(artifact_root) / "circular-tee-parametrization"
            if output.exists():
                shutil.rmtree(output)
            output.mkdir(parents=True, exist_ok=True)
            report = RUNNER.run_comparison(
                output,
                source_edge_lengths=(1.5,),
                target_mesh_size=0.75,
            )
            self.assertEqual(report["geometry_variant"], "current_unequal_radius")
            self.assertEqual(report["length_units"], "mm")
            self._assert_remesh_report(report)
        else:
            with tempfile.TemporaryDirectory() as temporary:
                report = RUNNER.run_comparison(
                    Path(temporary),
                    source_edge_lengths=(1.5,),
                    target_mesh_size=0.75,
                )
                self._assert_remesh_report(report)

    @unittest.skipUnless(
        os.environ.get("ONEFLOW_RUN_GMSH_TESTS") == "1",
        "Set ONEFLOW_RUN_GMSH_TESTS=1 to run the radius-ratio Gmsh sweep",
    )
    def test_gmsh_radius_ratio_sweep_runs_all_remeshing_routes(self):
        try:
            import gmsh  # noqa: F401
        except ImportError:
            self.skipTest("Gmsh Python module is unavailable")

        artifact_root = os.environ.get("ONEFLOW_GMSH_DIAGNOSTICS_DIR")
        if artifact_root:
            root = Path(artifact_root) / "circular-tee-radius-ratio-sweep"
        else:
            temporary = tempfile.TemporaryDirectory()
            self.addCleanup(temporary.cleanup)
            root = Path(temporary.name)
        for variant in (
            "near_equal_radius_9",
            "near_equal_radius_9_9",
            "current_equal_radius_small_scale",
        ):
            with self.subTest(variant=variant):
                report = RUNNER.run_comparison(
                    root / variant,
                    source_edge_lengths=(1.5,),
                    target_mesh_size=0.75,
                    geometry_variant=variant,
                )
                self.assertEqual(report["geometry_variant"], variant)
                self.assertEqual(
                    set(report["experiments"][0]["routes"]),
                    set(RUNNER.ROUTE_CHOICES),
                )
                baseline = report["experiments"][0]["routes"][
                    "force_parametrizable_patches"
                ]
                self.assertEqual(
                    report["baseline_status"], "PASS",
                    {"variant": variant, "report": report},
                )
                self.assertEqual(baseline["status"], "PASS", baseline)

    def _assert_remesh_report(self, report):
        self.assertEqual(report["status"], "PASS", report)
        self.assertEqual(report["baseline_status"], "PASS", report)
        summary_path = Path(report["summary_report"])
        self.assertTrue(summary_path.is_file(), report)
        summary_text = summary_path.read_text(encoding="utf-8")
        self.assertIn("Edge CV", summary_text)
        self.assertIn("force_parametrizable_patches", summary_text)
        experiment = report["experiments"][0]
        refined = experiment["routes"]["force_parametrizable_patches"]
        self.assertEqual(refined["status"], "PASS", refined)
        metrics = refined["mesh_metrics"]
        self.assertGreaterEqual(metrics["surface_patch_count"], 1, metrics)
        self.assertGreater(metrics["surface_triangle_count"], 0, metrics)
        self.assertGreater(metrics["triangle_quality"]["minimum"], 0.0, metrics)
        if report["geometry_variant"] == "historical_equal_radius":
            # The protected historical reference retains its original strict
            # regression expectations. Do not impose them on other geometries.
            self.assertGreaterEqual(metrics["surface_patch_count"], 2, metrics)
            self.assertGreater(
                metrics["surface_triangle_count"],
                experiment["source_wall_triangle_count"],
                metrics,
            )
            intersection = metrics["analytic_intersection_curve"]
            self.assertGreater(intersection["node_count"], 0, metrics)
            self.assertIsNotNone(intersection["maximum_deviation"], metrics)
        else:
            # A lower triangle count is acceptable when edge lengths become
            # more uniform; analytic intersection-node recovery is diagnostic.
            uniformity = refined["surface_uniformity_comparison"]
            source_cv = uniformity["source"]["edge_length"]["coefficient_of_variation"]
            remeshed_cv = uniformity["remeshed"]["edge_length"]["coefficient_of_variation"]
            self.assertLess(remeshed_cv, source_cv, uniformity)
        self.assertEqual(refined["wall_topology"]["boundary_component_count"], 3, refined)
        self.assertEqual(refined["wall_topology"]["nonmanifold_edge_count"], 0, refined)
        self.assertEqual(refined["wall_topology"]["duplicate_triangle_count"], 0, refined)
        self.assertTrue(refined["wall_topology"]["boundary_is_closed_loops"], refined)
        self.assertTrue(Path(refined["mesh"]).is_file(), refined)
        self.assertTrue(Path(refined["surface_stl"]).is_file(), refined)


if __name__ == "__main__":
    unittest.main()
