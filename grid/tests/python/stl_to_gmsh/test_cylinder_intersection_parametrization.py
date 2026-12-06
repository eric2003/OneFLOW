from __future__ import annotations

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
                source_edge_lengths=(0.12,),
                target_mesh_size=0.03,
            )
            self._assert_remesh_report(report)
        else:
            with tempfile.TemporaryDirectory() as temporary:
                report = RUNNER.run_comparison(
                    Path(temporary),
                    source_edge_lengths=(0.12,),
                    target_mesh_size=0.03,
                )
                self._assert_remesh_report(report)

    def _assert_remesh_report(self, report):
        self.assertEqual(report["status"], "PASS", report)
        experiment = report["experiments"][0]
        refined = experiment["routes"]["make_simply_connected_topology"]
        self.assertEqual(refined["status"], "PASS", refined)
        metrics = refined["mesh_metrics"]
        self.assertGreaterEqual(metrics["surface_patch_count"], 2, metrics)
        self.assertGreater(metrics["surface_triangle_count"], experiment["source_wall_triangle_count"], metrics)
        self.assertGreater(metrics["triangle_quality"]["minimum"], 0.0, metrics)
        intersection = metrics["analytic_intersection_curve"]
        self.assertGreater(intersection["node_count"], 0, metrics)
        self.assertIsNotNone(intersection["maximum_deviation"], metrics)
        self.assertEqual(refined["wall_topology"]["boundary_component_count"], 3, refined)
        self.assertEqual(refined["wall_topology"]["nonmanifold_edge_count"], 0, refined)
        self.assertTrue(Path(refined["mesh"]).is_file(), refined)
        self.assertTrue(Path(refined["surface_stl"]).is_file(), refined)


if __name__ == "__main__":
    unittest.main()
