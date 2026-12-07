from __future__ import annotations

import hashlib
import importlib.util
import json
import math
import os
import shutil
import tempfile
import unittest
from contextlib import contextmanager
from pathlib import Path

ROOT = Path(__file__).resolve().parents[4]
RUNNER_PATH = (
    ROOT / "grid/stl_to_gmsh/3d/pipe_tee/circular_duct/"
    "automatic_tetrahedra/run_circular_tee_manual_stl_case.py"
)
SPEC = importlib.util.spec_from_file_location(
    "oneflow_circular_tee_manual_stl_runner", RUNNER_PATH
)
RUNNER = importlib.util.module_from_spec(SPEC)
assert SPEC.loader is not None
SPEC.loader.exec_module(RUNNER)


@contextmanager
def _case_directory():
    diagnostics = os.environ.get("ONEFLOW_GMSH_DIAGNOSTICS_DIR")
    if diagnostics:
        path = Path(diagnostics) / "circular-tee-manual-stl-route"
        if path.exists():
            shutil.rmtree(path)
        path.mkdir(parents=True, exist_ok=True)
        yield path
        return
    with tempfile.TemporaryDirectory() as temporary:
        yield Path(temporary)


class CircularTeeManualRemeshingTest(unittest.TestCase):
    @unittest.skipUnless(
        os.environ.get("ONEFLOW_RUN_GMSH_TESTS") == "1",
        "Set ONEFLOW_RUN_GMSH_TESTS=1 to run the circular Manual STL volume-mesh route",
    )
    def test_manual_stl_uses_parametrizable_wall_remeshing_before_volume_mesh(self):
        gmsh = shutil.which("gmsh") or shutil.which("gmsh.exe")
        if not gmsh:
            self.skipTest("Gmsh executable is unavailable")
        try:
            import gmsh as gmsh_api  # noqa: F401
        except ImportError:
            self.skipTest("Gmsh Python module is unavailable")

        from grid.stl_to_gmsh.converter import inspect_msh4
        from grid.stl_to_gmsh.remesh_sparse_surface import audit_stl_surface_topology

        with _case_directory() as case_root:
            mesh = RUNNER.run_case(
                case_root, gmsh, mesh_size=3.0, operating_mode="main_inlets"
            )
            geometry = json.loads(
                (case_root / "input" / "circular_tee_manual.geometry.json").read_text(
                    encoding="utf-8"
                )
            )
            self.assertEqual(geometry["units"], "mm")
            self.assertAlmostEqual(geometry["parameters"]["main_pipe_diameter"], 20.0)
            self.assertAlmostEqual(geometry["parameters"]["main_length"], 60.0)
            self.assertAlmostEqual(geometry["parameters"]["branch_pipe_diameter"], 16.0)
            self.assertAlmostEqual(geometry["parameters"]["branch_length_from_main_axis"], 40.0)

            route_report = json.loads(
                (case_root / "results" / "circular_tee.route-report.json").read_text(
                    encoding="utf-8"
                )
            )
            remeshing = route_report["surface_remeshing"]
            self.assertEqual(remeshing["region_surface_topology"], "preserve")
            self.assertEqual(remeshing["wall_remeshing_strategy"], "force_parametrizable_patches")
            # Keep the volume mesh intentionally coarse for this algorithm
            # validation: 1.5--3.0 mm, independently of the 0.75 mm wall mesh.
            self.assertAlmostEqual(remeshing["effective_volume_mesh_size_min"], 1.5)
            self.assertAlmostEqual(remeshing["effective_volume_mesh_size"], 3.0)
            wall = remeshing["wall_remeshing"]
            self.assertEqual(wall["status"], "PASS", wall)
            self.assertEqual(wall["length_units"], "mm")
            self.assertEqual(wall["analytic_geometry"]["units"], "mm")
            self.assertEqual(wall["source_wall_topology"]["boundary_component_count"], 3, wall)
            self.assertAlmostEqual(wall["analytic_geometry"]["main_radius"], 10.0)
            self.assertAlmostEqual(wall["analytic_geometry"]["branch_radius"], 8.0)
            self.assertGreater(wall["mesh_metrics"]["surface_triangle_count"], 0, wall)
            self.assertLess(wall["mesh_metrics"]["edge_length"]["median"], 1.5, wall)
            uniformity = wall["surface_uniformity_comparison"]
            self.assertEqual(
                uniformity["method"],
                "same STL triangle-edge statistics reader before and after remeshing",
            )
            for stage in ("source", "remeshed"):
                self.assertGreater(uniformity[stage]["triangle_count"], 0)
                cv = uniformity[stage]["edge_length"]["coefficient_of_variation"]
                self.assertTrue(math.isfinite(cv) and cv >= 0.0, uniformity)
            self.assertTrue(math.isfinite(uniformity["edge_length_cv_change"]))
            self.assertTrue(Path(wall["surface_stl"]).is_file())
            self.assertTrue(Path(wall["report"]).is_file())
            self.assertEqual(wall["wall_topology"]["boundary_component_count"], 3, wall)
            self.assertEqual(wall["wall_topology"]["nonmanifold_edge_count"], 0, wall)

            remesh_evidence = geometry["generator"]["surface_remeshing"]
            self.assertEqual(
                remesh_evidence["port_cap_reconstruction"],
                "gmsh_planar_triangulation_on_remeshed_wall_boundary",
            )
            self.assertEqual(
                remesh_evidence["orientation_policy"],
                "match_wall_boundary_then_positive_signed_volume",
            )
            self.assertGreater(remesh_evidence["closed_shell_signed_volume"], 0.0)
            shell = remeshing["wall_remeshing_artifacts"]["closed_shell_topology"]
            self.assertEqual(shell["boundary_edge_count"], 0, shell)
            self.assertEqual(shell["nonmanifold_edge_count"], 0, shell)
            self.assertEqual(shell["duplicate_triangle_count"], 0, shell)
            self.assertEqual(shell["face_component_count"], 1, shell)
            self.assertEqual(shell["euler_characteristic"], 2, shell)

            final_stl = case_root / "input" / "circular_tee_manual.stl"
            region_manifest = json.loads(
                (case_root / "input" / "region_manifest.json").read_text(
                    encoding="utf-8"
                )
            )
            self.assertEqual(
                set(region_manifest["regions"]), {"wall", "inflow", "outflow"}
            )
            self.assertEqual(len(region_manifest["subregions"]), 3)
            self.assertTrue(all(
                len(item["center"]) == 3
                and all(math.isfinite(value) for value in item["center"])
                for item in region_manifest["subregions"].values()
            ))
            self.assertTrue(all(
                item["triangle_count"] > 0
                for item in region_manifest["regions"].values()
            ))
            self.assertEqual(
                region_manifest["closed_surface_sha256"],
                hashlib.sha256(final_stl.read_bytes()).hexdigest(),
            )
            self.assertEqual(audit_stl_surface_topology(final_stl)["boundary_edge_count"], 0)

            summary = inspect_msh4(mesh)
            groups = {
                (item["dimension"], item["name"])
                for item in summary["physical_groups"]
            }
            self.assertEqual(groups, {
                (2, "wall"), (2, "inflow"), (2, "outflow"), (3, "fluid_domain"),
            })
            self.assertGreater(summary["tetrahedron_elements"], 0)
            self.assertGreater(summary["triangle_elements"], 0)


if __name__ == "__main__":
    unittest.main()
