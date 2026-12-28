"""Contract tests for Crawford Y-junction generic three-plane STL cutting."""

from __future__ import annotations

import importlib.util
import json
import math
import os
from pathlib import Path
import sys
import tempfile
import unittest

sys.dont_write_bytecode = True

ROOT = Path(__file__).resolve().parents[4]
RUNNER = (
    ROOT
    / "grid/stl_to_gmsh/3d/pipe_y_junction/crawford_2005/automatic_tetrahedra"
    / "generic_planar_cut/python/run_case.py"
)
SPEC = importlib.util.spec_from_file_location("y_junction_generic_planar_cut", RUNNER)
if SPEC is None or SPEC.loader is None:
    raise RuntimeError(f"Cannot load Y-junction Generic Planar Cut runner: {RUNNER}")
MODULE = importlib.util.module_from_spec(SPEC)
SPEC.loader.exec_module(MODULE)


class YJunctionGenericPlanarCutTest(unittest.TestCase):
    @classmethod
    def setUpClass(cls) -> None:
        cls.benchmark = MODULE.load_benchmark()
        cls.geometry = MODULE.build_junction_geometry_model(cls.benchmark)

    def _build(self, configuration: str, inset_diameter_factor: float = MODULE.DEFAULT_CUT_INSET_DIAMETER_FACTOR):
        domain = MODULE.build_flow_domain_model(
            self.benchmark, configuration, self.geometry
        )
        mapping = MODULE.build_flow_boundary_mapping(
            self.benchmark, configuration, domain
        )
        planes = MODULE.build_cut_planes(
            domain, mapping, self.geometry["diameter_mm"], inset_diameter_factor
        )
        return domain, mapping, planes

    def test_dividing_preserves_one_inlet_and_two_outlets_by_port_identity(self) -> None:
        _domain, mapping, planes = self._build("dividing")
        self.assertEqual(
            mapping["port_boundary_roles"],
            {"leg_1": "outflow", "leg_2": "outflow", "leg_3": "inflow"},
        )
        self.assertEqual([plane["name"] for plane in planes], list(MODULE.LEG_IDS))
        self.assertEqual(
            [plane["boundary"]["parent_region"] for plane in planes],
            ["outflow", "outflow", "inflow"],
        )

    def test_combining_preserves_two_inlets_and_one_outlet_by_port_identity(self) -> None:
        _domain, mapping, planes = self._build("combining")
        self.assertEqual(
            mapping["port_boundary_roles"],
            {"leg_1": "inflow", "leg_2": "inflow", "leg_3": "outflow"},
        )
        self.assertEqual(
            [plane["boundary"]["parent_region"] for plane in planes],
            ["inflow", "inflow", "outflow"],
        )

    def test_zero_inset_degenerate_cut_planes_coincide_with_benchmark_end_planes(self) -> None:
        self.assertEqual(MODULE.DEFAULT_CUT_INSET_DIAMETER_FACTOR, 0.5)
        for configuration in ("dividing", "combining"):
            domain, _mapping, planes = self._build(configuration, inset_diameter_factor=0.0)
            for plane in planes:
                leg = domain["legs"][plane["name"]]
                expected_endpoint = leg["endpoint_mm"]
                self.assertEqual(plane["point"], list(expected_endpoint))
                actual_distance = sum(
                    coordinate * direction
                    for coordinate, direction in zip(plane["point"], leg["direction"])
                )
                self.assertAlmostEqual(actual_distance, leg["length_mm"])
                self.assertEqual(plane["normal"], list(leg["direction"]))
                self.assertFalse(plane["keep_positive"])

    def test_rejects_partial_port_role_mapping(self) -> None:
        domain, mapping, _planes = self._build("dividing")
        incomplete = dict(mapping)
        incomplete["port_boundary_roles"] = {"leg_1": "outflow"}
        with self.assertRaisesRegex(ValueError, "every geometric port exactly once"):
            MODULE.build_cut_planes(
                domain, incomplete, self.geometry["diameter_mm"]
            )

    def test_generic_route_uses_oblique_safe_uniform_patch_remeshing_and_manual_stl_reuses_occ_route(self) -> None:
        self.assertEqual(MODULE.VOLUME_SURFACE_TOPOLOGY, "classify_reparametrize")

        manual_runner = RUNNER.parents[2] / "manual_stl/python/run_case.py"
        manual_source = manual_runner.read_text(encoding="utf-8")
        self.assertIn('route="manual_stl"', manual_source)
        self.assertIn("run_occ_to_stl = OCC_MODULE.run_case", manual_source)
        self.assertNotIn('region_surface_topology="reparametrize_uniform"', manual_source)

        occ_runner = RUNNER.parents[2] / "occ_to_stl/python/run_case.py"
        occ_source = occ_runner.read_text(encoding="utf-8")
        self.assertIn('region_surface_topology="preserve"', occ_source)

    def test_oblique_port_patch_plane_detection_is_orientation_independent(self) -> None:
        from grid.stl_to_gmsh.converter import _planar_patch_selector, Stl2DError

        # The four points lie on z = x + y: the port plane is deliberately
        # oblique to all three coordinate axes.
        points = (
            (0.0, 0.0, 0.0),
            (1.0, 0.0, 1.0),
            (0.0, 1.0, 1.0),
            (1.0, 1.0, 2.0),
        )
        triangles = [
            (points[0], points[1], points[2]),
            (points[1], points[3], points[2]),
        ]
        tolerance = 1.0e-8
        bbox, normal, maximum_deviation = _planar_patch_selector(
            triangles, tolerance, "oblique_port"
        )

        inverse_sqrt_three = 1.0 / math.sqrt(3.0)
        expected_normal = (-inverse_sqrt_three, -inverse_sqrt_three, inverse_sqrt_three)
        alignment = abs(sum(a * b for a, b in zip(normal, expected_normal)))
        self.assertAlmostEqual(alignment, 1.0, places=12)
        self.assertLessEqual(maximum_deviation, tolerance)
        self.assertEqual(
            bbox,
            (
                -tolerance, -tolerance, -tolerance,
                1.0 + tolerance, 1.0 + tolerance, 2.0 + tolerance,
            ),
        )

        non_planar = [
            triangles[0],
            (points[1], points[3], (0.0, 1.0, 1.2)),
        ]
        with self.assertRaisesRegex(Stl2DError, "not planar"):
            _planar_patch_selector(non_planar, tolerance, "non_planar_port")

    def test_runner_uses_blind_shared_cutter_and_independent_surface_validation(self) -> None:
        source = RUNNER.read_text(encoding="utf-8")
        self.assertIn('"grid.stl_import.cut_surface_cli"', source)
        self.assertIn("validate_surface_cut_artifacts(", source)
        self.assertIn("generate_volume_mesh(", source)
        self.assertIn('"surface_validation"', source)
        self.assertIn('"volume_mesh_generation"', source)


    @unittest.skipUnless(
        os.environ.get("ONEFLOW_RUN_GMSH_TESTS") == "1",
        "set ONEFLOW_RUN_GMSH_TESTS=1 to run the Gmsh integration route",
    )
    def test_gmsh_generates_dividing_and_combining_generic_planar_cut_meshes(self) -> None:
        diagnostics = os.environ.get("ONEFLOW_GMSH_DIAGNOSTICS_DIR")
        if diagnostics:
            workspace_root = Path(diagnostics) / "crawford_y_junction_generic_planar_cut"
            workspace_root.mkdir(parents=True, exist_ok=True)
            self._run_generic_gmsh_modes(workspace_root)
        else:
            with tempfile.TemporaryDirectory(prefix="oneflow-y-junction-generic-") as directory:
                self._run_generic_gmsh_modes(Path(directory))

    def _run_generic_gmsh_modes(self, workspace_root: Path) -> None:
        for configuration in ("dividing", "combining"):
            case_workspace = workspace_root / configuration
            mesh = MODULE.run_case(
                case_workspace,
                gmsh="gmsh",
                flow_configuration=configuration,
                cut_inset_diameter_factor=0.0,  # Explicit degenerate geometry test only.
                timeout_seconds=120.0,
            )
            self.assertTrue(mesh.is_file(), f"{configuration} MSH output is missing")
            stem = f"crawford_2005_y_junction_{configuration}.generic_planar_cut"
            report_path = case_workspace / "results" / f"{stem}.route-report.json"
            self.assertTrue(report_path.is_file(), f"{configuration} route report is missing")
            report = json.loads(report_path.read_text(encoding="utf-8"))
            self.assertIs(report.get("validated"), True)
            self.assertEqual(
                set(report["cut_caps"]),
                {
                    f"{port}_{role}"
                    for port, role in report["port_boundary_roles"].items()
                },
                f"{configuration} must report all three independently cut port caps",
            )
            for port, cap in report["cut_caps"].items():
                self.assertIs(
                    cap.get("reused_from_source"), False,
                    f"{configuration} {port} must not reuse its coincident source end cap",
                )
                self.assertIs(
                    cap.get("generated"), True,
                    f"{configuration} {port} must be regenerated by the real cut",
                )
            self.assertGreater(
                int(report["mesh_summary"].get("tetrahedron_elements", 0)), 0
            )
            expected_groups = {
                "wall",
                "fluid_domain",
                *(
                    f"{port}_{role}"
                    for port, role in report["port_boundary_roles"].items()
                ),
            }
            actual_groups = {
                item["name"] for item in report["mesh_summary"]["physical_groups"]
            }
            self.assertEqual(actual_groups, expected_groups)



if __name__ == "__main__":
    unittest.main()
