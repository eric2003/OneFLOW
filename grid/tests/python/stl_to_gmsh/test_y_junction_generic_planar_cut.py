"""Contract tests for Crawford Y-junction generic three-plane STL cutting."""

from __future__ import annotations

import importlib.util
from pathlib import Path
import sys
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

    def _build(self, configuration: str):
        domain = MODULE.build_flow_domain_model(
            self.benchmark, configuration, self.geometry
        )
        mapping = MODULE.build_flow_boundary_mapping(
            self.benchmark, configuration, domain
        )
        planes = MODULE.build_cut_planes(
            domain, mapping, self.geometry["diameter_mm"]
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

    def test_planes_are_inset_from_benchmark_end_planes_and_keep_junction_side(self) -> None:
        domain, _mapping, planes = self._build("dividing")
        inset = self.geometry["diameter_mm"] * MODULE.DEFAULT_CUT_INSET_DIAMETER_FACTOR
        for plane in planes:
            leg = domain["legs"][plane["name"]]
            expected_distance = leg["length_mm"] - inset
            actual_distance = sum(
                coordinate * direction
                for coordinate, direction in zip(plane["point"], leg["direction"])
            )
            self.assertAlmostEqual(actual_distance, expected_distance)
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

    def test_generic_route_preserves_discrete_surfaces_and_manual_stl_reuses_occ_route(self) -> None:
        source = RUNNER.read_text(encoding="utf-8")
        self.assertIn('region_surface_topology="classify_reparametrize"', source)
        self.assertNotIn('region_surface_topology="reparametrize_uniform"', source)
        self.assertIn("gmsh_algorithm_3d=10", source)

        manual_runner = RUNNER.parents[2] / "manual_stl/python/run_case.py"
        manual_source = manual_runner.read_text(encoding="utf-8")
        self.assertIn('route="manual_stl"', manual_source)
        self.assertIn("run_occ_to_stl = OCC_MODULE.run_case", manual_source)
        self.assertNotIn('region_surface_topology="reparametrize_uniform"', manual_source)

        occ_runner = RUNNER.parents[2] / "occ_to_stl/python/run_case.py"
        occ_source = occ_runner.read_text(encoding="utf-8")
        self.assertIn('region_surface_topology="preserve"', occ_source)

    def test_oblique_port_caps_are_accepted_by_classified_whole_shell_selector(self) -> None:
        converter_path = ROOT / "grid/stl_to_gmsh/converter.py"
        converter_spec = importlib.util.spec_from_file_location(
            "oneflow_converter_for_oblique_cap_test", converter_path
        )
        if converter_spec is None or converter_spec.loader is None:
            raise RuntimeError(f"Cannot load STL converter: {converter_path}")
        converter = importlib.util.module_from_spec(converter_spec)
        converter_spec.loader.exec_module(converter)

        # A triangular patch on a plane tilted 30 degrees around Z. Its
        # axis-aligned bounding box has non-zero extent in both X and Y;
        # planarity must be checked against the fitted plane, not an AABB axis.
        triangles = [
            ((-1.0, 0.0, 0.0), (0.0, 1.7320508075688772, 1.0),
             (1.0, 0.0, 0.0)),
        ]
        bbox, normal, deviation = converter._planar_patch_selector(
            triangles, 1.0e-6, "oblique_port"
        )
        self.assertAlmostEqual(abs(normal[2]), 0.8660254038, places=6)
        self.assertLessEqual(deviation, 1.0e-6)
        self.assertGreater(bbox[3] - bbox[0], 1.0)
        self.assertGreater(bbox[4] - bbox[1], 1.0)

        converter_source = converter_path.read_text(encoding="utf-8")
        self.assertIn('Physical Surface("{patch_name}")', converter_source)
        self.assertIn("set(named_subregions) != available_subregions", converter_source)

        warped = [
            ((-1.0, 0.0, 0.0), (0.0, 1.7320508075688772, 1.0),
             (1.0, 0.0, 0.0)),
            ((-1.0, 0.0, 0.0), (1.0, 0.0, 0.0),
             (0.0, -1.7320508075688772, -0.98)),
        ]
        with self.assertRaisesRegex(ValueError, "not planar"):
            converter._planar_patch_selector(warped, 1.0e-6, "warped_port")

    def test_runner_uses_blind_shared_cutter_and_independent_surface_validation(self) -> None:
        source = RUNNER.read_text(encoding="utf-8")
        self.assertIn('"grid.stl_import.cut_surface_cli"', source)
        self.assertIn("validate_surface_cut_artifacts(", source)
        self.assertIn("generate_volume_mesh(", source)
        self.assertIn('"surface_validation"', source)
        self.assertIn('"volume_mesh_generation"', source)


if __name__ == "__main__":
    unittest.main()
