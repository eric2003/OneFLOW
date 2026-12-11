from __future__ import annotations

import ast
import sys
import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch

ROOT = Path(__file__).resolve().parents[4]
ROUTE_DIRECTORY = (
    ROOT / "grid/stl_to_gmsh/3d/pipe_tee/circular_duct/"
    "automatic_tetrahedra"
)
if str(ROUTE_DIRECTORY) not in sys.path:
    sys.path.insert(0, str(ROUTE_DIRECTORY))

import route_validation


class CircularTeeRouteValidationTest(unittest.TestCase):
    def setUp(self):
        self.native_groups = {
            "main_left_branch_inlets": {
                (2, "wall"), (2, "main_left_inflow"),
                (2, "branch_inflow"), (2, "main_right_outflow"),
                (3, "fluid_domain"),
            },
            "main_inlets": {
                (2, "wall"), (2, "main_left_inflow"),
                (2, "main_right_inflow"), (2, "branch_outflow"),
                (3, "fluid_domain"),
            },
            "branch_inlet": {
                (2, "wall"), (2, "main_left_outflow"),
                (2, "main_right_outflow"), (2, "branch_inflow"),
                (3, "fluid_domain"),
            },
        }

    def summary(self, groups):
        return {
            "physical_groups": [
                {"dimension": dimension, "name": name, "element_count": 4}
                for dimension, name in groups
            ],
            "triangle_elements": 12,
            "tetrahedron_elements": 24,
        }

    def test_validator_imports_only_shared_contract_and_msh_reader(self):
        source = (ROUTE_DIRECTORY / "route_validation.py").read_text(encoding="utf-8")
        tree = ast.parse(source)
        imported_modules = {
            node.module for node in ast.walk(tree)
            if isinstance(node, ast.ImportFrom)
        }
        self.assertEqual(
            imported_modules,
            {
                "__future__",
                "pathlib",
                "grid.stl_to_gmsh.converter",
                "grid.stl_to_gmsh.pipe_tee_surface_regions",
            },
        )

    def test_native_route_checks_all_operating_modes(self):
        with tempfile.TemporaryDirectory() as temporary:
            mesh = Path(temporary) / "native.msh"
            mesh.write_bytes(b"msh4")
            for mode, groups in self.native_groups.items():
                with self.subTest(mode=mode), patch.object(
                    route_validation, "inspect_msh4", return_value=self.summary(groups)
                ):
                    result = route_validation.validate_mesh(mesh, "occ_native", mode)
                    self.assertEqual(result["tetrahedron_elements"], 24)

    def test_stl_routes_require_common_aggregate_groups(self):
        with tempfile.TemporaryDirectory() as temporary:
            mesh = Path(temporary) / "surface.msh"
            mesh.write_bytes(b"msh4")
            with patch.object(
                route_validation,
                "inspect_msh4",
                return_value=self.summary(route_validation.EXPECTED_STL_GROUPS),
            ):
                for route in ("occ_to_stl", "manual_stl", "generic_planar_cut"):
                    with self.subTest(route=route):
                        route_validation.validate_mesh(
                            mesh, route, "main_left_branch_inlets"
                        )

    def test_rejects_empty_groups_and_missing_volume_elements(self):
        with tempfile.TemporaryDirectory() as temporary:
            mesh = Path(temporary) / "native.msh"
            mesh.write_bytes(b"msh4")
            groups = self.native_groups["main_left_branch_inlets"]
            empty_summary = self.summary(groups)
            empty_summary["physical_groups"][0]["element_count"] = 0
            with patch.object(
                route_validation, "inspect_msh4", return_value=empty_summary
            ):
                with self.assertRaisesRegex(RuntimeError, "empty Physical Groups"):
                    route_validation.validate_mesh(
                        mesh, "occ_native", "main_left_branch_inlets"
                    )

            no_tets = self.summary(groups)
            no_tets["tetrahedron_elements"] = 0
            with patch.object(
                route_validation, "inspect_msh4", return_value=no_tets
            ):
                with self.assertRaisesRegex(RuntimeError, "TETRA_4"):
                    route_validation.validate_mesh(
                        mesh, "occ_native", "main_left_branch_inlets"
                    )


if __name__ == "__main__":
    unittest.main()
