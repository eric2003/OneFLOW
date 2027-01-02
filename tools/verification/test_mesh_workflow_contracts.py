"""Pure-Python contracts for the Mesh-to-CFD workflow graph and catalog."""

from __future__ import annotations

import unittest
from pathlib import Path

from tools.implementation_status import implementation_status_issues
from tools.mesh_cases import load_repository_catalog
from tools.oneflow_gui.mesh_validation import (
    _mesh_validation_stage_results,
    build_mesh_validation_cases,
    mesh_case_groups,
    mesh_case_implementation_options,
    mesh_case_lifecycle_summary,
)
from tools.oneflow_gui.workflow_graph_runner import (
    CaseExecutionResult,
    WorkflowGraphRunResult,
)


REPOSITORY_ROOT = Path(__file__).resolve().parents[2]
CFD_TEMPLATE = "laminar_flat_plate"
Y_JUNCTION_FAMILY = "pipe_y_junction"
Y_JUNCTION_VARIANT = "crawford_2005_60_degree"


class MeshWorkflowContractTest(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.catalog = load_repository_catalog(REPOSITORY_ROOT)
        cls.entries = [
            *cls.catalog.get("cases", []),
            *cls.catalog.get("mesh_validation_inputs", []),
        ]

    def _entry(self, case_id):
        return next(item for item in self.entries if item.get("id") == case_id)

    def _y_junction_routes(self):
        return [
            item for item in self.entries
            if item.get("benchmark_family") == Y_JUNCTION_FAMILY
            and item.get("geometry_variant") == Y_JUNCTION_VARIANT
            and item.get("group") == "STL to Gmsh"
        ]

    def test_selected_case_builds_complete_mesh_to_cfd_handoff(self):
        steps = build_mesh_validation_cases(
            REPOSITORY_ROOT, "stl_to_gmsh_square", CFD_TEMPLATE,
        )
        self.assertEqual(
            [step["id"] for step in steps],
            ["stl_to_gmsh", "gmsh_to_cgns", "cgns_to_oneflow", "oneflow_cfd_solve"],
        )
        self.assertEqual(steps[0]["outputs"][0]["id"], "gmsh_mesh")
        self.assertEqual(steps[0]["outputs"][0]["path"], "results/square.msh")
        self.assertEqual(steps[1]["depends_on"], ["stl_to_gmsh"])
        self.assertEqual(steps[1]["inputs"][0]["artifact"], "gmsh_mesh")
        self.assertEqual(steps[1]["outputs"][0]["id"], "cgns_mesh")
        self.assertEqual(steps[2]["depends_on"], ["gmsh_to_cgns"])
        self.assertEqual(steps[2]["inputs"][0]["artifact"], "cgns_mesh")
        self.assertEqual(
            {item["id"] for item in steps[2]["outputs"]},
            {"oneflow_grid", "bc_region_map", "grid_info"},
        )
        self.assertEqual(steps[3]["depends_on"], ["cgns_to_oneflow"])
        self.assertEqual(
            {item["artifact"] for item in steps[3]["inputs"]},
            {"oneflow_grid", "bc_region_map"},
        )

    def test_graph_outcomes_map_to_shared_report_states(self):
        result = WorkflowGraphRunResult("failed", (
            CaseExecutionResult("stl_to_gmsh", "succeeded", "MSH generated."),
            CaseExecutionResult("gmsh_to_cgns", "failed", "CGNS writer failed."),
            CaseExecutionResult("cgns_to_oneflow", "skipped", "Blocked."),
        ))
        stages = _mesh_validation_stage_results(result)
        self.assertEqual(stages["mesh_generation"]["status"], "PASS")
        self.assertEqual(stages["gmsh_to_cgns"]["status"], "FAIL")
        self.assertEqual(stages["cgns_to_oneflow"]["status"], "NOT_RUN")
        self.assertEqual(stages["cfd_smoke"]["status"], "NOT_RUN")
        self.assertEqual(stages["mesh_quality"]["status"], "NOT_CHECKED")
        self.assertEqual(stages["cfd_accuracy"]["status"], "NOT_CHECKED")

    def test_crawford_routes_are_catalogued_in_route_order_for_each_language(self):
        routes = self._y_junction_routes()
        self.assertEqual(
            [item.get("geometry_source") for item in routes],
            ["occ_native", "occ_to_stl", "manual_stl", "generic_planar_cut"],
        )
        grouped = dict(
            (case_id, title)
            for dimension, cases in mesh_case_groups(REPOSITORY_ROOT)
            if dimension == "3D"
            for case_id, title in cases
        )
        displayed_ids = tuple(
            case_id for case_id in grouped
            if any(item["id"] == case_id for item in routes)
        )
        self.assertEqual(displayed_ids, tuple(item["id"] for item in routes))
        self.assertIn("OCC Native", grouped[displayed_ids[0]])
        self.assertNotIn("Dividing + Combining", grouped[displayed_ids[0]])

        expected_ids = {"python_reference", "hybrid", "native_cpp_geometry"}
        for route in routes:
            implementations = route["execution"]["implementations"]
            by_id = {item["id"]: item for item in implementations}
            self.assertEqual(set(by_id), expected_ids)
            for implementation in implementations:
                self.assertEqual(
                    implementation_status_issues(
                        implementation, f'{route["id"]}/{implementation["id"]}'
                    ),
                    (),
                )
            self.assertEqual(by_id["python_reference"]["implementation_status"], "Implemented")
            self.assertIn(
                by_id["python_reference"]["verification_status"],
                {"Not Assessed", "Not Verified", "Verified"},
            )
            for implementation_id in ("hybrid", "native_cpp_geometry"):
                implementation = by_id[implementation_id]
                generic_cut = route.get("geometry_source") == "generic_planar_cut"
                implemented = (
                    (implementation_id == "native_cpp_geometry" and generic_cut)
                    or (implementation_id == "hybrid" and generic_cut)
                )
                expected_status = "Implemented" if implemented else "Not Implemented"
                expected_verification = (
                    "Verified" if implementation_id in {"native_cpp_geometry", "hybrid"} and generic_cut
                    else "Not Applicable"
                )
                self.assertEqual(
                    implementation["implementation_status"], expected_status
                )
                self.assertEqual(
                    implementation["verification_status"], expected_verification
                )
                self.assertEqual(bool(implementation.get("script")), implemented)
                self.assertFalse(implementation.get("command"))
                if implementation_id == "hybrid" and generic_cut:
                    self.assertEqual(
                        implementation["geometry_executable_argument"],
                        "--geometry-executable",
                    )
                    self.assertIn(
                        "https://github.com/eric2003/OneFLOW/actions/runs/53267355969",
                        implementation["verification_evidence"],
                    )
                    self.assertIn(
                        "https://github.com/eric2003/OneFLOW/actions/runs/53267355888",
                        implementation["verification_evidence"],
                    )

        generic_case = next(item for item in routes if item.get("geometry_source") == "generic_planar_cut")
        options = {
            identifier: label
            for identifier, label, _default in mesh_case_implementation_options(
                REPOSITORY_ROOT, generic_case["id"]
            )
        }
        self.assertIn("hybrid", options)
        self.assertIn("Verified", options["hybrid"])
        self.assertNotIn("Not Implemented", options["hybrid"])
        occ_native_case = next(
            item for item in routes if item.get("geometry_source") == "occ_native"
        )
        occ_native_options = {
            identifier: label
            for identifier, label, _default in mesh_case_implementation_options(
                REPOSITORY_ROOT, occ_native_case["id"]
            )
        }
        self.assertIn("hybrid", occ_native_options)
        self.assertIn("Not Implemented", occ_native_options["hybrid"])

    def test_crawford_manual_stl_uses_shared_graph_for_both_flow_roles(self):
        case_id = next(
            item["id"] for item in self._y_junction_routes()
            if item.get("geometry_source") == "manual_stl"
        )
        expected_meshes = {
            "dividing": "results/crawford_2005_y_junction_dividing.manual_stl.msh",
            "combining": "results/crawford_2005_y_junction_combining.manual_stl.msh",
        }
        for flow_configuration, mesh_path in expected_meshes.items():
            with self.subTest(flow_configuration=flow_configuration):
                steps = build_mesh_validation_cases(
                    REPOSITORY_ROOT, case_id, CFD_TEMPLATE,
                    implementation_id="python_reference",
                    flow_configuration=flow_configuration,
                )
                self.assertEqual(
                    [step["id"] for step in steps],
                    ["stl_to_gmsh", "gmsh_to_cgns", "cgns_to_oneflow", "oneflow_cfd_solve"],
                )
                self.assertEqual(steps[0]["outputs"][0]["path"], mesh_path)
                self.assertEqual(steps[1]["inputs"][0]["artifact"], "gmsh_mesh")
                self.assertEqual(steps[2]["inputs"][0]["artifact"], "cgns_mesh")
                self.assertEqual(steps[3]["inputs"][0]["artifact"], "oneflow_grid")

        lifecycle = mesh_case_lifecycle_summary(REPOSITORY_ROOT, case_id)
        self.assertEqual(
            lifecycle["verification_stages"],
            ["geometry", "volume_mesh", "msh_to_cgns", "oneflow_ingestion", "cfd_smoke"],
        )

    def test_crawford_occ_to_stl_uses_route_specific_mesh_artifact_for_both_modes(self):
        case_id = next(
            item["id"] for item in self._y_junction_routes()
            if item.get("geometry_source") == "occ_to_stl"
        )
        expected_meshes = {
            "dividing": "results/crawford_2005_y_junction_dividing.occ_to_stl.msh",
            "combining": "results/crawford_2005_y_junction_combining.occ_to_stl.msh",
        }
        for flow_configuration, mesh_path in expected_meshes.items():
            with self.subTest(flow_configuration=flow_configuration):
                steps = build_mesh_validation_cases(
                    REPOSITORY_ROOT, case_id, CFD_TEMPLATE,
                    implementation_id="python_reference",
                    flow_configuration=flow_configuration,
                )
                self.assertEqual(steps[0]["outputs"][0]["path"], mesh_path)
                self.assertEqual(steps[1]["inputs"][0]["artifact"], "gmsh_mesh")


if __name__ == "__main__":
    unittest.main()
