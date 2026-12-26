"""Focused geometry, length-mapping and event tests for Crawford Y-junction OCC Native."""
from __future__ import annotations

import importlib.util
import json
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory
from types import SimpleNamespace
import unittest
from unittest.mock import patch

ROOT = Path(__file__).resolve().parents[4]
CASE_ROOT = ROOT / "grid/stl_to_gmsh/3d/pipe_y_junction/crawford_2005"
GEOMETRY_DIR = CASE_ROOT / "geometry/python"
RUNNER = (
    CASE_ROOT / "automatic_tetrahedra/occ_native/python/run_case.py"
)
sys.path.insert(0, str(ROOT))
sys.path.insert(0, str(GEOMETRY_DIR))

from y_junction_occ import (  # noqa: E402
    build_flow_boundary_mapping, build_flow_domain_model, build_geo_text, build_junction_geometry_model, load_benchmark,
)

SPEC = importlib.util.spec_from_file_location("crawford_y_junction_occ_native", RUNNER)
assert SPEC and SPEC.loader
RUNNER_MODULE = importlib.util.module_from_spec(SPEC)
SPEC.loader.exec_module(RUNNER_MODULE)


class CrawfordYJunctionOccNativeTest(unittest.TestCase):
    def setUp(self):
        self.benchmark = load_benchmark()

    def test_geometry_ports_and_branch_angle_are_independent_of_flow_roles(self):
        dividing = build_flow_domain_model(self.benchmark, "dividing")
        combining = build_flow_domain_model(self.benchmark, "combining")
        self.assertEqual(tuple(dividing["legs"]), ("leg_1", "leg_2", "leg_3"))
        self.assertEqual(dividing["legs"]["leg_1"]["direction"],
                         combining["legs"]["leg_1"]["direction"])
        self.assertEqual(dividing["legs"]["leg_2"]["direction"],
                         combining["legs"]["leg_2"]["direction"])
        self.assertEqual(dividing["legs"]["leg_3"]["direction"],
                         combining["legs"]["leg_3"]["direction"])
        a = dividing["legs"]["leg_1"]["direction"]
        b = dividing["legs"]["leg_2"]["direction"]
        dot = sum(a[index] * b[index] for index in range(3))
        import math
        self.assertAlmostEqual(math.degrees(math.acos(dot)), 60.0, places=10)
        junction = build_junction_geometry_model(self.benchmark)
        self.assertAlmostEqual(junction["radius_mm"], 12.7)
        self.assertEqual(junction["geometry_plane"], "XY")
        self.assertEqual(junction["symmetry_plane"], "XZ")
        self.assertEqual(junction["junction_corner_radius_mm"], 0.0)
        self.assertAlmostEqual(junction["junction_core_half_length_mm"], 101.6)
        self.assertEqual(
            junction["junction_core_policy"],
            "common intersection of the three full circular bores; construction-only core, with sharp cylindrical intersection edges",
        )

    def test_junction_geometry_is_separate_from_configuration_specific_domains(self):
        junction = build_junction_geometry_model(self.benchmark)
        dividing = build_flow_domain_model(self.benchmark, "dividing", junction)
        combining = build_flow_domain_model(self.benchmark, "combining", junction)
        self.assertEqual(
            {name: leg["direction"] for name, leg in dividing["legs"].items()},
            {name: leg["direction"] for name, leg in combining["legs"].items()},
        )
        self.assertEqual(junction["diameter_mm"], 25.4)
        self.assertEqual(junction["included_angle_degrees"], 60.0)
        self.assertEqual(junction["junction_corner_radius_mm"], 0.0)
        self.assertEqual(
            {name: leg["length_diameters"] for name, leg in dividing["legs"].items()},
            {"leg_1": 70.0, "leg_2": 70.0, "leg_3": 50.0},
        )
        self.assertEqual(
            {name: leg["length_diameters"] for name, leg in combining["legs"].items()},
            {"leg_1": 50.0, "leg_2": 50.0, "leg_3": 70.0},
        )
        self.assertNotEqual(
            {name: leg["endpoint_mm"] for name, leg in dividing["legs"].items()},
            {name: leg["endpoint_mm"] for name, leg in combining["legs"].items()},
        )

    def test_crawford_50d_70d_lengths_follow_dividing_and_combining_roles(self):
        length_data = self.benchmark["geometry"]["computational_leg_lengths"]
        self.assertEqual(length_data["upstream_legs"], 50)
        self.assertEqual(length_data["downstream_legs"], 70)
        self.assertNotIn("upstream", length_data)
        self.assertNotIn("downstream", length_data)
        dividing = build_flow_domain_model(self.benchmark, "dividing")["legs"]
        combining = build_flow_domain_model(self.benchmark, "combining")["legs"]
        self.assertEqual(
            {name: item["length_mm"] for name, item in dividing.items()},
            {"leg_1": 1778.0, "leg_2": 1778.0, "leg_3": 1270.0},
        )
        self.assertEqual(
            {name: item["length_mm"] for name, item in combining.items()},
            {"leg_1": 1270.0, "leg_2": 1270.0, "leg_3": 1778.0},
        )
        self.assertEqual(
            build_flow_boundary_mapping(self.benchmark, "dividing", build_flow_domain_model(self.benchmark, "dividing"))["port_boundary_roles"],
            {"leg_1": "outflow", "leg_2": "outflow", "leg_3": "inflow"},
        )
        self.assertEqual(
            build_flow_boundary_mapping(self.benchmark, "combining", build_flow_domain_model(self.benchmark, "combining"))["port_boundary_roles"],
            {"leg_1": "inflow", "leg_2": "inflow", "leg_3": "outflow"},
        )

    def test_flow_boundary_mapping_enforces_one_to_two_roles_and_is_separate(self):
        for configuration, expected_inflow, expected_outflow in (
            ("dividing", ["leg_3"], ["leg_1", "leg_2"]),
            ("combining", ["leg_1", "leg_2"], ["leg_3"]),
        ):
            domain = build_flow_domain_model(self.benchmark, configuration)
            self.assertTrue(all("cfd_boundary_role" not in leg for leg in domain["legs"].values()))
            mapping = build_flow_boundary_mapping(self.benchmark, configuration, domain)
            self.assertEqual(mapping["inflow_ports"], expected_inflow)
            self.assertEqual(mapping["outflow_ports"], expected_outflow)
            self.assertEqual(len(mapping["inflow_ports"]) + len(mapping["outflow_ports"]), 3)

    def test_geo_script_builds_one_occ_volume_with_named_ports_and_msh_41(self):
        geo = build_geo_text(self.benchmark, "dividing", 5.08)
        self.assertIn("Mesh.MshFileVersion = 4.1;", geo)
        self.assertIn("BooleanUnion", geo)
        self.assertEqual(geo.count("BooleanIntersection"), 2)
        self.assertIn("If (#core[] != 1)", geo)
        self.assertIn("If (#fluid[] != 1)", geo)
        self.assertIn(
            "Cylinder(3) = {0, 0, 0, 1270, 0, 0, 12.7};",
            geo,
        )
        self.assertIn(
            "Cylinder(6) = {-101.6, 0, 0, 203.2, 0, 0, 12.7};",
            geo,
        )
        for name in ("leg_1", "leg_2", "leg_3"):
            self.assertIn(f"If (#{name}[] != 1)", geo)
        self.assertIn('Physical Surface("wall", 1) = {wall[]};', geo)
        self.assertIn('Physical Surface("leg_1_outflow", 2) = {leg_1[]};', geo)
        self.assertIn('Physical Surface("leg_2_outflow", 3) = {leg_2[]};', geo)
        self.assertIn('Physical Surface("leg_3_inflow", 4) = {leg_3[]};', geo)
        self.assertIn('Physical Volume("fluid_domain", 1)', geo)
        self.assertNotIn('Physical Surface("inflow"', geo)
        self.assertNotIn('Physical Surface("outflow"', geo)
        combining_geo = build_geo_text(self.benchmark, "combining", 5.08)
        self.assertIn('Physical Surface("leg_1_inflow", 2) = {leg_1[]};', combining_geo)
        self.assertIn('Physical Surface("leg_2_inflow", 3) = {leg_2[]};', combining_geo)
        self.assertIn('Physical Surface("leg_3_outflow", 4) = {leg_3[]};', combining_geo)
        self.assertNotIn('Physical Surface("inflow"', combining_geo)
        self.assertNotIn('Physical Surface("outflow"', combining_geo)
        self.assertNotIn("Mesh.MshFileVersion = 2.2", geo)

    def test_runner_records_python_core_start_and_end_for_each_stage(self):
        with TemporaryDirectory() as temporary:
            workspace = Path(temporary) / "case"
            groups = [
                {"dimension": 2, "name": name, "element_count": 20}
                for name in ("wall", "leg_1_outflow", "leg_2_outflow", "leg_3_inflow")
            ] + [{"dimension": 3, "name": "fluid_domain", "element_count": 100}]
            summary = {
                "format": "4.1", "nodes": 50, "elements": 120,
                "triangle_elements": 80, "tetrahedron_elements": 40,
                "physical_groups": groups,
            }

            def fake_gmsh(command, **_kwargs):
                output = Path(command[command.index("-o") + 1])
                output.parent.mkdir(parents=True, exist_ok=True)
                output.write_text("mock MSH 4.1", encoding="ascii")
                return SimpleNamespace(stdout="gmsh stdout", stderr="", returncode=0)

            with (
                patch.object(RUNNER_MODULE.subprocess, "run", side_effect=fake_gmsh),
                patch.object(RUNNER_MODULE, "inspect_msh4", return_value=summary),
            ):
                mesh = RUNNER_MODULE.run_case(
                    workspace, gmsh="gmsh", mesh_size_mm=5.08,
                    flow_configuration="dividing", timeout_seconds=60.0,
                )

            self.assertTrue(mesh.is_file())
            report = json.loads(
                (workspace / "results/crawford_2005_y_junction_dividing.report.json")
                .read_text(encoding="utf-8")
            )
            self.assertEqual(report["port_boundary_roles"], {
                "leg_1": "outflow", "leg_2": "outflow", "leg_3": "inflow",
            })
            self.assertEqual(report["inflow_ports"], ["leg_3"])
            self.assertEqual(report["outflow_ports"], ["leg_1", "leg_2"])
            event_dir = workspace / "events"
            for stage in ("source_geometry_generation", "volume_mesh_generation"):
                records = [
                    json.loads(line)
                    for line in (event_dir / f"{stage}.dividing.events.jsonl").read_text(encoding="utf-8").splitlines()
                ]
                self.assertEqual([item["event"] for item in records], ["stage_start", "stage_end"])
                self.assertEqual([item["status"] for item in records], ["RUNNING", "PASS"])
                self.assertEqual({item["language"] for item in records}, {"python"})
                self.assertEqual({item["role"] for item in records}, {"core"})
                self.assertEqual({item["implementation_id"] for item in records},
                                 {"pipe_y_junction.crawford_2005.occ_native"})
            self.assertTrue((event_dir / "implementation_execution.log").is_file())


    def test_both_flow_runs_keep_separate_event_evidence(self):
        with TemporaryDirectory() as temporary:
            workspace = Path(temporary) / "case"
            def fake_inspect(mesh):
                mode = Path(mesh).stem.rsplit("_", 1)[-1]
                port_groups = (
                    ("leg_1_outflow", "leg_2_outflow", "leg_3_inflow")
                    if mode == "dividing"
                    else ("leg_1_inflow", "leg_2_inflow", "leg_3_outflow")
                )
                groups = [
                    {"dimension": 2, "name": name, "element_count": 20}
                    for name in ("wall", *port_groups)
                ] + [{"dimension": 3, "name": "fluid_domain", "element_count": 100}]
                return {
                    "format": "4.1", "nodes": 50, "elements": 120,
                    "triangle_elements": 80, "tetrahedron_elements": 40,
                    "physical_groups": groups,
                }

            def fake_gmsh(command, **_kwargs):
                output = Path(command[command.index("-o") + 1])
                output.parent.mkdir(parents=True, exist_ok=True)
                output.write_text("mock MSH 4.1", encoding="ascii")
                return SimpleNamespace(stdout="", stderr="", returncode=0)

            with (
                patch.object(RUNNER_MODULE.subprocess, "run", side_effect=fake_gmsh),
                patch.object(RUNNER_MODULE, "inspect_msh4", side_effect=fake_inspect),
            ):
                RUNNER_MODULE.run_case(workspace, flow_configuration="dividing")
                RUNNER_MODULE.run_case(
                    workspace, flow_configuration="combining", refresh_events=False
                )

            for flow in ("dividing", "combining"):
                for stage in ("source_geometry_generation", "volume_mesh_generation"):
                    event_file = (
                        workspace / "events" / f"{stage}.{flow}.events.jsonl"
                    )
                    records = [
                        json.loads(line)
                        for line in event_file.read_text(encoding="utf-8").splitlines()
                    ]
                    self.assertEqual(
                        [record["event"] for record in records],
                        ["stage_start", "stage_end"],
                    )
                    self.assertEqual(records[-1]["status"], "PASS")
            self.assertTrue(
                (workspace / "results/crawford_2005_y_junction_dividing.msh").is_file()
            )
            self.assertTrue(
                (workspace / "results/crawford_2005_y_junction_combining.msh").is_file()
            )
            for flow, expected_roles in (
                ("dividing", {"leg_1": "outflow", "leg_2": "outflow", "leg_3": "inflow"}),
                ("combining", {"leg_1": "inflow", "leg_2": "inflow", "leg_3": "outflow"}),
            ):
                report = json.loads(
                    (workspace / f"results/crawford_2005_y_junction_{flow}.report.json")
                    .read_text(encoding="utf-8")
                )
                self.assertEqual(report["port_boundary_roles"], expected_roles)

    def test_gui_default_generates_both_flow_configurations(self):
        parsed = RUNNER_MODULE.build_parser().parse_args([
            "--case-directory", "workspace",
        ])
        self.assertEqual(parsed.flow_configuration, "both")

    def test_gmsh_failure_is_recorded_as_failed_stage(self):
        with TemporaryDirectory() as temporary:
            workspace = Path(temporary) / "case"
            failure = subprocess.CalledProcessError(2, ["gmsh"], stderr="synthetic failure")
            with (
                patch.object(RUNNER_MODULE.subprocess, "run", side_effect=failure),
                self.assertRaises(RuntimeError),
            ):
                RUNNER_MODULE.run_case(workspace, gmsh="gmsh")
            records = [
                json.loads(line)
                for line in (workspace / "events/volume_mesh_generation.dividing.events.jsonl")
                .read_text(encoding="utf-8").splitlines()
            ]
            self.assertEqual([item["event"] for item in records], ["stage_start", "stage_end"])
            self.assertEqual(records[-1]["status"], "FAIL")
            self.assertIn("synthetic failure", records[-1]["message"])


if __name__ == "__main__":
    unittest.main()
