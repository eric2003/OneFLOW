"""Focused execution-contract tests for Crawford Y-junction OCC-to-STL."""
from __future__ import annotations

import importlib.util
import json
from pathlib import Path
import sys
from tempfile import TemporaryDirectory
from types import SimpleNamespace
import unittest
from unittest.mock import patch

ROOT = Path(__file__).resolve().parents[4]
CASE_ROOT = ROOT / "grid/stl_to_gmsh/3d/pipe_y_junction/crawford_2005"
RUNNER = CASE_ROOT / "automatic_tetrahedra/occ_to_stl/python/run_case.py"
sys.path.insert(0, str(ROOT))

SPEC = importlib.util.spec_from_file_location("crawford_y_junction_occ_to_stl", RUNNER)
assert SPEC and SPEC.loader
RUNNER_MODULE = importlib.util.module_from_spec(SPEC)
SPEC.loader.exec_module(RUNNER_MODULE)


def _mesh_summary(flow: str) -> dict:
    port_groups = (
        ("leg_1_outflow", "leg_2_outflow", "leg_3_inflow")
        if flow == "dividing"
        else ("leg_1_inflow", "leg_2_inflow", "leg_3_outflow")
    )
    groups = [
        {"dimension": 2, "name": name, "element_count": 40}
        for name in ("wall", *port_groups)
    ]
    groups.append({"dimension": 3, "name": "fluid_domain", "element_count": 120})
    return {
        "format": "4.1",
        "nodes": 80,
        "elements": 240,
        "triangle_elements": 120,
        "tetrahedron_elements": 120,
        "physical_groups": groups,
    }


class CrawfordYJunctionOccToStlTest(unittest.TestCase):
    def test_python_option_is_selectable_but_not_claimed_verified(self):
        from tools.oneflow_gui.mesh_validation import mesh_case_implementation_options

        options = mesh_case_implementation_options(
            ROOT, "stl_to_gmsh_pipe_y_junction_crawford_2005_occ_to_stl"
        )
        self.assertEqual(options[0], ("python_reference", "Python (Not Verified)", False))
        self.assertIn(
            ("hybrid", "Hybrid (Not Implemented)", False),
            options,
        )
        self.assertIn(
            ("native_cpp_geometry", "Native C++ (Not Implemented)", False),
            options,
        )

    def test_both_flow_configurations_export_stl_and_reimport_for_volume_mesh(self):
        with TemporaryDirectory() as temporary:
            workspace = Path(temporary) / "case"
            generated_volume_calls = []

            def fake_gmsh(command, **_kwargs):
                output = Path(command[command.index("-o") + 1])
                output.parent.mkdir(parents=True, exist_ok=True)
                output.write_text("mock OCC surface MSH 4.1", encoding="ascii")
                self.assertIn("-2", command)
                self.assertIn("msh4", command)
                return SimpleNamespace(stdout="surface meshed", stderr="", returncode=0)

            def fake_export(surface_mesh, stl, region_names, **_kwargs):
                self.assertTrue(surface_mesh.is_file())
                self.assertEqual(region_names[0], "wall")
                stl.parent.mkdir(parents=True, exist_ok=True)
                stl.write_bytes(b"mock closed STL")
                for name in region_names:
                    (stl.parent / f"{stl.stem}.{name}.stl").write_bytes(b"mock region STL")
                (stl.parent / "region_manifest.json").write_text(
                    json.dumps({"schema": "oneflow.stl-surface-regions", "version": 1}),
                    encoding="utf-8",
                )
                return {
                    "region_triangle_counts": {name: 40 for name in region_names},
                }

            def fake_volume(stl, output, gmsh, mesh_min, mesh_max, **kwargs):
                generated_volume_calls.append((stl, output, kwargs))
                self.assertTrue(stl.is_file())
                self.assertEqual(mesh_min, mesh_max)
                output.parent.mkdir(parents=True, exist_ok=True)
                output.write_text("mock tetrahedral MSH 4.1", encoding="ascii")
                return {"validated": True, "mesh_summary": _mesh_summary(
                    "dividing" if "dividing" in output.name else "combining"
                )}

            with (
                patch.object(RUNNER_MODULE.subprocess, "run", side_effect=fake_gmsh),
                patch.object(RUNNER_MODULE, "export_msh_surface_regions", side_effect=fake_export),
                patch.object(
                    RUNNER_MODULE,
                    "read_surface_triangles",
                    side_effect=lambda _path, required_groups: (
                        {},
                        {name: [(1, 2, 3)] for name in required_groups},
                        "4.1",
                    ),
                ),
                patch.object(RUNNER_MODULE, "inspect_msh4", side_effect=[
                    _mesh_summary("dividing"), _mesh_summary("combining")
                ]),
                patch(
                    "grid.stl_to_gmsh.generate_volume_mesh.generate",
                    side_effect=fake_volume,
                ),
            ):
                dividing_mesh = RUNNER_MODULE.run_case(
                    workspace, gmsh="gmsh", flow_configuration="dividing"
                )
                combining_mesh = RUNNER_MODULE.run_case(
                    workspace, gmsh="gmsh", flow_configuration="combining",
                    refresh_events=False,
                )

            self.assertTrue(dividing_mesh.is_file())
            self.assertTrue(combining_mesh.is_file())
            self.assertEqual(len(generated_volume_calls), 2)
            for flow, expected_roles, expected_subregions in (
                (
                    "dividing",
                    {"leg_1": "outflow", "leg_2": "outflow", "leg_3": "inflow"},
                    ["leg_1_outflow", "leg_2_outflow", "leg_3_inflow"],
                ),
                (
                    "combining",
                    {"leg_1": "inflow", "leg_2": "inflow", "leg_3": "outflow"},
                    ["leg_1_inflow", "leg_2_inflow", "leg_3_outflow"],
                ),
            ):
                report_path = (
                    workspace / f"results/crawford_2005_y_junction_{flow}.occ_to_stl.report.json"
                )
                report = json.loads(report_path.read_text(encoding="utf-8"))
                self.assertTrue(report["validated"])
                self.assertEqual(report["route"], "occ_to_stl")
                self.assertEqual(report["port_boundary_roles"], expected_roles)
                self.assertEqual(report["mesh_summary"]["tetrahedron_elements"], 120)
                self.assertTrue(Path(report["stl_file"]).is_file())
                self.assertEqual(
                    generated_volume_calls[0 if flow == "dividing" else 1][2]["physical_subregions"],
                    expected_subregions,
                )
                for stage in (
                    "source_geometry_generation",
                    "surface_mesh_generation",
                    "surface_mesh_validation",
                    "surface_export",
                    "volume_mesh_generation",
                    "volume_mesh_validation",
                ):
                    event_file = workspace / f"events/{stage}.{flow}.events.jsonl"
                    records = [
                        json.loads(line)
                        for line in event_file.read_text(encoding="utf-8").splitlines()
                    ]
                    self.assertEqual(
                        [record["event"] for record in records],
                        ["stage_start", "stage_end"],
                    )
                    self.assertEqual(records[-1]["status"], "PASS")
                    self.assertEqual(
                        {record["implementation_id"] for record in records},
                        {"pipe_y_junction.crawford_2005.occ_to_stl"},
                    )
            self.assertTrue((workspace / "events/implementation_execution.log").is_file())

    def test_occ_to_stl_is_a_distinct_stl_reimport_route(self):
        with TemporaryDirectory() as temporary:
            workspace = Path(temporary) / "case"
            captured = {}

            def fake_gmsh(command, **_kwargs):
                captured["command"] = command
                output = Path(command[command.index("-o") + 1])
                output.parent.mkdir(parents=True, exist_ok=True)
                output.write_text("surface MSH", encoding="ascii")
                return SimpleNamespace(stdout="", stderr="", returncode=0)

            def fake_export(_surface, stl, region_names, **_kwargs):
                captured["regions"] = tuple(region_names)
                stl.write_bytes(b"STL shell")
                for name in region_names:
                    (stl.parent / f"{stl.stem}.{name}.stl").write_bytes(b"patch")
                (stl.parent / "region_manifest.json").write_text("{}", encoding="utf-8")
                return {"region_triangle_counts": {name: 10 for name in region_names}}

            def fake_volume(stl, output, *_args, **_kwargs):
                captured["volume_input"] = stl
                output.write_bytes(b"volume mesh")
                return {"validated": True}

            with (
                patch.object(RUNNER_MODULE.subprocess, "run", side_effect=fake_gmsh),
                patch.object(RUNNER_MODULE, "export_msh_surface_regions", side_effect=fake_export),
                patch.object(
                    RUNNER_MODULE,
                    "read_surface_triangles",
                    side_effect=lambda _path, required_groups: (
                        {},
                        {name: [(1, 2, 3)] for name in required_groups},
                        "4.1",
                    ),
                ),
                patch.object(RUNNER_MODULE, "inspect_msh4", return_value=_mesh_summary("dividing")),
                patch("grid.stl_to_gmsh.generate_volume_mesh.generate", side_effect=fake_volume),
            ):
                RUNNER_MODULE.run_case(workspace, flow_configuration="dividing")

            self.assertIn("-2", captured["command"])
            self.assertTrue(str(captured["volume_input"]).endswith(".occ.stl"))
            self.assertEqual(
                captured["regions"],
                ("wall", "leg_1_outflow", "leg_2_outflow", "leg_3_inflow"),
            )


if __name__ == "__main__":
    unittest.main()
