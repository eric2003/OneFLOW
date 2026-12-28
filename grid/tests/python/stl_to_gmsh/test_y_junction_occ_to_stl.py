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


FAKE_SOURCE_TOPOLOGY = {
    "status": "valid",
    "closed": True,
    "edge_manifold": True,
    "consistently_oriented": True,
    "connected_component_count": 1,
    "volume_mesh_ready": True,
}


def _fake_surface_regions(_surface_mesh, region_names):
    nodes = {
        1: (0.0, 0.0, 0.0),
        2: (1.0, 0.0, 0.0),
        3: (0.0, 1.0, 0.0),
    }
    return nodes, {name: [(1, 2, 3)] for name in region_names}


class CrawfordYJunctionOccToStlTest(unittest.TestCase):
    def test_python_option_is_selectable_and_catalog_marks_it_implemented(self):
        from tools.oneflow_gui.mesh_validation import mesh_case_implementation_options
        from tools.mesh_cases import load_repository_catalog
        from tools.implementation_status import format_implementation_label

        options = mesh_case_implementation_options(
            ROOT, "stl_to_gmsh_pipe_y_junction_crawford_2005_occ_to_stl"
        )
        catalog = load_repository_catalog(ROOT)
        entry = next(
            item for item in catalog["cases"]
            if item["id"] == "stl_to_gmsh_pipe_y_junction_crawford_2005_occ_to_stl"
        )
        python_record = next(
            item for item in entry["execution"]["implementations"]
            if item["id"] == "python_reference"
        )
        self.assertEqual(python_record["implementation_status"], "Implemented")
        self.assertEqual(python_record["verification_status"], "Not Verified")
        expected_label = format_implementation_label("Python", python_record)
        self.assertEqual(options[0], ("python_reference", expected_label, False))
        self.assertIn(("hybrid", "Hybrid (Not Implemented)", False), options)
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

            def fake_volume(stl, output, gmsh, mesh_min, mesh_max, **kwargs):
                generated_volume_calls.append((stl, output, kwargs))
                self.assertTrue(stl.is_file())
                self.assertEqual(mesh_min, mesh_max)
                manifest = json.loads(
                    (stl.parent / "region_manifest.json").read_text(encoding="utf-8")
                )
                self.assertEqual(set(manifest["regions"]), {"wall", "inflow", "outflow"})
                self.assertEqual(
                    set(manifest["subregions"]), set(kwargs["physical_subregions"])
                )
                output.parent.mkdir(parents=True, exist_ok=True)
                output.write_text("mock tetrahedral MSH 4.1", encoding="ascii")
                return {"validated": True, "mesh_summary": _mesh_summary(
                    "dividing" if "dividing" in output.name else "combining"
                )}

            with (
                patch.object(RUNNER_MODULE.subprocess, "run", side_effect=fake_gmsh),
                patch.object(
                    RUNNER_MODULE,
                    "read_msh_surface_regions",
                    side_effect=_fake_surface_regions,
                ),
                patch.object(
                    RUNNER_MODULE,
                    "read_surface_triangles",
                    side_effect=lambda _path, required_groups: (
                        {},
                        {name: [(1, 2, 3)] for name in required_groups},
                        "4.1",
                    ),
                ),
                patch.object(
                    RUNNER_MODULE, "_validate_source_stl",
                    return_value=FAKE_SOURCE_TOPOLOGY,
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
            for index, (flow, expected_roles, expected_subregions) in enumerate((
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
            )):
                report_path = (
                    workspace / f"results/crawford_2005_y_junction_{flow}.occ_to_stl.report.json"
                )
                report = json.loads(report_path.read_text(encoding="utf-8"))
                self.assertTrue(report["validated"])
                self.assertEqual(report["source_topology"], FAKE_SOURCE_TOPOLOGY)
                self.assertEqual(report["route"], "occ_to_stl")
                self.assertEqual(report["port_boundary_roles"], expected_roles)
                self.assertEqual(report["mesh_summary"]["tetrahedron_elements"], 120)
                self.assertTrue(Path(report["stl_file"]).is_file())
                call_stl, _mesh, call_options = generated_volume_calls[index]
                self.assertEqual(call_options["physical_subregions"], expected_subregions)
                self.assertEqual(call_options["region_surface_topology"], "preserve")
                manifest = json.loads(
                    (call_stl.parent / "region_manifest.json").read_text(encoding="utf-8")
                )
                self.assertEqual(set(manifest["regions"]), {"wall", "inflow", "outflow"})
                self.assertEqual(set(manifest["subregions"]), set(expected_subregions))
                for name, role in expected_roles.items():
                    self.assertEqual(manifest["subregions"][f"{name}_{role}"]["parent_region"], role)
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

    def test_source_stl_validator_requires_a_closed_oriented_single_shell(self):
        with TemporaryDirectory() as temporary:
            stl = Path(temporary) / "surface.stl"
            stl.write_bytes(b"x" * 85)
            with (
                patch.object(RUNNER_MODULE, "read_stl", return_value=[]),
                patch.object(
                    RUNNER_MODULE, "analyze_surface",
                    return_value=FAKE_SOURCE_TOPOLOGY,
                ),
            ):
                self.assertEqual(
                    RUNNER_MODULE._validate_source_stl(stl),
                    FAKE_SOURCE_TOPOLOGY,
                )

            invalid = dict(FAKE_SOURCE_TOPOLOGY, closed=False)
            with (
                patch.object(RUNNER_MODULE, "read_stl", return_value=[]),
                patch.object(
                    RUNNER_MODULE, "analyze_surface",
                    return_value=invalid,
                ),
            ):
                with self.assertRaisesRegex(RuntimeError, "closed-shell validation"):
                    RUNNER_MODULE._validate_source_stl(stl)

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

            def fake_volume(stl, output, *_args, **_kwargs):
                captured["volume_input"] = stl
                output.write_bytes(b"volume mesh")
                return {"validated": True}

            with (
                patch.object(RUNNER_MODULE.subprocess, "run", side_effect=fake_gmsh),
                patch.object(
                    RUNNER_MODULE,
                    "read_msh_surface_regions",
                    side_effect=_fake_surface_regions,
                ),
                patch.object(
                    RUNNER_MODULE,
                    "read_surface_triangles",
                    side_effect=lambda _path, required_groups: (
                        {},
                        {name: [(1, 2, 3)] for name in required_groups},
                        "4.1",
                    ),
                ),
                patch.object(
                    RUNNER_MODULE, "_validate_source_stl",
                    return_value=FAKE_SOURCE_TOPOLOGY,
                ),
                patch.object(RUNNER_MODULE, "inspect_msh4", return_value=_mesh_summary("dividing")),
                patch("grid.stl_to_gmsh.generate_volume_mesh.generate", side_effect=fake_volume),
            ):
                RUNNER_MODULE.run_case(workspace, flow_configuration="dividing")

            self.assertIn("-2", captured["command"])
            self.assertTrue(str(captured["volume_input"]).endswith(".occ.stl"))
            manifest = json.loads(
                (captured["volume_input"].parent / "region_manifest.json").read_text(
                    encoding="utf-8"
                )
            )
            self.assertEqual(set(manifest["regions"]), {"wall", "inflow", "outflow"})
            self.assertEqual(
                set(manifest["subregions"]),
                {"leg_1_outflow", "leg_2_outflow", "leg_3_inflow"},
            )


if __name__ == "__main__":
    unittest.main()
