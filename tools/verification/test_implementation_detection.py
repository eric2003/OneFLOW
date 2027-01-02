"""Tests for runtime implementation-language detection and diagnostics."""
from __future__ import annotations

import json
import tempfile
import unittest
from pathlib import Path

from tools.verification.implementation_detection import (
    classify_languages, inspect_event_file, scan_implementation_logs,
)
from tools.verification.implementation_events import ImplementationStageEvent


def event(language="cpp", role="core", implementation_id="tee-cpp",
          stage="stl_to_gmsh", status="PASS"):
    return {
        "schema": "oneflow.execution-stage-event", "version": 1,
        "language": language, "module": "test_module", "role": role,
        "implementation_id": implementation_id, "stage_id": stage,
        "status": status, "timestamp_unix_ms": 1,
    }


class ImplementationDetectionTest(unittest.TestCase):


    def test_hybrid_route_is_detected_from_cpp_and_python_core_stage_files(self):
        with tempfile.TemporaryDirectory() as temporary:
            root = Path(temporary)
            event_dir = root / "generic_planar_cut" / "hybrid" / "events"
            python_path = event_dir / "surface_validation.events.jsonl"
            cpp_path = event_dir / "surface_cut.events.jsonl"
            with ImplementationStageEvent(python_path, "surface_validation", implementation_id="oecd_nea_vattenfall.generic_planar_cut", module="tools.verification.test_implementation_detection"):
                pass
            cpp_records = [
                event("cpp", implementation_id="oecd_nea_vattenfall.generic_planar_cut",
                      stage="surface_cut"),
                event("cpp", implementation_id="oecd_nea_vattenfall.generic_planar_cut",
                      stage="surface_cut"),
            ]
            cpp_records[0]["event"] = "stage_start"
            cpp_records[0]["status"] = "RUNNING"
            cpp_records[1]["event"] = "stage_end"
            cpp_path.write_text("".join(json.dumps(item) + "\n" for item in cpp_records),
                                encoding="utf-8")
            report = scan_implementation_logs(root)
            self.assertEqual(len(report["implementations"]), 1)
            self.assertEqual(report["implementations"][0]["classification"], "Hybrid")
            self.assertEqual(report["implementations"][0]["status"], "Hybrid")

    def test_python_stage_event_writer_emits_complete_core_lifecycle(self):
        with tempfile.TemporaryDirectory() as temporary:
            path = Path(temporary) / "python" / "events" / "stage.events.jsonl"
            with ImplementationStageEvent(path, "surface_validation", implementation_id="test.implementation", module="tests.fixture_stage"):
                pass
            result = inspect_event_file(path)
            self.assertEqual(result["status"], "VALID")
            self.assertEqual(result["languages"], ["python"])
            self.assertEqual(result["modules"], ["tests.fixture_stage"])
            records = [json.loads(line) for line in path.read_text(encoding="utf-8").splitlines()]
            self.assertEqual([record["event"] for record in records],
                             ["stage_start", "stage_end"])
            self.assertTrue(all(record["role"] == "core" for record in records))
            self.assertEqual(len({record["implementation_id"] for record in records}), 1)
            execution_log = path.parent / "implementation_execution.log"
            lines = execution_log.read_text(encoding="utf-8").splitlines()
            self.assertEqual(len(lines), 2)
            self.assertIn("[IMPLEMENTATION][START] language=PYTHON role=CORE", lines[0])
            self.assertIn("stage=surface_validation status=RUNNING", lines[0])
            self.assertIn("[IMPLEMENTATION][END] language=PYTHON role=CORE", lines[1])
            self.assertIn("stage=surface_validation status=PASS", lines[1])

    def test_orchestration_events_do_not_change_core_language_classification(self):
        with tempfile.TemporaryDirectory() as temporary:
            root = Path(temporary)
            event_dir = root / "route" / "cpp" / "events"
            cpp_path = event_dir / "native_core.events.jsonl"
            orchestration_path = event_dir / "runner.events.jsonl"
            verification_path = event_dir / "verification.events.jsonl"
            with ImplementationStageEvent(
                cpp_path, "volume_mesh_generation", language="cpp",
                implementation_id="route.cpp", module="OneFLOW_Geometry_CLI",
                mode="CPP",
            ):
                pass
            with ImplementationStageEvent(
                orchestration_path, "implementation_preflight", language="python",
                implementation_id="route.cpp", module="route.cpp_runner",
                mode="CPP", role="orchestration",
            ):
                pass
            with ImplementationStageEvent(
                verification_path, "mesh_validation", language="python",
                implementation_id="route.cpp", module="route.mesh_validation",
                mode="CPP", role="verification",
            ):
                pass
            report = scan_implementation_logs(root)
            implementation = report["implementations"][0]
            self.assertEqual(implementation["classification"], "C++")
            self.assertEqual(implementation["implementation_mode"], "CPP")
            self.assertEqual(implementation["migration_status"], "CPP_CORE_LANGUAGE_CLEAN")
            self.assertEqual(implementation["languages"], ["cpp"])
            orchestration = inspect_event_file(orchestration_path)
            self.assertEqual(orchestration["languages"], [])
            self.assertEqual(orchestration["status"], "VALID")
            verification = inspect_event_file(verification_path)
            self.assertEqual(verification["status"], "VALID")
            self.assertEqual(verification["languages"], [])
            records = [
                json.loads(line)
                for line in orchestration_path.read_text(encoding="utf-8").splitlines()
            ]
            self.assertTrue(all(record["mode"] == "CPP" for record in records))
            self.assertTrue(all(record["role"] == "orchestration" for record in records))

    def test_cpp_mode_with_python_core_stage_is_reported_as_partial_cpp(self):
        with tempfile.TemporaryDirectory() as temporary:
            root = Path(temporary)
            event_dir = root / "route" / "cpp" / "events"
            cpp_path = event_dir / "cpp_core.events.jsonl"
            python_path = event_dir / "remaining_python_core.events.jsonl"
            with ImplementationStageEvent(
                cpp_path, "surface_cut", language="cpp",
                implementation_id="route.cpp", module="OneFLOW_Geometry_CLI",
                mode="CPP",
            ):
                pass
            with ImplementationStageEvent(
                python_path, "volume_mesh_generation", language="python",
                implementation_id="route.cpp", module="grid.stl_to_gmsh.generate_volume_mesh",
                mode="CPP",
            ):
                pass
            report = scan_implementation_logs(root)
            implementation = report["implementations"][0]
            self.assertEqual(implementation["implementation_mode"], "CPP")
            self.assertEqual(implementation["migration_status"], "CPP_PARTIAL")
            self.assertEqual(implementation["classification"], "Hybrid")
            self.assertEqual(implementation["status"], "INCOMPLETE")
            self.assertEqual(report["status"], "DIAGNOSTICS_REQUIRED")
            self.assertEqual(implementation["languages"], ["cpp", "python"])
            self.assertTrue(any(
                "CPP mode still has Python CORE stages" in item
                for item in implementation["execution_graph_issues"]
            ))

    def test_conflicting_implementation_modes_are_invalid(self):
        with tempfile.TemporaryDirectory() as temporary:
            path = Path(temporary) / "events.events.jsonl"
            records = []
            for event_kind, status, mode in (
                ("stage_start", "RUNNING", "CPP"),
                ("stage_end", "PASS", "HYBRID"),
            ):
                record = event("cpp", status=status)
                record.update({"event": event_kind, "mode": mode})
                records.append(record)
            path.write_text(
                "".join(json.dumps(record) + "\n" for record in records),
                encoding="utf-8",
            )
            report = inspect_event_file(path)
            self.assertEqual(report["status"], "INVALID")
            self.assertTrue(any("conflicting implementation mode" in issue
                                for issue in report["issues"]))

    def test_python_stage_event_writer_records_failure_as_closed_lifecycle(self):
        with tempfile.TemporaryDirectory() as temporary:
            path = Path(temporary) / "failed.events.jsonl"
            with self.assertRaisesRegex(RuntimeError, "stage failure"):
                with ImplementationStageEvent(path, "volume_mesh_generation", implementation_id="test.implementation", module="tests.fixture_stage"):
                    raise RuntimeError("stage failure")
            result = inspect_event_file(path)
            self.assertEqual(result["status"], "INCOMPLETE")
            self.assertEqual(result["failed_stages"], ["volume_mesh_generation"])
            self.assertTrue(any("ended with FAIL" in issue for issue in result["issues"]))
            records = [json.loads(line) for line in path.read_text(encoding="utf-8").splitlines()]
            self.assertEqual(records[-1]["status"], "FAIL")

    def test_multiple_sequential_stage_lifecycles_in_one_event_file_are_valid(self):
        with tempfile.TemporaryDirectory() as temporary:
            path = Path(temporary) / "events.events.jsonl"
            records = []
            for stage in ("source_stl_generation", "surface_validation", "volume_mesh_generation"):
                started = event(stage=stage, status="RUNNING")
                started["event"] = "stage_start"
                ended = event(stage=stage, status="PASS")
                ended["event"] = "stage_end"
                records.extend((started, ended))
            path.write_text(
                "".join(json.dumps(record) + "\n" for record in records),
                encoding="utf-8",
            )
            result = inspect_event_file(path)
            self.assertEqual(result["status"], "VALID")
            self.assertEqual(
                result["stages"],
                ["source_stl_generation", "surface_validation", "volume_mesh_generation"],
            )

    def test_one_stage_cannot_be_started_twice_without_a_distinct_event_stream(self):
        with tempfile.TemporaryDirectory() as temporary:
            path = Path(temporary) / "events.events.jsonl"
            records = []
            for event_kind, status in (
                ("stage_start", "RUNNING"),
                ("stage_start", "RUNNING"),
                ("stage_end", "PASS"),
            ):
                record = event(status=status)
                record["event"] = event_kind
                records.append(record)
            path.write_text(
                "".join(json.dumps(record) + "\n" for record in records),
                encoding="utf-8",
            )
            result = inspect_event_file(path)
            self.assertEqual(result["status"], "INCOMPLETE")
            self.assertTrue(any("duplicated" in issue for issue in result["issues"]))

    def test_stage_lifecycle_missing_end_is_incomplete(self):
        with tempfile.TemporaryDirectory() as temporary:
            path = Path(temporary) / "events.events.jsonl"
            started = event(status="RUNNING")
            started["event"] = "stage_start"
            path.write_text(json.dumps(started) + "\n", encoding="utf-8")
            result = inspect_event_file(path)
            self.assertEqual(result["status"], "INCOMPLETE")
            self.assertTrue(any("lifecycle is incomplete or duplicated" in issue for issue in result["issues"]))

    def test_stage_lifecycle_start_and_end_is_valid(self):
        with tempfile.TemporaryDirectory() as temporary:
            path = Path(temporary) / "events.events.jsonl"
            started = event(status="RUNNING")
            started["event"] = "stage_start"
            ended = event(status="PASS")
            ended["event"] = "stage_end"
            ended["status"] = "PASS"
            path.write_text(
                json.dumps(started) + "\n" + json.dumps(ended) + "\n",
                encoding="utf-8",
            )
            result = inspect_event_file(path)
            self.assertEqual(result["status"], "VALID")

    def test_directory_name_does_not_determine_language(self):
        with tempfile.TemporaryDirectory() as temporary:
            path = Path(temporary) / "python" / "stl_to_gmsh.events.jsonl"
            path.parent.mkdir()
            path.write_text(json.dumps(event("cpp")) + "\n", encoding="utf-8")
            report = scan_implementation_logs(Path(temporary))
            self.assertEqual(report["implementations"][0]["classification"], "C++")

    def test_cpp_and_python_core_events_are_hybrid(self):
        self.assertEqual(classify_languages({"cpp", "python"}), "Hybrid")

    def test_orchestration_and_dependencies_do_not_change_core_language(self):
        with tempfile.TemporaryDirectory() as temporary:
            path = Path(temporary) / "cpp" / "volume.events.jsonl"
            path.parent.mkdir()
            records = [
                event("cpp", "core"),
                event("python", "orchestration"),
                event("external", "dependency", "gmsh"),
            ]
            path.write_text("".join(json.dumps(item) + "\n" for item in records),
                            encoding="utf-8")
            result = inspect_event_file(path)
            self.assertEqual(result["languages"], ["cpp"])
            self.assertEqual(result["status"], "VALID")

    def test_legacy_events_without_language_are_not_guessed(self):
        with tempfile.TemporaryDirectory() as temporary:
            path = Path(temporary) / "legacy.events.jsonl"
            old = {"schema": "oneflow.execution-stage-event", "version": 1,
                   "stage": "gmsh_started", "status": "RUNNING"}
            path.write_text(json.dumps(old) + "\n", encoding="utf-8")
            result = inspect_event_file(path)
            self.assertEqual(result["status"], "LEGACY_NO_TRACE")
            self.assertTrue(any("language" in issue for issue in result["issues"]))

    def test_malformed_json_is_reported_with_line_number(self):
        with tempfile.TemporaryDirectory() as temporary:
            path = Path(temporary) / "broken.events.jsonl"
            path.write_text("{not-json}\n", encoding="utf-8")
            result = inspect_event_file(path)
            self.assertEqual(result["status"], "INVALID")
            self.assertIn("line 1", result["issues"][0])

    def test_conflicting_implementation_identity_is_invalid(self):
        with tempfile.TemporaryDirectory() as temporary:
            path = Path(temporary) / "events.events.jsonl"
            path.write_text(
                json.dumps(event(implementation_id="impl-a")) + "\n" +
                json.dumps(event(implementation_id="impl-b")) + "\n",
                encoding="utf-8",
            )
            result = inspect_event_file(path)
            self.assertEqual(result["status"], "INVALID")
            self.assertTrue(any("conflicting implementation_id" in issue
                                for issue in result["issues"]))

    def test_missing_log_is_reported_as_diagnostics_required(self):
        with tempfile.TemporaryDirectory() as temporary:
            result = scan_implementation_logs(Path(temporary))
            self.assertEqual(result["event_file_count"], 0)
            self.assertEqual(result["status"], "DIAGNOSTICS_REQUIRED")

    def test_python_only_and_cpp_only_classification(self):
        self.assertEqual(classify_languages({"python"}), "Python")
        self.assertEqual(classify_languages({"cpp"}), "C++")
        self.assertEqual(classify_languages({"external"}), "INCOMPLETE")


    def test_stage_logs_are_aggregated_at_implementation_directory(self):
        with tempfile.TemporaryDirectory() as temporary:
            root = Path(temporary)
            for stage, language in (("stl_to_gmsh", "cpp"), ("gmsh_to_cgns", "cpp")):
                path = root / "route" / "cpp" / stage / "mesh.events.jsonl"
                path.parent.mkdir(parents=True, exist_ok=True)
                path.write_text(json.dumps(event(language, stage=stage)) + "\n",
                                encoding="utf-8")
            report = scan_implementation_logs(root)
            self.assertEqual(len(report["implementations"]), 1)
            item = report["implementations"][0]
            self.assertEqual(Path(item["implementation_directory"]).parts[-2:], ("route", "cpp"))
            self.assertEqual(item["classification"], "C++")
            self.assertEqual(len(item["event_files"]), 2)

    def test_nested_implementation_names_do_not_create_nested_implementations(self):
        with tempfile.TemporaryDirectory() as temporary:
            root = Path(temporary)
            implementation_root = (
                root / "pipe_bend" / "90_degree" / "generic_planar_cut"
                / "automatic_tetrahedra" / "inlet_outlet" / "cpp"
            )
            nested_paths = (
                implementation_root / "stl_to_gmsh" / "hybrid" / "events"
                / "surface_cut.events.jsonl",
                implementation_root / "gmsh_to_cgns" / "python" / "events"
                / "conversion.events.jsonl",
                implementation_root / "cgns_to_oneflow" / "cpp" / "events"
                / "ingestion.events.jsonl",
            )
            for index, path in enumerate(nested_paths):
                path.parent.mkdir(parents=True, exist_ok=True)
                path.write_text(
                    json.dumps(event("cpp", stage=f"stage_{index}")) + "\n",
                    encoding="utf-8",
                )

            report = scan_implementation_logs(root)
            self.assertEqual(len(report["implementations"]), 1)
            item = report["implementations"][0]
            self.assertTrue(
                Path(item["implementation_directory"]).samefile(implementation_root)
            )
            self.assertEqual(item["classification"], "C++")
            self.assertEqual(len(item["event_files"]), 3)

    def test_python_core_stage_in_a_cpp_named_directory_is_hybrid_only_if_cpp_evidence_exists(self):
        with tempfile.TemporaryDirectory() as temporary:
            root = Path(temporary)
            cpp_path = root / "route" / "cpp" / "stl_to_gmsh" / "mesh.events.jsonl"
            py_path = root / "route" / "cpp" / "gmsh_to_cgns" / "mesh.events.jsonl"
            cpp_path.parent.mkdir(parents=True)
            py_path.parent.mkdir(parents=True)
            cpp_path.write_text(json.dumps(event("cpp")) + "\n", encoding="utf-8")
            py_path.write_text(json.dumps(event("python", stage="gmsh_to_cgns")) + "\n",
                               encoding="utf-8")
            item = scan_implementation_logs(root)["implementations"][0]
            self.assertEqual(item["classification"], "Hybrid")


    def test_conflicting_implementation_identity_across_stages_is_invalid(self):
        with tempfile.TemporaryDirectory() as temporary:
            root = Path(temporary)
            for stage, identity in (("stl_to_gmsh", "route-a"), ("gmsh_to_cgns", "route-b")):
                path = root / "route" / "cpp" / stage / "mesh.events.jsonl"
                path.parent.mkdir(parents=True)
                path.write_text(json.dumps(event(implementation_id=identity, stage=stage)) + "\n",
                                encoding="utf-8")
            item = scan_implementation_logs(root)["implementations"][0]
            self.assertEqual(item["status"], "INVALID")
            self.assertEqual(item["classification"], "UNDETERMINED")


    def test_v2_execution_graph_aggregates_nested_cpp_components(self):
        with tempfile.TemporaryDirectory() as temporary:
            root = Path(temporary)
            root_context = {
                "pipeline_definition_id": "generic-planar-cut",
                "execution_id": "root-1", "parent_execution_id": "",
                "root_execution_id": "root-1", "component_id": "generic_planar_cut",
            }
            cutter_context = {
                "pipeline_definition_id": "surface-cut",
                "execution_id": "cut-1", "parent_execution_id": "root-1",
                "root_execution_id": "root-1", "component_id": "surface_cut",
            }
            adapter_context = {
                "pipeline_definition_id": "stl-volume-adapter",
                "execution_id": "adapter-1", "parent_execution_id": "root-1",
                "root_execution_id": "root-1", "component_id": "stl_volume_mesh_adapter",
            }
            native_context = {
                "pipeline_definition_id": "native-volume-mesh",
                "execution_id": "native-1", "parent_execution_id": "adapter-1",
                "root_execution_id": "root-1", "component_id": "native_volume_mesh",
            }

            def write_events(relative_path, context, stage):
                path = root / relative_path
                path.parent.mkdir(parents=True, exist_ok=True)
                records = []
                for event_kind, status in (("stage_start", "RUNNING"), ("stage_end", "PASS")):
                    record = event("cpp", implementation_id="generic-planar-cut", stage=stage, status=status)
                    record.update({"version": 2, "event": event_kind, **context})
                    records.append(record)
                path.write_text("".join(json.dumps(item) + "\n" for item in records),
                                encoding="utf-8")

            write_events("results/root.events.jsonl", root_context, "generic_planar_cut")
            write_events("input/cut/surface_cut.events.jsonl", cutter_context, "surface_cut")
            write_events("results/adapter.events.jsonl", adapter_context, "stl_volume_mesh_adapter")
            write_events("results/native.events.jsonl", native_context, "native_volume_mesh")
            report = scan_implementation_logs(root)
            self.assertEqual(len(report["implementations"]), 1)
            item = report["implementations"][0]
            self.assertEqual(item["classification"], "C++")
            self.assertEqual(item["status"], "C++")
            self.assertEqual(len(item["event_files"]), 4)

    def test_v2_execution_graph_reports_missing_parent(self):
        with tempfile.TemporaryDirectory() as temporary:
            root = Path(temporary)
            root_context = {
                "pipeline_definition_id": "generic-planar-cut",
                "execution_id": "root-1", "parent_execution_id": "",
                "root_execution_id": "root-1", "component_id": "generic_planar_cut",
            }
            child_context = {
                "pipeline_definition_id": "surface-cut",
                "execution_id": "cut-1", "parent_execution_id": "missing-parent",
                "root_execution_id": "root-1", "component_id": "surface_cut",
            }
            for name, context in (("root.events.jsonl", root_context),
                                  ("child.events.jsonl", child_context)):
                path = root / name
                records = []
                for event_kind, status in (("stage_start", "RUNNING"), ("stage_end", "PASS")):
                    record = event("cpp", implementation_id="generic-planar-cut", status=status)
                    record.update({"version": 2, "event": event_kind, **context})
                    records.append(record)
                path.write_text("".join(json.dumps(item) + "\n" for item in records),
                                encoding="utf-8")
            report = scan_implementation_logs(root)
            item = report["implementations"][0]
            self.assertEqual(item["status"], "INCOMPLETE")
            self.assertTrue(any("parent execution is absent" in diagnostic
                                for diagnostic in report["diagnostics"]))


    def test_v2_duplicate_execution_id_across_components_is_invalid(self):
        with tempfile.TemporaryDirectory() as temporary:
            root = Path(temporary)
            root_context = {
                "pipeline_definition_id": "generic-planar-cut",
                "execution_id": "root-1", "parent_execution_id": "",
                "root_execution_id": "root-1", "component_id": "generic_planar_cut",
            }
            child_context = {
                "pipeline_definition_id": "surface-cut",
                "execution_id": "child-1", "parent_execution_id": "root-1",
                "root_execution_id": "root-1", "component_id": "surface_cut",
            }
            contexts = [
                ("root.events.jsonl", root_context),
                ("child-a.events.jsonl", child_context),
                ("child-b.events.jsonl", child_context),
            ]
            for name, context in contexts:
                path = root / name
                records = []
                for event_kind, status in (("stage_start", "RUNNING"), ("stage_end", "PASS")):
                    record = event("cpp", implementation_id="generic-planar-cut", status=status)
                    record.update({"version": 2, "event": event_kind, **context})
                    records.append(record)
                path.write_text("".join(json.dumps(item) + "\n" for item in records),
                                encoding="utf-8")
            report = scan_implementation_logs(root)
            self.assertEqual(report["implementations"][0]["status"], "INVALID")
            self.assertTrue(any("repeated across event files" in diagnostic
                                for diagnostic in report["diagnostics"]))


    def test_v2_parent_execution_cycle_is_invalid(self):
        with tempfile.TemporaryDirectory() as temporary:
            root = Path(temporary)
            contexts = [
                ("root.events.jsonl", {
                    "pipeline_definition_id": "root", "execution_id": "root-1",
                    "parent_execution_id": "", "root_execution_id": "root-1",
                    "component_id": "root",
                }),
                ("a.events.jsonl", {
                    "pipeline_definition_id": "a", "execution_id": "a-1",
                    "parent_execution_id": "b-1", "root_execution_id": "root-1",
                    "component_id": "a",
                }),
                ("b.events.jsonl", {
                    "pipeline_definition_id": "b", "execution_id": "b-1",
                    "parent_execution_id": "a-1", "root_execution_id": "root-1",
                    "component_id": "b",
                }),
            ]
            for name, context in contexts:
                path = root / name
                records = []
                for event_kind, status in (("stage_start", "RUNNING"), ("stage_end", "PASS")):
                    record = event("cpp", implementation_id="composite", status=status)
                    record.update({"version": 2, "event": event_kind, **context})
                    records.append(record)
                path.write_text("".join(json.dumps(item) + "\n" for item in records),
                                encoding="utf-8")
            report = scan_implementation_logs(root)
            self.assertEqual(report["implementations"][0]["status"], "INVALID")
            self.assertTrue(any("cycle detected" in diagnostic
                                for diagnostic in report["diagnostics"]))


    def test_oecd_routes_aggregate_source_and_volume_events_by_route_identity(self):
        with tempfile.TemporaryDirectory() as temporary:
            root = Path(temporary)
            routes = ("occ_native", "occ_to_stl", "manual_stl", "generic_planar_cut")
            for route in routes:
                route_directory = root / route / "results"
                route_directory.mkdir(parents=True)
                implementation_id = f"oecd_nea_vattenfall.{route}"
                for stage in ("source_geometry_producer", "volume_mesh_generation"):
                    records = []
                    for event_kind, status in (("stage_start", "RUNNING"),
                                               ("stage_end", "PASS")):
                        record = event(
                            "cpp", implementation_id=implementation_id,
                            stage=stage, status=status,
                        )
                        record["event"] = event_kind
                        records.append(record)
                    (route_directory / f"{stage}.events.jsonl").write_text(
                        "".join(json.dumps(item) + "\n" for item in records),
                        encoding="utf-8",
                    )

            report = scan_implementation_logs(root)
            self.assertEqual(len(report["implementations"]), len(routes))
            self.assertEqual(report["status"], "PASS")
            for item in report["implementations"]:
                self.assertEqual(item["classification"], "C++")
                self.assertEqual(item["status"], "C++")
                self.assertEqual(len(item["event_files"]), 2)
                route_name = Path(item["implementation_directory"]).parent.name
                self.assertEqual(
                    item["implementation_ids"],
                    [f"oecd_nea_vattenfall.{route_name}"],
                )


    def test_v2_same_pipeline_definition_has_distinct_concurrent_root_executions(self):
        with tempfile.TemporaryDirectory() as temporary:
            root = Path(temporary)
            for execution_id in ("root-a", "root-b"):
                path = root / f"{execution_id}.events.jsonl"
                records = []
                context = {
                    "pipeline_definition_id": "oneflow.mesh_validation.generic_planar_cut",
                    "execution_id": execution_id, "parent_execution_id": "",
                    "root_execution_id": execution_id, "component_id": "generic_planar_cut",
                }
                for event_kind, status in (("stage_start", "RUNNING"), ("stage_end", "PASS")):
                    record = event("cpp", implementation_id="generic-planar-cut", status=status)
                    record.update({"version": 2, "event": event_kind, **context})
                    records.append(record)
                path.write_text("".join(json.dumps(item) + "\n" for item in records),
                                encoding="utf-8")
            report = scan_implementation_logs(root)
            self.assertEqual(report["status"], "PASS")
            self.assertEqual(len(report["implementations"]), 2)
            self.assertEqual(
                {item["implementation_directory"] for item in report["implementations"]},
                {"execution-root:root-a", "execution-root:root-b"},
            )

    def test_v2_duplicate_component_id_under_same_parent_is_invalid(self):
        with tempfile.TemporaryDirectory() as temporary:
            root = Path(temporary)
            contexts = [
                ("root.events.jsonl", {
                    "pipeline_definition_id": "oneflow.composite.root",
                    "execution_id": "root-1", "parent_execution_id": "",
                    "root_execution_id": "root-1", "component_id": "root",
                }),
                ("child-a.events.jsonl", {
                    "pipeline_definition_id": "oneflow.pipeline.a",
                    "execution_id": "child-a", "parent_execution_id": "root-1",
                    "root_execution_id": "root-1", "component_id": "mesh_generation",
                }),
                ("child-b.events.jsonl", {
                    "pipeline_definition_id": "oneflow.pipeline.b",
                    "execution_id": "child-b", "parent_execution_id": "root-1",
                    "root_execution_id": "root-1", "component_id": "mesh_generation",
                }),
            ]
            for name, context in contexts:
                path = root / name
                records = []
                for event_kind, status in (("stage_start", "RUNNING"), ("stage_end", "PASS")):
                    record = event("cpp", implementation_id="composite", status=status)
                    record.update({"version": 2, "event": event_kind, **context})
                    records.append(record)
                path.write_text("".join(json.dumps(item) + "\n" for item in records),
                                encoding="utf-8")
            report = scan_implementation_logs(root)
            self.assertEqual(report["implementations"][0]["status"], "INVALID")
            self.assertTrue(any(
                "duplicate component_id under one parent execution" in item
                for item in report["diagnostics"]
            ))


    def test_v2_execution_id_reused_across_root_workflows_is_invalid(self):
        with tempfile.TemporaryDirectory() as temporary:
            root = Path(temporary)
            contexts = [
                ("root-a.events.jsonl", {
                    "pipeline_definition_id": "oneflow.composite.a",
                    "execution_id": "root-a", "parent_execution_id": "",
                    "root_execution_id": "root-a", "component_id": "root",
                }),
                ("child-a.events.jsonl", {
                    "pipeline_definition_id": "oneflow.pipeline.shared",
                    "execution_id": "shared-child", "parent_execution_id": "root-a",
                    "root_execution_id": "root-a", "component_id": "shared_component",
                }),
                ("root-b.events.jsonl", {
                    "pipeline_definition_id": "oneflow.composite.b",
                    "execution_id": "root-b", "parent_execution_id": "",
                    "root_execution_id": "root-b", "component_id": "root",
                }),
                ("child-b.events.jsonl", {
                    "pipeline_definition_id": "oneflow.pipeline.shared",
                    "execution_id": "shared-child", "parent_execution_id": "root-b",
                    "root_execution_id": "root-b", "component_id": "shared_component",
                }),
            ]
            for name, context in contexts:
                path = root / name
                records = []
                for event_kind, status in (("stage_start", "RUNNING"), ("stage_end", "PASS")):
                    record = event("cpp", implementation_id="composite", status=status)
                    record.update({"version": 2, "event": event_kind, **context})
                    records.append(record)
                path.write_text("".join(json.dumps(item) + "\n" for item in records),
                                encoding="utf-8")
            report = scan_implementation_logs(root)
            self.assertEqual(len(report["implementations"]), 2)
            for item in report["implementations"]:
                self.assertEqual(item["status"], "INVALID")
                child_reports = [
                    evidence for evidence in item["event_files"]
                    if any("execution_id is reused across different root executions" in issue
                           for issue in evidence["issues"])
                ]
                self.assertEqual(len(child_reports), 1)



    def test_failed_core_stage_cannot_be_reported_as_pass(self):
        with tempfile.TemporaryDirectory() as temporary:
            root = Path(temporary)
            path = root / "route" / "cpp" / "events" / "volume.events.jsonl"
            path.parent.mkdir(parents=True)
            records = []
            for event_kind, status in (("stage_start", "RUNNING"), ("stage_end", "FAIL")):
                record = event("cpp", stage="volume_mesh_generation", status=status)
                record["event"] = event_kind
                records.append(record)
            path.write_text("".join(json.dumps(item) + "\n" for item in records),
                            encoding="utf-8")
            inspected = inspect_event_file(path)
            self.assertEqual(inspected["status"], "INCOMPLETE")
            self.assertEqual(inspected["failed_stages"], ["volume_mesh_generation"])
            report = scan_implementation_logs(root)
            self.assertEqual(report["status"], "DIAGNOSTICS_REQUIRED")
            self.assertEqual(report["implementations"][0]["classification"], "C++")
            self.assertEqual(report["implementations"][0]["status"], "INCOMPLETE")
            self.assertTrue(any("CORE stage volume_mesh_generation failed" in item
                                for item in report["diagnostics"]))

    def test_interrupted_core_stage_cannot_be_reported_as_pass(self):
        with tempfile.TemporaryDirectory() as temporary:
            root = Path(temporary)
            path = root / "route" / "cpp" / "events" / "volume.events.jsonl"
            path.parent.mkdir(parents=True)
            records = []
            for event_kind, status in (("stage_start", "RUNNING"), ("stage_end", "INTERRUPTED")):
                record = event("cpp", stage="volume_mesh_generation", status=status)
                record["event"] = event_kind
                records.append(record)
            path.write_text("".join(json.dumps(item) + "\n" for item in records),
                            encoding="utf-8")
            inspected = inspect_event_file(path)
            self.assertEqual(inspected["status"], "INCOMPLETE")
            self.assertEqual(inspected["interrupted_stages"], ["volume_mesh_generation"])
            report = scan_implementation_logs(root)
            self.assertEqual(report["status"], "DIAGNOSTICS_REQUIRED")
            self.assertEqual(report["implementations"][0]["status"], "INCOMPLETE")
            self.assertTrue(any("CORE stage volume_mesh_generation was interrupted" in item
                                for item in report["diagnostics"]))

    def test_declared_route_contract_reports_missing_core_stages(self):
        with tempfile.TemporaryDirectory() as temporary:
            root = Path(temporary)
            event_dir = root / "occ_to_stl" / "cpp" / "events"
            event_dir.mkdir(parents=True)
            path = event_dir / "surface_export.events.jsonl"
            with ImplementationStageEvent(
                path, "surface_export", language="cpp", implementation_id="oecd_nea_vattenfall.occ_to_stl",
                module="tools.verification.test_implementation_detection",
            ):
                pass

            report = scan_implementation_logs(
                root, {"source_geometry_generation", "surface_export",
                       "surface_validation", "volume_mesh_generation"}
            )
            implementation = report["implementations"][0]
            self.assertEqual(report["status"], "DIAGNOSTICS_REQUIRED")
            self.assertEqual(implementation["classification"], "C++")
            self.assertEqual(implementation["status"], "INCOMPLETE")
            self.assertEqual(
                implementation["missing_stages"],
                ["source_geometry_generation", "surface_validation", "volume_mesh_generation"],
            )
            self.assertTrue(any(
                "required CORE stage has no event evidence: surface_validation" in item
                for item in report["diagnostics"]
            ))

    def test_unconfigured_scan_keeps_language_only_semantics(self):
        with tempfile.TemporaryDirectory() as temporary:
            root = Path(temporary)
            path = root / "manual_stl" / "cpp" / "events" / "volume.events.jsonl"
            with ImplementationStageEvent(
                path, "volume_mesh_generation", language="cpp", implementation_id="oecd_nea_vattenfall.manual_stl",
                module="tools.verification.test_implementation_detection",
            ):
                pass
            report = scan_implementation_logs(root)
            self.assertEqual(report["status"], "PASS")
            self.assertEqual(report["implementations"][0]["classification"], "C++")
            self.assertEqual(report["implementations"][0]["missing_stages"], [])



    def test_lifecycle_status_contract_rejects_invalid_start_and_end_statuses(self):
        cases = (
            (("stage_start", "PASS"), ("stage_end", "PASS")),
            (("stage_start", "RUNNING"), ("stage_end", "RUNNING")),
            (("stage_start", "RUNNING"), ("stage_end", "UNKNOWN")),
        )
        for lifecycle in cases:
            with self.subTest(lifecycle=lifecycle), tempfile.TemporaryDirectory() as temporary:
                path = Path(temporary) / "events.events.jsonl"
                records = []
                for event_kind, status in lifecycle:
                    record = event("cpp", stage="surface_validation", status=status)
                    record["event"] = event_kind
                    records.append(record)
                path.write_text(
                    "".join(json.dumps(item) + "\n" for item in records),
                    encoding="utf-8",
                )
                report = inspect_event_file(path)
                self.assertEqual(report["status"], "INVALID")

    def test_end_without_start_is_incomplete(self):
        with tempfile.TemporaryDirectory() as temporary:
            path = Path(temporary) / "events.events.jsonl"
            record = event("cpp", stage="surface_validation", status="PASS")
            record["event"] = "stage_end"
            path.write_text(json.dumps(record) + "\n", encoding="utf-8")
            report = inspect_event_file(path)
            self.assertEqual(report["status"], "INCOMPLETE")

    def test_scanner_accepts_one_or_many_arbitrarily_named_event_streams(self):
        for stream_count in (1, 3):
            with self.subTest(stream_count=stream_count):
                with tempfile.TemporaryDirectory() as temporary:
                    root = Path(temporary)
                    event_dir = (
                        root / "pipe_bend" / "90_degree" / "occ_to_stl"
                        / "automatic_tetrahedra" / "main_left_branch_inlets"
                        / "cpp" / "stl_to_gmsh" / "events"
                    )
                    event_dir.mkdir(parents=True)
                    stages = (
                        "source_geometry_generation",
                        "surface_export",
                        "volume_mesh_generation",
                    )
                    for index, stage in enumerate(stages):
                        if stream_count == 1:
                            path = event_dir / "producer_bundle.events.jsonl"
                        else:
                            path = event_dir / f"producer_part_{index}.events.jsonl"
                        records = []
                        for kind, status in (
                            ("stage_start", "RUNNING"),
                            ("stage_end", "PASS"),
                        ):
                            record = event(
                                "cpp",
                                implementation_id="pipe_bend.90_degree.occ_to_stl",
                                stage=stage,
                                status=status,
                            )
                            record["event"] = kind
                            records.append(record)
                        with path.open("a", encoding="utf-8") as stream:
                            stream.write(
                                "".join(json.dumps(record) + "\n" for record in records)
                            )

                    report = scan_implementation_logs(root, expected_stages=set(stages))
                    self.assertEqual(report["event_file_count"], stream_count)
                    self.assertEqual(len(report["implementations"]), 1)
                    implementation = report["implementations"][0]
                    self.assertEqual(implementation["classification"], "C++")
                    self.assertEqual(implementation["status"], "C++")
                    self.assertEqual(set(implementation["observed_stages"]), set(stages))
                    self.assertEqual(len(implementation["event_files"]), stream_count)



if __name__ == "__main__":
    unittest.main()
