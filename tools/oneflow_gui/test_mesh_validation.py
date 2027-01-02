"""Mesh-to-CFD validation Case catalog and graph tests."""

from __future__ import annotations

import copy
import hashlib
import json
import os
import sys
import tempfile
import unittest
from unittest import mock
from types import SimpleNamespace
from pathlib import Path

os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")

from PySide6.QtCore import Qt
from PySide6.QtWidgets import QApplication

_QT_APPLICATION = QApplication.instance() or QApplication([])

from tools.oneflow_gui.mesh_validation import (
    build_mesh_validation_cases, cfd_template_choices, mesh_case_choices, mesh_case_groups,
    mesh_case_implementation_language, mesh_case_implementation_options,
    mesh_case_runtime_arguments, mesh_case_lifecycle_summary,
    mesh_case_requires_oneflow_executable,
    mesh_case_group_categories,
    mesh_validation_workspace, project_mesh_validation_workspace,
    reset_mesh_validation_workspace, create_mesh_validation_run_workspace,
    prepare_mesh_validation_run_workspace,
    _copy_existing_mesh, _graph_step_records,
    _mesh_case_command, _mesh_validation_stage_results, run_report_stage_rows,
    _normalize_implementation_event_directory,
    _pipe_tee_required_physical_groups,
    _validate_required_physical_groups, _effective_required_physical_groups,
    _geometry_lineage, geometry_lineage_rows, _project_required_physical_groups,
    _geometry_artifact_lineage_path, _write_geometry_artifact_lineage,
    _read_geometry_artifact_lineage, _downstream_lineage_artifacts,
    _collect_run_artifacts, _artifact_file_state, _sha256_file, native_mesh_validation_rows,
    _persist_graph_stage_outcomes,
    recover_mesh_validation_run, list_mesh_validation_runs,
)
from tools.oneflow_gui.case_repository import _case_dimension
from tools.oneflow_gui.process_execution import (
    ProcessCleanupOperation, ProcessCleanupResult,
)
from tools.oneflow_gui.workflow_graph_runner import (
    CaseExecutionResult, WorkflowGraphRunResult,
)
from tools.oneflow_gui.execution_progress import (
    PROGRESS_EVENT_PREFIX, parse_progress_event,
)


def _is_cpp_workspace_implementation(implementation: dict) -> bool:
    component = implementation.get("workspace_component")
    return component == "cpp" or (
        component is None
        and implementation.get("kind") == "cpp"
        and implementation.get("id") != "hybrid"
    )


class ImplementationEventDirectoryNormalizationTest(unittest.TestCase):
    def test_event_files_from_results_are_moved_into_single_events_directory(self):
        with tempfile.TemporaryDirectory() as temporary:
            case = Path(temporary)
            results = case / "results"
            results.mkdir()
            (results / "volume_mesh.events.jsonl").write_text('{"event":"stage_end"}\n', encoding="utf-8")
            (results / "implementation_execution.log").write_text("[IMPLEMENTATION][END]\n", encoding="utf-8")
            (results / "mesh.report.json").write_text("{}", encoding="utf-8")
            events = case / "events"
            events.mkdir()
            sentinel = events / "reader-sentinel.txt"
            sentinel.write_text("keep", encoding="utf-8")
            nested = events / "native"
            nested.mkdir()
            (nested / "nested.events.jsonl").write_text('{"event":"nested"}\n', encoding="utf-8")

            result = _normalize_implementation_event_directory(case)

            self.assertEqual(result, events)
            self.assertTrue((events / "volume_mesh.events.jsonl").is_file())
            self.assertTrue((events / "implementation_execution.log").is_file())
            self.assertEqual(sentinel.read_text(encoding="utf-8"), "keep")
            self.assertTrue((nested / "nested.events.jsonl").is_file())
            self.assertTrue((results / "mesh.report.json").is_file())
            self.assertFalse((results / "volume_mesh.events.jsonl").exists())
            self.assertFalse((results / "implementation_execution.log").exists())

    def test_event_files_with_same_name_are_appended_not_overwritten(self):
        with tempfile.TemporaryDirectory() as temporary:
            case = Path(temporary)
            events = case / "events"
            events.mkdir()
            (events / "surface_cut.events.jsonl").write_text('{"part":1}\n', encoding="utf-8")
            results = case / "results"
            results.mkdir()
            (results / "surface_cut.events.jsonl").write_text('{"part":2}\n', encoding="utf-8")

            _normalize_implementation_event_directory(case)

            records = (events / "surface_cut.events.jsonl").read_text(encoding="utf-8").splitlines()
            self.assertEqual(records, ['{"part":1}', '{"part":2}'])
            self.assertFalse((results / "surface_cut.events.jsonl").exists())


class TjunctionPhysicalGroupContractTest(unittest.TestCase):
    def test_oecd_vattenfall_case_requires_distinct_inlet_physical_groups(self):
        from tools.oneflow_gui.mesh_validation import _catalog
        root = Path(__file__).resolve().parents[2]
        catalog = _catalog(root)
        case = next(
            item for item in catalog["cases"]
            if item["id"] == "stl_to_gmsh_pipe_tee_oecd_nea_vattenfall"
        )
        required = {
            (item["dimension"], item["name"])
            for item in case["required_physical_groups"]
        }
        self.assertEqual(required, {
            (2, "wall"), (2, "main_inflow"), (2, "branch_inflow"),
            (2, "outflow"), (3, "fluid_domain"),
        })
        _validate_required_physical_groups(
            {"physical_groups": [
                {"dimension": dimension, "name": name}
                for dimension, name in required
            ]},
            case,
        )
        with self.assertRaisesRegex(ValueError, "main_inflow"):
            _validate_required_physical_groups(
                {"physical_groups": [
                    {"dimension": 2, "name": "wall"},
                    {"dimension": 2, "name": "branch_inflow"},
                    {"dimension": 2, "name": "outflow"},
                    {"dimension": 3, "name": "fluid_domain"},
                ]},
                case,
            )

    def test_oecd_t_junction_workspaces_use_cpp_and_python_directory_names(self):
        root = Path(__file__).resolve().parents[2]
        from tools.oneflow_gui.mesh_validation import _catalog
        catalog = _catalog(root)
        case_ids = (
            "stl_to_gmsh_pipe_tee_oecd_nea_vattenfall",
            "stl_to_gmsh_pipe_tee_oecd_nea_vattenfall_occ_to_stl",
            "stl_to_gmsh_pipe_tee_oecd_nea_vattenfall_manual_stl",
            "stl_to_gmsh_pipe_tee_oecd_nea_vattenfall_generic_planar_cut",
        )
        with tempfile.TemporaryDirectory() as temporary:
            user_paths = SimpleNamespace(mesh_validation=Path(temporary))
            implementation_workspaces = []
            with mock.patch(
                "tools.oneflow_gui.mesh_validation.UserDataPaths.discover",
                return_value=user_paths,
            ):
                for case_id in case_ids:
                    entry = next(item for item in catalog["cases"] if item["id"] == case_id)
                    for implementation in entry["execution"]["implementations"]:
                        workspace = mesh_validation_workspace(
                            root, case_id, "main_left_branch_inlets",
                            implementation["id"],
                        )
                        self.assertEqual(
                            workspace.name,
                            implementation.get("workspace_component", implementation["kind"]),
                        )
                        self.assertEqual(workspace.parent.name, "main_left_branch_inlets")
                        implementation_workspaces.append(workspace)

                self.assertEqual(len(implementation_workspaces), 12)
                self.assertEqual(len(set(implementation_workspaces)), 12)
                self.assertEqual(
                    {workspace.name for workspace in implementation_workspaces},
                    {"python", "hybrid", "cpp"},
                )

                baseline = mesh_validation_workspace(
                    root,
                    "stl_to_gmsh_pipe_tee_oecd_nea_vattenfall_generic_planar_cut",
                    "main_left_branch_inlets",
                    "python_reference",
                )
                self.assertEqual(baseline.parts[-5:], (
                    "oecd_nea_vattenfall", "generic_planar_cut",
                    "automatic_tetrahedra", "main_left_branch_inlets", "python",
                ))

    def test_t_junction_stl_project_uses_generic_groups_and_requires_three_port_subregions(self):
        root = Path(__file__).resolve().parents[2]
        from tools.oneflow_gui.mesh_validation import _catalog
        catalog = _catalog(root)
        case_ids = (
            "stl_to_gmsh_pipe_tee_oecd_nea_vattenfall_occ_to_stl",
            "stl_to_gmsh_pipe_tee_oecd_nea_vattenfall_manual_stl",
            "stl_to_gmsh_pipe_tee_oecd_nea_vattenfall_generic_planar_cut",
            "stl_to_gmsh_pipe_tee_circular_duct_occ_to_stl",
            "stl_to_gmsh_pipe_tee_circular_duct_manual_stl",
            "stl_to_gmsh_pipe_tee_circular_duct_generic_planar_cut",
        )
        valid_subregion_sets = (
            ["main_inflow", "branch_inflow", "main_outflow"],
            ["main_left_inflow", "main_right_inflow", "branch_outflow"],
            ["main_left_outflow", "main_right_outflow", "branch_inflow"],
        )
        expected_groups = {
            (2, "wall"), (2, "inflow"), (2, "outflow"),
            (3, "fluid_domain"),
        }
        for case_id in case_ids:
            tee = next(item for item in catalog["cases"] if item["id"] == case_id)
            for subregions in valid_subregion_sets:
                project = {
                    "geometry": (
                        "pipe_tee_oecd_nea_vattenfall"
                        if tee["geometry_variant"] == "oecd_nea_vattenfall"
                        else "circular_duct_comparison_pipe_tee"
                    ),
                    "boundary_regions": ["wall", "inflow", "outflow"],
                    "boundary_subregions": subregions,
                }
                required = _effective_required_physical_groups(tee, project)
                self.assertEqual(
                    {(item["dimension"], item["name"]) for item in required},
                    expected_groups,
                    case_id,
                )
                _validate_required_physical_groups(
                    {"physical_groups": [
                        {"dimension": 2, "name": "wall"},
                        {"dimension": 2, "name": "inflow"},
                        {"dimension": 2, "name": "outflow"},
                        {"dimension": 3, "name": "fluid_domain"},
                    ]},
                    {"required_physical_groups": required},
                )

            project = {
                "geometry": (
                    "pipe_tee_oecd_nea_vattenfall"
                    if tee["geometry_variant"] == "oecd_nea_vattenfall"
                    else "circular_duct_comparison_pipe_tee"
                ),
                "boundary_regions": ["wall", "inflow", "outflow"],
                "boundary_subregions": ["port_a", "port_b", "port_c"],
            }
            with self.assertRaisesRegex(ValueError, "all three named port subregions"):
                _effective_required_physical_groups(tee, project)
            project["boundary_subregions"] = ["main_left_inflow"]
            with self.assertRaisesRegex(ValueError, "all three named port subregions"):
                _effective_required_physical_groups(tee, project)

    def test_occ_native_project_manifest_does_not_override_port_physical_groups(self):
        root = Path(__file__).resolve().parents[2]
        from tools.oneflow_gui.mesh_validation import _catalog, _pipe_tee_required_physical_groups
        catalog = _catalog(root)
        tee = next(
            item for item in catalog["cases"]
            if item["id"] == "stl_to_gmsh_pipe_tee_oecd_nea_vattenfall"
        )
        # The project is created from the companion STL, so its boundary
        # manifest contains aggregate STL regions. The MSH itself, however,
        # came directly from OCC and must retain mode-specific port groups.
        project = {
            "geometry": "pipe_tee_oecd_nea_vattenfall",
            "boundary_regions": ["wall", "inflow", "outflow"],
            "boundary_subregions": [
                "main_left_inflow", "main_right_inflow", "branch_outflow"
            ],
        }
        for mode in ("main_left_branch_inlets", "main_inlets", "branch_inlet"):
            expected = _pipe_tee_required_physical_groups(mode)
            native_entry = {**tee, "required_physical_groups": expected}
            required = _effective_required_physical_groups(native_entry, project)
            self.assertEqual(required, expected)
            _validate_required_physical_groups(
                {"physical_groups": [
                    {"dimension": item["dimension"], "name": item["name"]}
                    for item in expected
                ]},
                {"required_physical_groups": required},
            )

    def test_pipe_tee_catalog_separates_comparison_and_oecd_geometry_families(self):
        root = Path(__file__).resolve().parents[2]
        from tools.oneflow_gui.mesh_validation import _catalog
        catalog = _catalog(root)
        choices = dict(mesh_case_choices(root))
        circular = {
            "stl_to_gmsh_pipe_tee_circular_duct_occ_native",
            "stl_to_gmsh_pipe_tee_circular_duct_occ_to_stl",
            "stl_to_gmsh_pipe_tee_circular_duct_manual_stl",
            "stl_to_gmsh_pipe_tee_circular_duct_generic_planar_cut",
        }
        oecd = {
            "stl_to_gmsh_pipe_tee_oecd_nea_vattenfall",
            "stl_to_gmsh_pipe_tee_oecd_nea_vattenfall_occ_to_stl",
            "stl_to_gmsh_pipe_tee_oecd_nea_vattenfall_manual_stl",
            "stl_to_gmsh_pipe_tee_oecd_nea_vattenfall_generic_planar_cut",
        }
        square = {
            "stl_to_gmsh_pipe_tee_square_duct",
            "stl_to_gmsh_pipe_tee_square_duct_occ_native",
            "stl_to_gmsh_pipe_tee_square_duct_occ_to_stl",
            "stl_to_gmsh_pipe_tee_square_duct_generic_planar_cut",
        }
        pipe_tee_ids = {
            case_id for case_id in choices
            if case_id.startswith("stl_to_gmsh_pipe_tee")
        }
        self.assertEqual(pipe_tee_ids, circular | oecd | square)
        by_id = {item["id"]: item for item in catalog["cases"]}
        self.assertEqual(
            {by_id[item]["geometry_variant"] for item in circular},
            {"circular_duct"},
        )
        self.assertEqual(
            {by_id[item]["geometry_variant"] for item in oecd},
            {"oecd_nea_vattenfall"},
        )
        self.assertEqual(
            {by_id[item]["geometry_variant"] for item in square},
            {"square_duct"},
        )
        for case_id in square:
            implementations = by_id[case_id]["execution"]["implementations"]
            self.assertEqual(
                {item["id"] for item in implementations},
                {"python_reference", "hybrid", "native_cpp_geometry"},
            )
            cpp = next(item for item in implementations if item["id"] == "native_cpp_geometry")
            self.assertEqual(cpp["kind"], "cpp")
            self.assertEqual(cpp["implementation_status"], "Implemented")
            self.assertTrue((root / cpp["script"]).is_file())
        ordered_3d_ids = [
            case_id
            for case_id, _title in next(
                cases for dimension, cases in mesh_case_groups(root)
                if dimension == "3D"
            )
        ]
        square_routes_in_display_order = (
            "stl_to_gmsh_pipe_tee_square_duct",
            "stl_to_gmsh_pipe_tee_square_duct_occ_native",
            "stl_to_gmsh_pipe_tee_square_duct_occ_to_stl",
            "stl_to_gmsh_pipe_tee_square_duct_generic_planar_cut",
        )
        square_start = ordered_3d_ids.index(square_routes_in_display_order[0])
        self.assertEqual(
            ordered_3d_ids[square_start:square_start + len(square_routes_in_display_order)],
            list(square_routes_in_display_order),
            "Square Duct routes must be adjacent and ordered together in Mesh-to-CFD Validation.",
        )
        self.assertTrue(all("/circular_duct/automatic_tetrahedra/" in by_id[item]["directory"] for item in circular))
        self.assertTrue(all("/oecd_nea_vattenfall/automatic_tetrahedra/" in by_id[item]["directory"] for item in oecd))
        self.assertFalse(any(
            item.get("id") == "stl_to_gmsh_pipe_tee_stl_regions"
            for item in catalog.get("mesh_validation_inputs", [])
        ))
        self.assertTrue(all(choices[item].strip() for item in circular | oecd))

        manual = by_id["stl_to_gmsh_pipe_tee_circular_duct_manual_stl"]
        generic_cut = by_id["stl_to_gmsh_pipe_tee_circular_duct_generic_planar_cut"]

        # Every circular-duct C++ route is launched directly through the native
        # CLI. Manual STL deliberately shares the OCC-to-STL command for this
        # case only; its Python and Hybrid references remain separate.
        expected_native_commands = {
            "stl_to_gmsh_pipe_tee_circular_duct_occ_native":
                "circular-tee-occ-native-case",
            "stl_to_gmsh_pipe_tee_circular_duct_occ_to_stl":
                "circular-tee-occ-stl-volume-case",
            "stl_to_gmsh_pipe_tee_circular_duct_manual_stl":
                "circular-tee-occ-stl-volume-case",
            "stl_to_gmsh_pipe_tee_circular_duct_generic_planar_cut":
                "circular-tee-generic-planar-cut-volume",
        }
        for case_id, expected_command in expected_native_commands.items():
            native_cpp = next(
                item for item in by_id[case_id]["execution"]["implementations"]
                if item["id"] == "native_cpp_geometry"
            )
            self.assertEqual(native_cpp["kind"], "cpp")
            self.assertEqual(native_cpp["runner"], "native_cli")
            self.assertEqual(native_cpp["command"], expected_command)
            self.assertEqual(native_cpp["work_languages"], ["cpp"])
            self.assertNotIn("script", native_cpp)
        self.assertEqual(
            expected_native_commands[
                "stl_to_gmsh_pipe_tee_circular_duct_manual_stl"
            ],
            expected_native_commands[
                "stl_to_gmsh_pipe_tee_circular_duct_occ_to_stl"
            ],
        )
        self.assertIn("temporary OCC → STL alias", manual["title"])
        self.assertEqual(
            manual["geometry_provenance"]["generator"],
            "Temporary alias of the OCC → STL route",
        )
        self.assertIn("same OCC → STL method", generic_cut["geometry_provenance"]["notes"])
        self.assertIn("three-plane STL cutter", generic_cut["geometry_provenance"]["notes"])

    def test_case_contract_takes_precedence_over_legacy_project_regions(self):
        root = Path(__file__).resolve().parents[2]
        from tools.oneflow_gui.mesh_validation import _catalog
        catalog = _catalog(root)
        tee = next(
            item for item in catalog["cases"]
            if item["id"] == "stl_to_gmsh_pipe_tee_oecd_nea_vattenfall"
        )
        legacy_project = {"boundary_regions": ["wall", "inflow", "outflow"]}
        self.assertEqual(
            _effective_required_physical_groups(tee, legacy_project),
            tee["required_physical_groups"],
        )
        generic_case = {"id": "generic_stl_project"}
        self.assertEqual(
            _effective_required_physical_groups(generic_case, legacy_project),
            [
                {"name": "wall", "dimension": 2},
                {"name": "inflow", "dimension": 2},
                {"name": "outflow", "dimension": 2},
                {"name": "fluid_domain", "dimension": 3},
            ],
        )


    def test_square_duct_stl_routes_require_mode_specific_port_physical_groups(self):
        from tools.oneflow_gui.mesh_validation import _catalog

        root = Path(__file__).resolve().parents[2]
        catalog = _catalog(root)
        route_ids = (
            "stl_to_gmsh_pipe_tee_square_duct",
            "stl_to_gmsh_pipe_tee_square_duct_occ_to_stl",
            "stl_to_gmsh_pipe_tee_square_duct_generic_planar_cut",
        )
        for mode in ("main_left_branch_inlets", "main_inlets", "branch_inlet"):
            expected = _pipe_tee_required_physical_groups(mode)
            for case_id in route_ids:
                entry = next(item for item in catalog["cases"] if item["id"] == case_id)
                selected_entry = {**entry, "required_physical_groups": expected}
                project = {
                    **entry,
                    "boundary_regions": ["wall", "inflow", "outflow"],
                    "boundary_subregions": [
                        item["name"] for item in expected
                        if item["dimension"] == 2 and item["name"] != "wall"
                    ],
                }
                self.assertEqual(
                    _effective_required_physical_groups(selected_entry, project),
                    expected,
                    f"{case_id} / {mode}",
                )


class RunArtifactInventoryTest(unittest.TestCase):
    def test_inventory_records_relative_paths_sizes_hashes_and_categories(self):
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            files = {
                "stl_to_gmsh/input/model.stl": b"geometry",
                "stl_to_gmsh/results/model.msh": b"mesh",
                "gmsh_to_cgns/results/model.cgns": b"cgns",
                "oneflow_cfd_solve/results/residual.dat": b"residual",
                "oneflow_cfd_solve/results/solver.log": b"log",
                "gmsh_to_cgns/results/mesh-validation.json": b"{}",
                "misc/custom.bin": b"other",
            }
            for relative, payload in files.items():
                path = root / relative
                path.parent.mkdir(parents=True, exist_ok=True)
                path.write_bytes(payload)
            report_path = root / "mesh-validation-report.json"
            report_path.write_text("{}", encoding="utf-8")
            (root / ".temporary.tmp").write_text("temporary", encoding="utf-8")

            records = _collect_run_artifacts(root, report_path)
            by_path = {item["path"]: item for item in records}

            self.assertEqual(set(by_path), set(files))
            self.assertEqual(by_path["stl_to_gmsh/input/model.stl"]["category"], "Geometry")
            self.assertEqual(by_path["stl_to_gmsh/results/model.msh"]["category"], "Volume Mesh")
            self.assertEqual(by_path["gmsh_to_cgns/results/model.cgns"]["category"], "Volume Mesh")
            self.assertEqual(by_path["oneflow_cfd_solve/results/residual.dat"]["category"], "CFD Results")
            self.assertEqual(by_path["oneflow_cfd_solve/results/solver.log"]["category"], "Logs")
            self.assertEqual(by_path["gmsh_to_cgns/results/mesh-validation.json"]["category"], "Reports")
            self.assertEqual(by_path["misc/custom.bin"]["category"], "Other")
            self.assertEqual(by_path["stl_to_gmsh/input/model.stl"]["stage"], "stl_to_gmsh")
            self.assertEqual(by_path["stl_to_gmsh/input/model.stl"]["size_bytes"], len(b"geometry"))
            self.assertEqual(
                by_path["stl_to_gmsh/input/model.stl"]["sha256"],
                hashlib.sha256(b"geometry").hexdigest(),
            )
            self.assertNotIn(str(root), by_path["stl_to_gmsh/input/model.stl"]["path"])
            self.assertNotIn("mesh-validation-report.json", by_path)

    def test_existing_mesh_staging_preserves_native_report_and_gui_evidence(self):
        validation = {
            "validator_id": "geometry.circular_t_junction.boolean_union_containment",
            "status": "PASS",
            "message": "Native C++ containment validation passed.",
            "evidence": {"tetrahedra_checked": 1448, "tolerance_m": 1.0e-6},
        }
        native_report = {
            "schema": "oneflow.native-volume-mesh-report",
            "version": 1,
            "status": "validated",
            "validations": [validation],
        }
        for report_style in ("stem", "mesh_suffix"):
            with self.subTest(report_style=report_style), tempfile.TemporaryDirectory() as directory:
                root = Path(directory)
                source = root / "source/model.msh"
                source.parent.mkdir(parents=True)
                source.write_bytes(b"native C++ mesh")
                source_report = (
                    source.with_suffix(".report.json")
                    if report_style == "stem"
                    else Path(f"{source}.report.json")
                )
                source_report.write_text(
                    json.dumps(native_report), encoding="utf-8"
                )
                run_root = root / "run"
                destination = run_root / "stl_to_gmsh/results/model.msh"

                _copy_existing_mesh(source, destination)

                staged_report = (
                    destination.with_suffix(".report.json")
                    if report_style == "stem"
                    else Path(f"{destination}.report.json")
                )
                self.assertTrue(destination.is_file())
                self.assertEqual(
                    json.loads(staged_report.read_text(encoding="utf-8")),
                    native_report,
                )
                report_path = run_root / "mesh-validation-report.json"
                manifest = _collect_run_artifacts(run_root, report_path)
                shared_report = {
                    "artifacts": {
                        "run_directory": str(run_root),
                        "files": manifest,
                    }
                }
                rows = native_mesh_validation_rows(shared_report)
                self.assertEqual(len(rows), 1)
                self.assertEqual(rows[0]["kind"], "validation")
                self.assertEqual(rows[0]["validator_id"], validation["validator_id"])
                self.assertEqual(rows[0]["status"], "PASS")
                self.assertEqual(rows[0]["evidence"], validation["evidence"])
                self.assertIn(staged_report.relative_to(run_root).as_posix(),
                              {item["path"] for item in manifest})

    def test_artifact_paths_report_available_missing_and_reject_escape_paths(self):
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            present = root / "results/mesh.msh"
            present.parent.mkdir()
            present.write_bytes(b"mesh")
            self.assertEqual(
                _artifact_file_state("results/mesh.msh", root)[0], "Available"
            )
            self.assertEqual(
                _artifact_file_state("results/missing.cgns", root)[0], "Missing"
            )
            self.assertEqual(
                _artifact_file_state("../../outside.txt", root),
                ("Unsafe path", None),
            )
            self.assertEqual(
                _artifact_file_state("results/mesh.msh", None),
                ("Unresolved", None),
            )

    def test_sha256_streaming_matches_standard_digest_for_large_file(self):
        with tempfile.TemporaryDirectory() as directory:
            path = Path(directory) / "large.mesh"
            payload = b"OneFLOW mesh evidence" * 100_000
            path.write_bytes(payload)
            self.assertEqual(_sha256_file(path), hashlib.sha256(payload).hexdigest())

    def test_inventory_skips_symlinks_and_missing_run_directories(self):
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory) / "run"
            self.assertEqual(_collect_run_artifacts(root), [])
            root.mkdir()
            target = root / "target.dat"
            target.write_text("data", encoding="utf-8")
            link = root / "link.dat"
            try:
                link.symlink_to(target)
            except (OSError, NotImplementedError):
                self.skipTest("Symlinks are unavailable in this environment.")
            self.assertEqual(
                [item["path"] for item in _collect_run_artifacts(root)],
                ["target.dat"],
            )


class RecoverMeshValidationRunTest(unittest.TestCase):
    def test_graph_final_outcomes_override_preliminary_stage_log_status(self):
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            log = root / "stl_to_gmsh/results/mesh-validation.log"
            log.parent.mkdir(parents=True)
            log.write_text(
                '$ ["gmsh", "model.geo"]\n'
                "[stl_to_gmsh] succeeded: Process returned zero.\n",
                encoding="utf-8",
            )
            plan = SimpleNamespace(steps=[
                SimpleNamespace(
                    case_id="stl_to_gmsh",
                    runtime_directory=Path("stl_to_gmsh"),
                ),
                SimpleNamespace(
                    case_id="gmsh_to_cgns",
                    runtime_directory=Path("gmsh_to_cgns"),
                ),
            ])
            result = SimpleNamespace(cases=[
                CaseExecutionResult(
                    "stl_to_gmsh", "failed",
                    "Declared output artifacts were not produced: mesh.cgns",
                ),
                CaseExecutionResult(
                    "gmsh_to_cgns", "skipped", "Blocked by unsuccessful dependencies.",
                ),
            ])

            _persist_graph_stage_outcomes(result, plan, root)
            report = recover_mesh_validation_run(root)

            self.assertEqual(report["stages"]["mesh_generation"]["status"], "FAIL")
            self.assertIn("Declared output artifacts", report["stages"]["mesh_generation"]["message"])
            self.assertEqual(report["stages"]["gmsh_to_cgns"]["status"], "NOT_RUN")
            self.assertEqual(report["steps"][1]["status"], "skipped")

    def test_stage_log_serialization_persists_terminal_outcome(self):
        from tools.oneflow_gui.mesh_validation import _format_mesh_validation_stage_log

        rendered = _format_mesh_validation_stage_log(
            "gmsh_to_cgns", ["OneFLOW.exe", "r", "case"],
            ["Converting mesh...", "Conversion complete."],
            "succeeded", "CGNS file created.",
        )
        self.assertIn('$ ["OneFLOW.exe", "r", "case"]\n', rendered)
        self.assertTrue(rendered.endswith(
            "[gmsh_to_cgns] succeeded: CGNS file created.\n"
        ))

    def test_recovers_terminal_stage_states_metrics_and_verified_lineage(self):
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            producer_log = root / "stl_to_gmsh/results/mesh-validation.log"
            producer_log.parent.mkdir(parents=True)
            producer_log.write_text(
                '$ ["gmsh", "model.geo"]\n'
                "[stl_to_gmsh] succeeded: Mesh generated and validated.\n",
                encoding="utf-8",
            )
            cgns_log = root / "gmsh_to_cgns/results/mesh-validation.log"
            cgns_log.parent.mkdir(parents=True)
            cgns_log.write_text(
                '$ ["OneFLOW.exe", "r", "gmsh_to_cgns"]\n'
                "[gmsh_to_cgns] failed: Conversion rejected an invalid element.\n",
                encoding="utf-8",
            )
            mesh_report = root / "stl_to_gmsh/results/mesh-validation.json"
            mesh_report.write_text(
                json.dumps({
                    "nodes": 120,
                    "elements": 240,
                    "tetrahedron_elements": 180,
                    "tetrahedron_quality": {
                        "minimum_quality": 0.25,
                        "mean_quality": 0.72,
                        "minimum_volume": 0.001,
                        "total_volume": 1.5,
                        "quality_percentiles": {
                            "p05": 0.31, "p50": 0.74, "p95": 0.93,
                        },
                        "quality_below_threshold_counts": {
                            "0.1": 0, "0.2": 2, "0.3": 8,
                        },
                    },
                    "physical_groups": [{"name": "fluid"}],
                }),
                encoding="utf-8",
            )
            cgns = root / "gmsh_to_cgns/results/mesh.cgns"
            cgns.write_bytes(b"cgns")
            lineage = {
                "provenance": {"kind": "generated", "notes": "Verified source."},
                "source_representation": {"format": "STL", "sha256": "a" * 64},
            }
            _write_geometry_artifact_lineage(cgns, "CGNS volume mesh", lineage)
            (root / "mesh-validation-console.log").write_text(
                "durable console output\n", encoding="utf-8"
            )

            report = recover_mesh_validation_run(root)

            self.assertEqual(report["status"], "recovered")
            self.assertIsNone(report["exit_code"])
            self.assertEqual(report["stages"]["mesh_generation"]["status"], "PASS")
            self.assertEqual(report["stages"]["gmsh_to_cgns"]["status"], "FAIL")
            self.assertEqual(report["stages"]["cgns_to_oneflow"]["status"], "NOT_CHECKED")
            self.assertEqual(report["metrics"], {
                "nodes": 120,
                "elements": 240,
                "tetrahedron_elements": 180,
                "tetrahedron_mean_ratio_minimum": 0.25,
                "tetrahedron_mean_ratio_mean": 0.72,
                "tetrahedron_minimum_volume": 0.001,
                "tetrahedron_total_volume": 1.5,
                "tetrahedron_mean_ratio_p05": 0.31,
                "tetrahedron_mean_ratio_p50": 0.74,
                "tetrahedron_mean_ratio_p95": 0.93,
                "tetrahedron_mean_ratio_below_0_1_count": 0,
                "tetrahedron_mean_ratio_below_0_2_count": 2,
                "tetrahedron_mean_ratio_below_0_3_count": 8,
                "physical_group_count": 1,
            })
            self.assertEqual(report["geometry_lineage"]["provenance"]["kind"], "generated")
            self.assertEqual(report["recovery"]["verified_geometry_sidecars"], 1)
            self.assertTrue(any(
                item["path"] == "mesh-validation-console.log"
                for item in report["artifacts"]["files"]
            ))

    def test_older_stage_logs_recover_terminal_status_from_console_log(self):
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            stage_log = root / "stl_to_gmsh/results/mesh-validation.log"
            stage_log.parent.mkdir(parents=True)
            stage_log.write_text(
                '$ ["gmsh", "model.geo"]\nRaw Gmsh output only.\n',
                encoding="utf-8",
            )
            (root / "mesh-validation-console.log").write_text(
                "[stl_to_gmsh] succeeded: Legacy run completed.\n",
                encoding="utf-8",
            )

            report = recover_mesh_validation_run(root)

            self.assertEqual(report["stages"]["mesh_generation"]["status"], "PASS")
            self.assertEqual(report["steps"][0]["message"], "Legacy run completed.")

    def test_run_metadata_restores_case_parameters_without_inventing_outcomes(self):
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            metadata = {
                "schema": "oneflow.mesh-validation-run",
                "version": 1,
                "run_id": "run-123",
                "mesh_case_id": "stl_to_gmsh_sphere",
                "mesh_implementation": "python",
                "mesh_input_mode": "generated_mesh",
                "cfd_template_id": "laminar_flat_plate",
                "max_steps": 2,
                "started_at_utc": "2026-11-25T08:00:00+00:00",
            }
            (root / "mesh-validation-run.json").write_text(
                json.dumps(metadata), encoding="utf-8"
            )

            report = recover_mesh_validation_run(root)

            self.assertEqual(report["run_id"], "run-123")
            self.assertEqual(report["mesh_case_id"], "stl_to_gmsh_sphere")
            self.assertEqual(report["mesh_implementation"], "python")
            self.assertEqual(report["cfd_template_id"], "laminar_flat_plate")
            self.assertEqual(report["max_steps"], 2)
            self.assertEqual(report["recovery"]["run_metadata_status"], "readable")
            self.assertEqual(report["stages"]["mesh_generation"]["status"], "NOT_CHECKED")

    def test_artifact_presence_alone_never_claims_a_stage_pass(self):
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            mesh = root / "stl_to_gmsh/results/model.msh"
            mesh.parent.mkdir(parents=True)
            mesh.write_bytes(b"mesh")

            report = recover_mesh_validation_run(root)

            self.assertEqual(report["status"], "recovered")
            self.assertEqual(report["stages"]["mesh_generation"]["status"], "NOT_CHECKED")
            self.assertEqual(report["stages"]["gmsh_to_cgns"]["status"], "NOT_CHECKED")
            self.assertEqual(len(report["steps"]), 4)
            self.assertTrue(all(item["status"] == "unknown" for item in report["steps"]))

    def test_recovers_existing_mesh_input_stage_name(self):
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            log = root / "stl_to_gmsh/results/mesh-validation.log"
            log.parent.mkdir(parents=True)
            log.write_text(
                '$ ["<copy-existing-mesh>", "source.msh"]\n'
                "[stl_to_gmsh] succeeded: Existing mesh staged.\n",
                encoding="utf-8",
            )

            report = recover_mesh_validation_run(root)

            self.assertNotIn("mesh_generation", report["stages"])
            self.assertEqual(report["stages"]["existing_msh_input"]["status"], "PASS")


class GeometryArtifactLineageTest(unittest.TestCase):
    def test_lineage_is_persisted_and_verified_for_cgns_and_native_grid(self):
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            cgns = root / "mesh.cgns"
            cgns.write_bytes(b"cgns-bytes")
            lineage = {
                "provenance": {"kind": "unknown", "notes": "Historical source unknown."},
                "source_representation": {"format": "STL", "sha256": "a" * 64},
                "derived_mesh": {"format": "Gmsh MSH", "sha256": "b" * 64},
            }
            cgns_sidecar = _write_geometry_artifact_lineage(
                cgns, "CGNS volume mesh", lineage,
                {"role": "Gmsh MSH", "sha256": "b" * 64},
            )
            cgns_record = _read_geometry_artifact_lineage(cgns)
            self.assertEqual(cgns_record["geometry_lineage"], lineage)
            self.assertEqual(cgns_record["parent_artifact"]["role"], "Gmsh MSH")
            self.assertTrue(cgns_sidecar.is_file())
            self.assertTrue(cgns_sidecar.read_bytes().endswith(b"\n"))
            self.assertNotIn(b"\\n", cgns_sidecar.read_bytes())

            native = root / "mesh.oneflow.grid"
            native.write_bytes(b"native-grid")
            native_sidecar = _write_geometry_artifact_lineage(
                native, "OneFLOW native grid", cgns_record["geometry_lineage"],
                {
                    "role": "CGNS volume mesh",
                    "file_name": cgns.name,
                    "sha256": cgns_record["artifact"]["sha256"],
                },
            )
            native_record = _read_geometry_artifact_lineage(native)
            self.assertEqual(native_record["parent_artifact"]["file_name"], cgns.name)
            self.assertEqual(native_record["geometry_lineage"], lineage)
            self.assertTrue(native_sidecar.is_file())

    def test_lineage_sidecar_is_rejected_after_artifact_changes(self):
        with tempfile.TemporaryDirectory() as directory:
            artifact = Path(directory) / "mesh.cgns"
            artifact.write_bytes(b"original")
            _write_geometry_artifact_lineage(artifact, "CGNS volume mesh", {})
            artifact.write_bytes(b"replaced")
            with self.assertRaisesRegex(ValueError, "checksum mismatch"):
                _read_geometry_artifact_lineage(artifact)


class GeometryLineageTest(unittest.TestCase):
    def test_unknown_historical_source_is_preserved_and_mesh_hash_is_recorded(self):
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            stl = root / "model.stl"
            msh = root / "model.msh"
            stl.write_bytes(b"historical-stl")
            msh.write_bytes(b"derived-mesh")
            entry = {
                "geometry_provenance": {
                    "kind": "unknown",
                    "notes": "Original STL source and generator are not documented.",
                }
            }
            lineage = _geometry_lineage(entry, stl, msh, root)
            self.assertEqual(lineage["provenance"]["kind"], "unknown")
            self.assertNotIn("asset_id", lineage)
            self.assertEqual(lineage["source_representation"]["sha256"],
                             hashlib.sha256(b"historical-stl").hexdigest())
            self.assertEqual(lineage["derived_mesh"]["sha256"],
                             hashlib.sha256(b"derived-mesh").hexdigest())
            downstream = root / "model.cgns"
            downstream.write_bytes(b"cgns")
            lineage = _geometry_lineage(
                entry, stl, msh, root,
                [{"role": "CGNS volume mesh", "format": "CGNS", "path": downstream}],
            )
            rows = geometry_lineage_rows({"geometry_lineage": lineage})
            self.assertEqual(rows[0][1], "UNKNOWN")
            self.assertEqual(rows[-2][0], "Derived volume mesh")
            self.assertEqual(rows[-1][0], "CGNS volume mesh")

    def test_matching_manifest_provides_asset_and_generator_lineage(self):
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            stl = root / "generated.stl"
            stl.write_bytes(b"generated-stl")
            digest = hashlib.sha256(stl.read_bytes()).hexdigest()
            manifest = {
                "schema": "oneflow.stl-geometry-manifest",
                "asset_id": "geometry.sphere.unit",
                "stl_sha256": digest,
                "definition_sha256": "a" * 64,
                "generator": {"name": "oneflow_stl_geometry", "version": "1.0",
                              "source_sha256": "b" * 64},
            }
            stl.with_suffix(".geometry.json").write_text(
                json.dumps(manifest), encoding="utf-8"
            )
            lineage = _geometry_lineage({}, stl, None, root)
            self.assertEqual(lineage["asset_id"], "geometry.sphere.unit")
            self.assertEqual(lineage["provenance"]["kind"], "generated")
            self.assertEqual(lineage["generator"]["source_sha256"], "b" * 64)

    def test_hand_authored_generated_geometry_manifest_is_verified(self):
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            stl = root / "square_tee.stl"
            msh = root / "square_tee.msh"
            stl.write_bytes(b"hand-authored-square-tee")
            msh.write_bytes(b"tetrahedral-mesh")
            digest = hashlib.sha256(stl.read_bytes()).hexdigest()
            stl.with_suffix(".geometry.json").write_text(json.dumps({
                "schema": "oneflow.generated-geometry",
                "version": 1,
                "geometry": "square_duct_pipe_tee",
                "stl_sha256": digest,
                "generator": {
                    "kind": "python",
                    "method": "explicit_planar_facets_no_boolean_intersection",
                },
            }), encoding="utf-8")
            lineage = _geometry_lineage(
                {"geometry_provenance": {"kind": "generated"}},
                stl, msh, root,
            )
            self.assertEqual(lineage["geometry"], "square_duct_pipe_tee")
            self.assertEqual(lineage["provenance"]["kind"], "generated")
            self.assertEqual(
                lineage["generator"]["method"],
                "explicit_planar_facets_no_boolean_intersection",
            )
            self.assertEqual(lineage["derived_mesh"]["parent"], "source_representation")

    def test_occ_native_mesh_lineage_does_not_claim_an_stl_parent(self):
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            msh = root / "pipe_tee.msh"
            stl = root / "pipe_tee.sidecar.stl"
            msh.write_bytes(b"occ-native-mesh")
            stl.write_bytes(b"auxiliary-occ-surface-export")
            entry = {
                "benchmark_family": "pipe_tee",
                "geometry_variant": "circular_duct",
                "geometry_source": "occ_native",
                "volume_mesh_method": "automatic_tetrahedra",
                "port_identities": ["main_left", "main_right", "branch"],
            }
            lineage = _geometry_lineage(entry, stl, msh, root)
            self.assertEqual(lineage["benchmark_identity"]["geometry_source"], "occ_native")
            self.assertEqual(lineage["derived_mesh"]["parent"], "occ_native_geometry")
            self.assertNotIn("source_representation", lineage)
            self.assertIn("auxiliary_surface_export", lineage)

    def test_geometry_lineage_rows_accepts_string_generator_metadata(self):
        rows = geometry_lineage_rows({
            "geometry_lineage": {"generator": "oneflow_stl_geometry"}
        })
        self.assertIn(
            ("Geometry generator", "RECORDED", "oneflow_stl_geometry"),
            rows,
        )

    def test_geometry_lineage_rows_formats_structured_generator_metadata(self):
        rows = geometry_lineage_rows({
            "geometry_lineage": {
                "generator": {
                    "name": "oneflow_stl_geometry",
                    "version": "1.0",
                    "source_sha256": "b" * 64,
                }
            }
        })
        self.assertIn(
            ("Geometry generator", "RECORDED",
             f"oneflow_stl_geometry 1.0 | source SHA-256: {'b' * 64}"),
            rows,
        )

    def test_manifest_with_mismatched_stl_checksum_is_not_trusted(self):
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            stl = root / "tampered.stl"
            stl.write_bytes(b"changed")
            stl.with_suffix(".geometry.json").write_text(json.dumps({
                "schema": "oneflow.stl-geometry-manifest",
                "asset_id": "geometry.sphere.unit",
                "stl_sha256": "0" * 64,
            }), encoding="utf-8")
            lineage = _geometry_lineage({}, stl, None, root)
            self.assertNotIn("asset_id", lineage)
            self.assertEqual(lineage["manifest_status"], "invalid_or_checksum_mismatch")


class MeshValidationCatalogTest(unittest.TestCase):
    def test_project_boundary_regions_become_required_msh_physical_groups(self):
        self.assertEqual(
            _project_required_physical_groups({
                "boundary_regions": ["wall", "inflow", "outflow"]
            }),
            [
                {"name": "wall", "dimension": 2},
                {"name": "inflow", "dimension": 2},
                {"name": "outflow", "dimension": 2},
                {"name": "fluid_domain", "dimension": 3},
            ],
        )
        self.assertEqual(_project_required_physical_groups({}), [])
        with self.assertRaisesRegex(ValueError, "unique names"):
            _project_required_physical_groups({"boundary_regions": ["wall", "wall"]})
        with self.assertRaisesRegex(ValueError, "unsupported"):
            _project_required_physical_groups({"boundary_regions": ["farfield"]})

    def test_runtime_arguments_are_driven_by_case_catalog_metadata(self):
        repository_root = Path(__file__).resolve().parents[2]
        tee_id = "stl_to_gmsh_pipe_tee_oecd_nea_vattenfall"
        self.assertEqual(
            mesh_case_runtime_arguments(
                repository_root, tee_id, {"operating_mode": "branch_inlet"}
            ),
            ("--operating-mode", "branch_inlet"),
        )
        self.assertEqual(
            mesh_case_runtime_arguments(
                repository_root, "stl_to_gmsh_pipe_bend_90_degree",
                {"operating_mode": "branch_inlet"},
            ),
            (),
        )

    def test_runtime_argument_choices_are_validated_from_catalog(self):
        repository_root = Path(__file__).resolve().parents[2]
        with self.assertRaisesRegex(ValueError, "does not accept"):
            mesh_case_runtime_arguments(
                repository_root, "stl_to_gmsh_pipe_tee_oecd_nea_vattenfall",
                {"operating_mode": "unsupported_mode"},
            )

    def test_repository_catalog_routes_generic_3d_mesh_through_cfd_smoke(self):
        repository_root = Path(__file__).resolve().parents[2]
        case_id = "stl_to_gmsh_generic_3d_mesh_handoff"
        catalog = json.loads(
            (repository_root / "grid/case_catalog.json").read_text(encoding="utf-8")
        )
        entry = next(
            item for item in catalog["mesh_validation_inputs"] if item["id"] == case_id
        )
        self.assertEqual(entry["mesh_validation"], "cfd_smoke")
        self.assertEqual(entry["dimension"], 3)
        steps = build_mesh_validation_cases(
            repository_root, case_id, "laminar_flat_plate"
        )
        self.assertEqual(
            [step["id"] for step in steps],
            ["stl_to_gmsh", "gmsh_to_cgns", "cgns_to_oneflow", "oneflow_cfd_solve"],
        )
        self.assertEqual(steps[-1]["runtime_directory"], "oneflow_cfd_solve")
        self.assertEqual(steps[-1]["directory"], "test/cfd/plateuns2dslau2")


    def test_historical_cube_cases_explicitly_declare_unknown_geometry_origin(self):
        repository_root = Path(__file__).resolve().parents[2]
        catalog = json.loads(
            (repository_root / "grid/case_catalog.json").read_text(encoding="utf-8")
        )
        cube_ids = {
            "stl_to_gmsh_cube_single_hex",
            "stl_to_gmsh_python_cube_single_hex",
            "stl_to_gmsh_cube_six_tetrahedra",
            "stl_to_gmsh_python_cube_six_tetrahedra",
            "stl_to_gmsh_cube_automatic_tetrahedra",
            "stl_to_gmsh_python_cube_automatic_tetrahedra",
        }
        entries = {item["id"]: item for item in catalog["cases"]}
        self.assertTrue(cube_ids.issubset(entries))
        for case_id in cube_ids:
            provenance = entries[case_id]["geometry_provenance"]
            self.assertEqual(provenance["kind"], "unknown")
            self.assertIn("unknown", provenance["notes"].lower())
    def setUp(self):
        self.temporary = tempfile.TemporaryDirectory()
        self.root = Path(self.temporary.name)
        (self.root / "grid/stl_to_gmsh/2d/square/single_quad/cpp/script").mkdir(parents=True)
        (self.root / "grid/stl_to_gmsh/2d/square/two_triangles/cpp/script").mkdir(parents=True)
        (self.root / "grid/stl_to_gmsh/2d/square/two_triangles/python").mkdir(parents=True)
        (self.root / "grid/stl_to_gmsh/2d/square/automatic_triangles/cpp/script").mkdir(parents=True)
        (self.root / "grid/stl_to_gmsh/2d/square/automatic_triangles/python").mkdir(parents=True)
        (self.root / "grid/stl_to_gmsh/2d/circle_external_flow/cpp/script").mkdir(parents=True)
        (self.root / "grid/stl_to_gmsh/3d/fixtures/cube/single_hex/cpp/script").mkdir(parents=True)
        (self.root / "grid/stl_to_gmsh/3d/fixtures/sphere/automatic_tetrahedra/cpp/script").mkdir(parents=True)
        (self.root / "grid/stl_to_gmsh/3d/fixtures/sphere/automatic_tetrahedra/python/script").mkdir(parents=True)
        (self.root / "grid/stl_to_gmsh/3d/fixtures/cylinder_internal_flow").mkdir(parents=True)
        (self.root / "grid/stl_to_gmsh/3d/fixtures/cylinder_internal_flow/oblique_cut/cpp/script").mkdir(parents=True)
        (self.root / "grid/stl_to_gmsh/3d/fixtures/cylinder_internal_flow/oblique_cut/python").mkdir(parents=True)
        (self.root / "grid/stl_to_gmsh/2d/square/single_quad/python").mkdir(parents=True)
        (self.root / "test/cfd/plateuns2dslau2/script").mkdir(parents=True)
        (self.root / "grid/case_catalog.json").write_text(json.dumps({
            "schema": "oneflow.case-catalog",
            "version": 1,
            "cases": [
                {"id": "stl_to_gmsh_square", "title": "One Square QUAD_4 Cell",
                 "directory": "grid/stl_to_gmsh/2d/square/single_quad/cpp", "group": "STL to Gmsh", "dimension": 2},
                {"id": "stl_to_gmsh_square_two_triangles",
                 "title": "Square with Two TRI_3 Cells (Native C++)",
                 "directory": "grid/stl_to_gmsh/2d/square/two_triangles/cpp",
                 "group": "STL to Gmsh", "dimension": 2},
                {"id": "stl_to_gmsh_square_automatic_triangles",
                 "title": "Square with Automatic TRI_3 Refinement (Native C++)",
                 "directory": "grid/stl_to_gmsh/2d/square/automatic_triangles/cpp",
                 "group": "STL to Gmsh", "dimension": 2},
                {"id": "stl_to_gmsh_circle_external_flow",
                 "title": "Circle External Flow (Native C++)",
                 "directory": "grid/stl_to_gmsh/2d/circle_external_flow/cpp",
                 "group": "STL to Gmsh", "dimension": 2},
                {"id": "native_cube", "title": "Cube Single Hex (Native C++)",
                 "directory": "grid/stl_to_gmsh/3d/fixtures/cube/single_hex/cpp",
                 "group": "STL to Gmsh", "dimension": 3},
                {"id": "python_cube", "title": "Cube Single Hex (Python)",
                 "directory": "grid/stl_to_gmsh/3d/fixtures/cube/single_hex/python",
                 "group": "STL to Gmsh", "dimension": 3,
                 "execution": {"kind": "python", "script": "grid/stl_to_gmsh/run_python_case.py"}},
                {"id": "native_sphere", "title": "Unit Sphere Automatic Tetrahedra (Native C++)",
                 "directory": "grid/stl_to_gmsh/3d/fixtures/sphere/automatic_tetrahedra/cpp",
                 "group": "STL to Gmsh", "dimension": 3, "mesh_validation": "cfd_smoke"},
                {"id": "python_sphere", "title": "Unit Sphere Automatic Tetrahedra (Python)",
                 "directory": "grid/stl_to_gmsh/3d/fixtures/sphere/automatic_tetrahedra/python",
                 "group": "STL to Gmsh", "dimension": 3,
                 "execution": {"kind": "python", "script": "grid/stl_to_gmsh/run_python_case.py"},
                 "mesh_validation": "cfd_smoke"},
                {"id": "cylinder_existing_mesh",
                 "title": "3D Cylinder Internal Flow (Generated MSH)",
                 "directory": "grid/stl_to_gmsh/3d/fixtures/cylinder_internal_flow",
                 "group": "STL to Gmsh", "dimension": 3,
                 "mesh_validation": "cfd_smoke",
                 "execution": {"kind": "existing_mesh",
                               "project_directory": "cylinder_internal_flow",
                               "mesh_file": "results/cylinder_internal_flow.msh"},
                 "required_physical_groups": [
                     {"name": "wall", "dimension": 2},
                     {"name": "inflow", "dimension": 2},
                     {"name": "outflow", "dimension": 2},
                     {"name": "fluid_domain", "dimension": 3},
                 ]},
                {"id": "python_square", "title": "One Square QUAD_4 Cell (Python)",
                 "directory": "grid/stl_to_gmsh/2d/square/single_quad/python",
                 "group": "STL to Gmsh", "dimension": 2,
                 "execution": {"kind": "python", "script": "grid/stl_to_gmsh/run_python_case.py"}},
                {"id": "stl_to_gmsh_python_square_two_triangles",
                 "title": "Square with Two TRI_3 Cells (Python)",
                 "directory": "grid/stl_to_gmsh/2d/square/two_triangles/python",
                 "group": "STL to Gmsh", "dimension": 2,
                 "execution": {"kind": "python", "script": "grid/stl_to_gmsh/run_python_case.py"}},
                {"id": "stl_to_gmsh_python_square_automatic_triangles",
                 "title": "Square with Automatic TRI_3 Refinement (Python)",
                 "directory": "grid/stl_to_gmsh/2d/square/automatic_triangles/python",
                 "group": "STL to Gmsh", "dimension": 2,
                 "execution": {"kind": "python", "script": "grid/stl_to_gmsh/run_python_case.py"}},
            ],
        }), encoding="utf-8")
        catalog_path = self.root / "grid/case_catalog.json"
        catalog = json.loads(catalog_path.read_text(encoding="utf-8"))
        cylinder_input = next(
            item for item in catalog["cases"] if item["id"] == "cylinder_existing_mesh"
        )
        catalog["cases"].remove(cylinder_input)
        catalog["mesh_validation_inputs"] = [
            cylinder_input,
            {"id": "stl_to_gmsh_cylinder_internal_flow_oblique_cut",
             "title": "Internal-flow Cylinder with Generic Oblique Cut (Native C++)",
             "directory": "grid/stl_to_gmsh/3d/fixtures/cylinder_internal_flow/oblique_cut/cpp",
             "group": "STL to Gmsh", "dimension": 3, "mesh_validation": "cfd_smoke"},
            {"id": "stl_to_gmsh_python_cylinder_internal_flow_oblique_cut",
             "title": "Internal-flow Cylinder with Generic Oblique Cut (Python)",
             "directory": "grid/stl_to_gmsh/3d/fixtures/cylinder_internal_flow/oblique_cut/python",
             "group": "STL to Gmsh", "dimension": 3, "mesh_validation": "cfd_smoke",
             "execution": {"kind": "python",
                           "script": "grid/stl_to_gmsh/3d/fixtures/cylinder_internal_flow/oblique_cut/python/run_cylinder_oblique_cut.py",
                           "output_directory_argument": "--output-directory"}},
        ]
        catalog_path.write_text(json.dumps(catalog), encoding="utf-8")
        (self.root / "grid/stl_to_gmsh/2d/square/single_quad/python/expected.json").write_text(
            json.dumps({"artifact": {"mesh_file": "square.msh"}}), encoding="utf-8"
        )
        (self.root / "grid/stl_to_gmsh/2d/circle_external_flow/cpp/script/grid.txt").write_text(
            'string targetGridFileName = "results/circle_external_flow.msh";\n',
            encoding="utf-8")
        (self.root / "grid/stl_to_gmsh/3d/fixtures/cube/single_hex/cpp/script/grid.txt").write_text(
            'string sourceGridFileName = "input/model.stl";\n'
            'string targetGridFileName = "results/cube_single_hex.msh";\n', encoding="utf-8")
        (self.root / "grid/stl_to_gmsh/3d/fixtures/cube/single_hex/cpp/script/layout.json").write_text(
            json.dumps({"mesh_dimension": 3}), encoding="utf-8")
        (self.root / "grid/stl_to_gmsh/3d/fixtures/sphere/automatic_tetrahedra/cpp/script/grid.txt").write_text(
            'string targetGridFileName = "results/sphere_automatic_tetrahedra.msh";\n',
            encoding="utf-8")
        (self.root / "grid/stl_to_gmsh/3d/fixtures/sphere/automatic_tetrahedra/cpp/script/layout.json").write_text(
            json.dumps({"mesh_dimension": 3}), encoding="utf-8")
        (self.root / "grid/stl_to_gmsh/3d/fixtures/sphere/automatic_tetrahedra/python/expected.json").write_text(
            json.dumps({"artifact": {"mesh_file": "sphere_automatic_tetrahedra.msh"}}),
            encoding="utf-8")
        (self.root / "grid/stl_to_gmsh/3d/fixtures/cylinder_internal_flow/expected.json").write_text(
            json.dumps({"artifact": {"mesh_file": "cylinder_internal_flow.msh"}}),
            encoding="utf-8")
        (self.root / "grid/stl_to_gmsh/3d/fixtures/cylinder_internal_flow/oblique_cut/cpp/script/grid.txt").write_text(
            'string targetGridFileName = "results/cylinder_oblique_cut.msh";\n', encoding="utf-8")
        (self.root / "grid/stl_to_gmsh/3d/fixtures/cylinder_internal_flow/oblique_cut/python/expected.json").write_text(
            json.dumps({"artifact": {"mesh_file": "cylinder_oblique_cut.msh"}}), encoding="utf-8")
        (self.root / "grid/stl_to_gmsh/2d/square/single_quad/cpp/script/grid.txt").write_text(
            'string targetGridFileName = "results/square.msh";\n', encoding="utf-8")
        (self.root / "grid/stl_to_gmsh/2d/square/two_triangles/cpp/script/grid.txt").write_text(
            'string targetGridFileName = "results/square_two_triangles.msh";\n', encoding="utf-8")
        (self.root / "grid/stl_to_gmsh/2d/square/two_triangles/python/expected.json").write_text(
            json.dumps({"artifact": {"mesh_file": "square_two_triangles.msh"}}),
            encoding="utf-8")
        (self.root / "grid/stl_to_gmsh/2d/square/automatic_triangles/cpp/script/grid.txt").write_text(
            'string targetGridFileName = "results/square_automatic_triangles.msh";\n',
            encoding="utf-8")
        (self.root / "grid/stl_to_gmsh/2d/square/automatic_triangles/python/expected.json").write_text(
            json.dumps({"artifact": {"mesh_file": "square_automatic_triangles.msh"}}),
            encoding="utf-8")
        (self.root / "test/cfd/plateuns2dslau2/script/cfd.txt").write_text(
            'string resFile = "results/res.dat";\n'
            'string flowFile = "restart/flow.dat";\n'
            'string visualFile = "visual/visual.dat";\n', encoding="utf-8")

    def tearDown(self):
        self.temporary.cleanup()

    def test_case_dimension_uses_explicit_metadata_then_layout_or_directory(self):
        two_d = {"directory": "grid/mesh-layout/2d/minimal"}
        self.assertEqual(_case_dimension(two_d, self.root), 2)

        layout_case = self.root / "grid/mesh-layout/2d/custom_volume_case"
        (layout_case / "script").mkdir(parents=True)
        (layout_case / "script/layout.json").write_text(
            json.dumps({"mesh_dimension": 3}), encoding="utf-8"
        )
        self.assertEqual(
            _case_dimension({"directory": "grid/mesh-layout/2d/custom_volume_case"}, layout_case), 3
        )
        self.assertEqual(
            _case_dimension(
                {"directory": "grid/mesh-layout/2d/custom_volume_case", "dimension": 2}, layout_case
            ),
            2,
        )
        self.assertIsNone(_case_dimension({"directory": "grid/unknown_case"}, self.root))

    def test_mesh_selector_contains_native_and_python_implementations(self):
        self.assertEqual(mesh_case_choices(self.root), (
            ("stl_to_gmsh_square", "One Square QUAD_4 Cell"),
            ("stl_to_gmsh_square_two_triangles", "Square with Two TRI_3 Cells (Native C++)"),
            ("stl_to_gmsh_square_automatic_triangles", "Square with Automatic TRI_3 Refinement (Native C++)"),
            ("stl_to_gmsh_circle_external_flow", "Circle External Flow (Native C++)"),
            ("native_cube", "Cube Single Hex (Native C++)"),
            ("python_cube", "Cube Single Hex (Python)"),
            ("native_sphere", "Unit Sphere Automatic Tetrahedra (Native C++)"),
            ("python_sphere", "Unit Sphere Automatic Tetrahedra (Python)"),
            ("python_square", "One Square QUAD_4 Cell (Python)"),
            ("stl_to_gmsh_python_square_two_triangles", "Square with Two TRI_3 Cells (Python)"),
            ("stl_to_gmsh_python_square_automatic_triangles", "Square with Automatic TRI_3 Refinement (Python)"),
            ("stl_to_gmsh_cylinder_internal_flow_oblique_cut", "Internal-flow Cylinder with Generic Oblique Cut (Native C++)"),
            ("stl_to_gmsh_python_cylinder_internal_flow_oblique_cut", "Internal-flow Cylinder with Generic Oblique Cut (Python)"),
        ))
    def test_existing_mesh_profiles_are_not_shown_in_the_case_selector(self):
        choices = dict(mesh_case_choices(self.root))
        self.assertNotIn("cylinder_existing_mesh", choices)
        groups = dict(mesh_case_groups(self.root))
        grouped_ids = {
            case_id for dimension_choices in groups.values()
            for case_id, _title in dimension_choices
        }
        self.assertNotIn("cylinder_existing_mesh", grouped_ids)
        categories = mesh_case_group_categories(self.root)
        self.assertTrue(all(
            category == "STL to Gmsh"
            for _dimension, entries in categories
            for category, _choices in entries
        ))

    def test_legacy_mesh_cases_are_grouped_by_declared_producer_language(self):
        repository_root = Path(__file__).resolve().parents[2]
        self.assertEqual(
            mesh_case_implementation_language(repository_root, "stl_to_gmsh_pipe_bend_s_bend"),
            "Python",
        )
        self.assertEqual(
            mesh_case_implementation_language(repository_root, "stl_to_gmsh_square"),
            "C++",
        )
        self.assertEqual(
            mesh_case_implementation_language(repository_root, "stl_to_gmsh_square_hybrid"),
            "Hybrid",
        )
        choices = dict(mesh_case_choices(repository_root))
        self.assertEqual(
            choices["stl_to_gmsh_square_hybrid"], "STL to Gmsh: One Square QUAD_4 Cell (Hybrid)"
        )

    def test_repository_catalog_exposes_3d_cylinder_existing_mesh(self):
        repository_root = Path(__file__).resolve().parents[2]
        case_id = "stl_to_gmsh_existing_mesh_3d_cylinder_internal_flow"
        choices = dict(mesh_case_choices(repository_root))
        self.assertNotIn(case_id, choices)

        groups = dict(mesh_case_groups(repository_root))
        grouped_ids = {
            item[0] for dimension_choices in groups.values()
            for item in dimension_choices
        }
        self.assertNotIn(case_id, grouped_ids)

        catalog = json.loads(
            (repository_root / "grid/case_catalog.json").read_text(encoding="utf-8")
        )
        entry = next(
            item for item in catalog["mesh_validation_inputs"] if item["id"] == case_id
        )
        self.assertEqual(entry["mesh_validation"], "cfd_smoke")
        self.assertEqual(entry["execution"]["kind"], "existing_mesh")
        steps = build_mesh_validation_cases(
            repository_root, case_id, "laminar_flat_plate"
        )
        self.assertEqual(
            [step["id"] for step in steps],
            ["stl_to_gmsh", "gmsh_to_cgns", "cgns_to_oneflow", "oneflow_cfd_solve"],
        )
        self.assertEqual(steps[3]["runtime_directory"], "oneflow_cfd_solve")
        self.assertEqual(steps[3]["directory"], "test/cfd/plateuns2dslau2")
        self.assertEqual(
            steps[0]["outputs"][0]["path"],
            "results/cylinder_internal_flow.msh",
        )

    def test_repository_catalog_exposes_unit_sphere_in_mesh_validation_3d(self):
        repository_root = Path(__file__).resolve().parents[2]
        choices = dict(mesh_case_choices(repository_root))
        cfd_smoke_ids = {
            "stl_to_gmsh_sphere_automatic_tetrahedra",
            "stl_to_gmsh_python_sphere_automatic_tetrahedra",
        }
        internal_flow_cfd_smoke_ids = {
            "stl_to_gmsh_cylinder_internal_flow_automatic_tetrahedra",
            "stl_to_gmsh_python_cylinder_internal_flow_automatic_tetrahedra",
        }
        cfd_smoke_ids |= internal_flow_cfd_smoke_ids
        expected_ids = cfd_smoke_ids
        self.assertTrue(expected_ids.issubset(choices))

        groups = dict(mesh_case_groups(repository_root))
        sphere_ids = {case_id for case_id, _title in groups["3D"]}
        self.assertTrue(expected_ids.issubset(sphere_ids))

        for case_id in sorted(cfd_smoke_ids):
            steps = build_mesh_validation_cases(
                repository_root, case_id, "laminar_flat_plate"
            )
            self.assertEqual(
                [step["id"] for step in steps],
                ["stl_to_gmsh", "gmsh_to_cgns", "cgns_to_oneflow", "oneflow_cfd_solve"],
            )
            self.assertEqual(steps[3]["runtime_directory"], "oneflow_cfd_solve")
            self.assertEqual(steps[3]["directory"], "test/cfd/plateuns2dslau2")


    def test_s_bend_progressive_case_reports_verified_baseline_handoff_stages(self):
        repository_root = Path(__file__).resolve().parents[2]
        from tools.oneflow_gui.mesh_validation import progressive_mesh_case_summaries

        cases = {
            item["id"]: item
            for item in progressive_mesh_case_summaries(repository_root)
        }
        case_id = "pipe_bend_s_bend_constant_diameter"
        self.assertIn(case_id, cases)
        self.assertTrue(cases[case_id]["title"].strip())
        self.assertEqual(
            cases[case_id]["stages"],
            (
                ("Geometry / STL", "READY"),
                ("Gmsh volume mesh", "READY"),
                ("CGNS conversion", "READY"),
                ("OneFLOW ingestion", "READY"),
                ("CFD smoke", "READY"),
            ),
        )
        self.assertNotIn(case_id, dict(mesh_case_choices(repository_root)))

    def test_mesh_selector_groups_cases_by_spatial_dimension(self):
        groups = mesh_case_groups(self.root)
        self.assertEqual([dimension for dimension, _cases in groups], ["2D", "3D"])
        self.assertEqual(
            [case_id for case_id, _title in groups[0][1]],
            [
                "stl_to_gmsh_square",
                "stl_to_gmsh_square_two_triangles",
                "stl_to_gmsh_square_automatic_triangles",
                "stl_to_gmsh_circle_external_flow",
                "python_square",
                "stl_to_gmsh_python_square_two_triangles",
                "stl_to_gmsh_python_square_automatic_triangles",
            ],
        )
        self.assertEqual(
            [case_id for case_id, _title in groups[1][1]],
            [
                "native_cube", "python_cube", "native_sphere", "python_sphere",
                "stl_to_gmsh_cylinder_internal_flow_oblique_cut",
                "stl_to_gmsh_python_cylinder_internal_flow_oblique_cut",
            ],
        )

    def test_mesh_producer_command_dispatches_by_implementation(self):
        python_entry = {
            "execution": {
                "kind": "python",
                "script": "grid/stl_to_gmsh/run_python_case.py",
            }
        }
        python_output_entry = {
            "execution": {
                "kind": "python",
                "script": "grid/stl_to_gmsh/3d/fixtures/cylinder_internal_flow/oblique_cut/python/run_cylinder_oblique_cut.py",
                "output_directory_argument": "--output-directory",
            }
        }
        command = _mesh_case_command(
            self.root, python_entry, Path("OneFLOW"), Path("gmsh"),
            self.root / ".oneflow/staged/python_case",
        )
        self.assertEqual(command[0], sys.executable)
        self.assertEqual(command[1], str((self.root / "grid/stl_to_gmsh/run_python_case.py").resolve()))
        self.assertEqual(command[2:], [
            "--case-directory", str(self.root / ".oneflow/staged/python_case"),
            "--gmsh", "gmsh",
        ])
        staged_output = self.root / ".oneflow/staged/oblique_case"
        oblique_command = _mesh_case_command(
            self.root, python_output_entry, Path("OneFLOW"), Path("gmsh"),
            staged_output,
        )
        self.assertEqual(
            oblique_command[-2:],
            ["--output-directory", str(staged_output)],
        )
        native = _mesh_case_command(
            self.root, {}, Path("OneFLOW"), Path("gmsh"),
            self.root / ".oneflow/staged/native_case",
        )
        self.assertEqual(native, [
            "OneFLOW", "r", str(self.root / ".oneflow/staged/native_case")
        ])

    def test_native_geometry_command_passes_repository_resolved_cli_executable(self):
        entry = {
            "execution": {
                "kind": "python",
                "script": "grid/stl_to_gmsh/route/run_case.py",
                "implementations": [{
                    "id": "native_cpp_geometry",
                    "kind": "cpp",
                    "script": "grid/stl_to_gmsh/route/cpp/run_case.py",
                    "geometry": "s-bend",
                    "geometry_executable_argument": "--geometry-executable",
                }],
            }
        }
        expected_executable = (self.root / "build/bin/Debug/OneFLOWGeometry.exe").resolve()
        with mock.patch(
            "tools.oneflow_gui.mesh_validation.discover_geometry_executable",
            return_value=expected_executable,
        ) as discover:
            command = _mesh_case_command(
                self.root, entry, Path("OneFLOW.exe"), Path("gmsh"),
                self.root / ".oneflow/staged/s_bend",
                implementation_id="native_cpp_geometry",
            )
        discover.assert_called_once_with(self.root.resolve())
        index = command.index("--geometry-executable")
        self.assertEqual(command[index + 1], str(expected_executable))
        self.assertEqual(Path(command[1]).resolve(),
            (self.root / "grid/stl_to_gmsh/route/cpp/run_case.py").resolve())

    def test_python_mesh_producer_script_cannot_escape_repository(self):
        with self.assertRaisesRegex(ValueError, "inside the repository"):
            _mesh_case_command(
                self.root,
                {"execution": {"kind": "python", "script": "../outside.py"}},
                Path("OneFLOW"), Path("gmsh"), self.root / "staged",
            )

    def test_y_junction_occ_native_existing_mesh_uses_shared_conversion_graph(self):
        repository_root = Path(__file__).resolve().parents[2]
        generated_cases = build_mesh_validation_cases(
            repository_root,
            "stl_to_gmsh_pipe_y_junction_crawford_2005_occ_native",
            "laminar_flat_plate",
            implementation_id="python_reference",
        )
        self.assertEqual(
            generated_cases[0]["outputs"][0]["path"],
            "results/crawford_2005_y_junction_dividing.msh",
        )
        source_mesh = Path("external") / "crawford_2005_y_junction_combining.msh"
        cases = build_mesh_validation_cases(
            repository_root,
            "stl_to_gmsh_pipe_y_junction_crawford_2005_occ_native",
            "laminar_flat_plate",
            implementation_id="python_reference",
            source_mesh=source_mesh,
        )
        self.assertEqual(
            [step["id"] for step in cases],
            ["stl_to_gmsh", "gmsh_to_cgns", "cgns_to_oneflow", "oneflow_cfd_solve"],
        )
        self.assertEqual(
            cases[0]["outputs"][0]["path"],
            "results/crawford_2005_y_junction_combining.msh",
        )
        self.assertEqual(cases[1]["inputs"][0]["artifact"], "gmsh_mesh")
        self.assertEqual(cases[1]["outputs"][0]["path"],
                         "results/crawford_2005_y_junction_combining.cgns")
        self.assertEqual(cases[2]["inputs"][0]["artifact"], "cgns_mesh")
        self.assertEqual(
            cases[2]["outputs"][0]["path"],
            "results/crawford_2005_y_junction_combining.oneflow.grid",
        )

    def test_circle_external_flow_is_available_to_mesh_to_cfd_validation(self):
        cases = build_mesh_validation_cases(
            self.root, "stl_to_gmsh_circle_external_flow", "laminar_flat_plate"
        )
        self.assertEqual(len(cases), 4)
        self.assertEqual(
            cases[0]["directory"], "grid/stl_to_gmsh/2d/circle_external_flow/cpp"
        )
        self.assertEqual(
            cases[0]["outputs"][0]["path"],
            "results/circle_external_flow.msh",
        )
        self.assertEqual(cases[1]["id"], "gmsh_to_cgns")
        self.assertEqual(
            cases[1]["outputs"][0]["path"],
            "results/circle_external_flow.cgns",
        )
        self.assertEqual(cases[2]["id"], "cgns_to_oneflow")
        self.assertEqual(
            cases[2]["outputs"][0]["path"],
            "results/circle_external_flow.oneflow.grid",
        )
        self.assertEqual(cases[2]["outputs"][1], {
            "id": "bc_region_map", "path": "results/circle_external_flow_bcRegionMap.txt",
            "parameter_file": "script/grid.txt", "setting": "bcRegionMapFile",
        })
        self.assertEqual(cases[2]["outputs"][2], {
            "id": "grid_info", "path": "results/circle_external_flow.info.json",
            "parameter_file": "script/grid.txt", "setting": "gridInfoFileName",
        })
        self.assertEqual(cases[3]["id"], "oneflow_cfd_solve")
        self.assertEqual(
            cases[3]["inputs"],
            [
                {"artifact": "oneflow_grid", "setting": "gridFileName",
                 "parameter_file": "script/cfd.txt"},
                {"artifact": "bc_region_map", "setting": "bcRegionMapFile",
                 "parameter_file": "script/cfd.txt"},
            ],
        )

    def test_square_two_triangles_cases_are_available_to_mesh_to_cfd_validation(self):
        native = build_mesh_validation_cases(
            self.root, "stl_to_gmsh_square_two_triangles", "laminar_flat_plate"
        )
        python = build_mesh_validation_cases(
            self.root, "stl_to_gmsh_python_square_two_triangles", "laminar_flat_plate"
        )
        self.assertEqual(len(native), 4)
        self.assertEqual(len(python), 4)
        self.assertEqual(
            native[0]["directory"], "grid/stl_to_gmsh/2d/square/two_triangles/cpp"
        )
        self.assertEqual(
            native[0]["outputs"][0]["path"], "results/square_two_triangles.msh"
        )
        self.assertEqual(
            python[0]["directory"], "grid/stl_to_gmsh/2d/square/two_triangles/python"
        )
        self.assertEqual(
            python[0]["outputs"][0]["path"], "results/square_two_triangles.msh"
        )
        self.assertEqual(native[1]["id"], "gmsh_to_cgns")
        self.assertEqual(python[1]["id"], "gmsh_to_cgns")

    def test_automatic_triangle_cases_are_available_to_mesh_to_cfd_validation(self):
        native = build_mesh_validation_cases(
            self.root, "stl_to_gmsh_square_automatic_triangles", "laminar_flat_plate"
        )
        python = build_mesh_validation_cases(
            self.root, "stl_to_gmsh_python_square_automatic_triangles", "laminar_flat_plate"
        )
        self.assertEqual(len(native), 4)
        self.assertEqual(len(python), 4)
        self.assertEqual(native[0]["directory"],
                         "grid/stl_to_gmsh/2d/square/automatic_triangles/cpp")
        self.assertEqual(python[0]["directory"],
                         "grid/stl_to_gmsh/2d/square/automatic_triangles/python")
        self.assertEqual(native[0]["outputs"][0]["path"],
                         "results/square_automatic_triangles.msh")
        self.assertEqual(python[0]["outputs"][0]["path"],
                         "results/square_automatic_triangles.msh")
        self.assertEqual(native[1]["id"], "gmsh_to_cgns")
        self.assertEqual(python[1]["id"], "gmsh_to_cgns")

    def test_python_mesh_case_resolves_nested_script_directory_when_catalog_is_legacy(self):
        catalog_path = self.root / "grid/case_catalog.json"
        catalog = json.loads(catalog_path.read_text(encoding="utf-8"))
        entry = next(item for item in catalog["cases"] if item["id"] == "python_square")
        entry["directory"] = "grid/stl_to_gmsh/2d/square"
        entry["execution"]["script"] = (
            "grid/stl_to_gmsh/2d/square/single_quad/python/run_square_case.py"
        )
        catalog_path.write_text(json.dumps(catalog), encoding="utf-8")
        script_directory = self.root / "grid/stl_to_gmsh/2d/square/single_quad/python"
        script_directory.mkdir(parents=True, exist_ok=True)
        (script_directory / "run_square_case.py").write_text(
            "raise SystemExit(0)\\n", encoding="utf-8"
        )
        (script_directory / "expected.json").write_text(
            json.dumps({"artifact": {"mesh_file": "square.msh"}}),
            encoding="utf-8",
        )

        cases = build_mesh_validation_cases(
            self.root, "python_square", "laminar_flat_plate"
        )
        self.assertEqual(
            cases[0]["directory"],
            "grid/stl_to_gmsh/2d/square/single_quad/python",
        )
        self.assertEqual(cases[0]["outputs"][0]["path"], "results/square.msh")

    def test_python_mesh_case_uses_the_same_artifact_handoff_contract(self):
        cases = build_mesh_validation_cases(
            self.root, "python_square", "laminar_flat_plate"
        )
        self.assertEqual(len(cases), 4)
        self.assertEqual(cases[0]["directory"], "grid/stl_to_gmsh/2d/square/single_quad/python")
        self.assertEqual(cases[0]["outputs"], [
            {"id": "gmsh_mesh", "path": "results/square.msh"}
        ])
        self.assertEqual(cases[0]["validation"], {
            "kind": "gmsh_msh4", "path": "results/square.msh"
        })
        self.assertEqual(cases[1]["inputs"][0]["artifact"], "gmsh_mesh")
        self.assertEqual(cases[1]["inputs"][0]["setting"], "sourceGridFileName")
        self.assertEqual(cases[1]["directory"], "grid/conversion/gmsh_to_cgns")
        self.assertEqual(cases[3]["inputs"][1]["artifact"], "bc_region_map")
        self.assertEqual(cases[3]["inputs"][1]["setting"], "bcRegionMapFile")



    def test_pipe_bend_runs_the_complete_three_dimensional_cfd_smoke_chain(self):
        repository_root = Path(__file__).resolve().parents[2]
        case_id = "stl_to_gmsh_pipe_bend_90_degree"
        cases = build_mesh_validation_cases(
            repository_root, case_id, "laminar_flat_plate",
            implementation_id="native_cpp_geometry",
        )
        expected_steps = [
            "stl_to_gmsh", "gmsh_to_cgns", "cgns_to_oneflow",
            "oneflow_cfd_solve",
        ]
        self.assertEqual([item["id"] for item in cases], expected_steps)
        self.assertEqual(
            cases[0]["directory"],
            "grid/stl_to_gmsh/3d/pipe_bend/90_degree/automatic_tetrahedra/cpp",
        )
        self.assertEqual(cases[0]["outputs"][0]["path"],
                         "results/pipe_bend_90_degree.msh")
        self.assertEqual(cases[2]["outputs"], [
            {"id": "oneflow_grid", "path": "results/pipe_bend_90_degree.oneflow.grid",
             "parameter_file": "script/grid.txt", "setting": "targetGridFileName"},
            {"id": "bc_region_map", "path": "results/pipe_bend_90_degree_bcRegionMap.txt",
             "parameter_file": "script/grid.txt", "setting": "bcRegionMapFile"},
            {"id": "grid_info", "path": "results/pipe_bend_90_degree.info.json",
             "parameter_file": "script/grid.txt", "setting": "gridInfoFileName"},
        ])
        self.assertEqual(cases[3]["runtime_directory"], "oneflow_cfd_solve")
        self.assertEqual(cases[3]["directory"], "test/cfd/plateuns2dslau2")
        self.assertEqual(cases[3]["inputs"][0]["artifact"], "oneflow_grid")
        self.assertEqual(cases[3]["inputs"][1]["artifact"], "bc_region_map")
        self.assertEqual(cases[3]["inputs"][0]["setting"], "gridFileName")
        self.assertEqual(cases[3]["inputs"][1]["setting"], "bcRegionMapFile")

        lifecycle = mesh_case_lifecycle_summary(repository_root, case_id)
        self.assertEqual(
            lifecycle["verification_stages"],
            ["geometry", "surface_regions", "volume_mesh", "msh_to_cgns",
             "oneflow_ingestion", "cfd_smoke"],
        )
        stage_states = {item["id"]: item for item in lifecycle["stages"]}
        for stage_id in ("oneflow_ingestion", "cfd_smoke"):
            self.assertEqual(stage_states[stage_id]["implementation_status"], "implemented")
            self.assertTrue(stage_states[stage_id]["in_current_scope"])

    def test_pipe_bend_implementations_share_geometry_workspace_contract(self):
        repository_root = Path(__file__).resolve().parents[2]
        paths = SimpleNamespace(
            mesh_validation=self.root / ".oneflow" / "mesh-validation"
        )
        with mock.patch(
            "tools.oneflow_gui.mesh_validation.UserDataPaths.discover",
            return_value=paths,
        ):
            cpp_workspace = mesh_validation_workspace(
                repository_root,
                "stl_to_gmsh_pipe_bend_90_degree",
                implementation_id="native_cpp_geometry",
            )
            python_workspace = mesh_validation_workspace(
                repository_root,
                "stl_to_gmsh_pipe_bend_90_degree",
                implementation_id="python_reference",
            )
            s_bend_workspaces = {
                route: mesh_validation_workspace(
                    repository_root,
                    f"stl_to_gmsh_pipe_bend_s_bend_{route}",
                    implementation_id="python_reference",
                )
                for route in (
                    "generic_planar_cut", "manual_stl", "occ_native", "occ_to_stl"
                )
            }

        common = (
            paths.mesh_validation / "pipe_bend" / "90_degree"
            / "generated_stl" / "automatic_tetrahedra" / "inlet_outlet"
        )
        self.assertEqual(cpp_workspace, common / "cpp")
        self.assertEqual(python_workspace, common / "python")
        self.assertNotEqual(cpp_workspace, python_workspace)
        for route, workspace in s_bend_workspaces.items():
            self.assertEqual(
                workspace,
                paths.mesh_validation / "pipe_bend" / "s_bend" / route
                / "automatic_tetrahedra" / "inlet_outlet" / "python",
            )

    def test_crawford_y_junction_hybrid_is_exposed_as_a_verified_gui_choice(self):
        from tools.oneflow_gui.mesh_validation import _catalog

        repository_root = Path(__file__).resolve().parents[2]
        case_id = "stl_to_gmsh_pipe_y_junction_crawford_2005_generic_planar_cut"
        options = mesh_case_implementation_options(repository_root, case_id)
        self.assertIn(
            ("hybrid", "Hybrid (C++ & Python) (Verified)", False),
            options,
        )
        catalog_entry = next(
            item for item in _catalog(repository_root)["cases"]
            if item["id"] == case_id
        )
        hybrid = next(
            item for item in catalog_entry["execution"]["implementations"]
            if item["id"] == "hybrid"
        )
        self.assertEqual(hybrid["kind"], "hybrid")
        self.assertEqual(hybrid["workspace_component"], "hybrid")
        self.assertEqual(hybrid["implementation_status"], "Implemented")
        self.assertEqual(hybrid["verification_status"], "Verified")
        self.assertTrue((repository_root / hybrid["script"]).is_file())

    def test_crawford_y_junction_hybrid_feeds_the_shared_mesh_to_cfd_graph(self):
        repository_root = Path(__file__).resolve().parents[2]
        case_id = "stl_to_gmsh_pipe_y_junction_crawford_2005_generic_planar_cut"
        expected_steps = [
            "stl_to_gmsh", "gmsh_to_cgns", "cgns_to_oneflow", "oneflow_cfd_solve",
        ]
        for flow_configuration in ("dividing", "combining"):
            cases = build_mesh_validation_cases(
                repository_root,
                case_id,
                "laminar_flat_plate",
                implementation_id="hybrid",
                flow_configuration=flow_configuration,
            )
            self.assertEqual([step["id"] for step in cases], expected_steps)
            self.assertEqual(
                cases[0]["directory"],
                "grid/stl_to_gmsh/3d/pipe_y_junction/crawford_2005/"
                "automatic_tetrahedra/generic_planar_cut/hybrid",
            )
            self.assertEqual(
                cases[0]["outputs"][0]["path"],
                f"results/crawford_2005_y_junction_{flow_configuration}.generic_planar_cut.msh",
            )
            self.assertEqual(cases[1]["inputs"][0]["artifact"], "gmsh_mesh")
            self.assertEqual(cases[2]["inputs"][0]["artifact"], "cgns_mesh")
            self.assertEqual(cases[3]["inputs"][0]["artifact"], "oneflow_grid")

    def test_straight_diffusers_hybrid_routes_feed_mesh_to_cfd(self):
        from tools.oneflow_gui.mesh_validation import _catalog

        repository_root = Path(__file__).resolve().parents[2]
        cases = {
            "stl_to_gmsh_rectangular_straight_diffuser": (
                "grid/stl_to_gmsh/3d/variable_section_duct/"
                "rectangular_straight_diffuser"
            ),
            "stl_to_gmsh_variable_section_diffuser": (
                "grid/stl_to_gmsh/3d/variable_section_duct/"
                "straight_circular_diffuser"
            ),
        }
        routes = ("occ_native", "occ_to_stl", "manual_stl", "generic_planar_cut")
        expected_steps = [
            "stl_to_gmsh", "gmsh_to_cgns", "cgns_to_oneflow", "oneflow_cfd_solve",
        ]
        catalog = _catalog(repository_root)
        entries = {item["id"]: item for item in catalog["cases"]}
        for family_id, family_directory in cases.items():
            for route in routes:
                case_id = f"{family_id}_{route}"
                with self.subTest(case_id=case_id):
                    entry = entries[case_id]
                    if family_id == "stl_to_gmsh_variable_section_diffuser":
                        self.assertTrue(
                            entry["title"].startswith("Straight Circular Diffuser:"),
                            entry["title"],
                        )
                    options = mesh_case_implementation_options(repository_root, case_id)
                    self.assertIn("hybrid", [item[0] for item in options])
                    self.assertIn("native_cpp_geometry", [item[0] for item in options])
                    hybrid = next(item for item in entry["execution"]["implementations"]
                                  if item["id"] == "hybrid")
                    self.assertEqual(hybrid["kind"], "hybrid")
                    self.assertEqual(hybrid["work_languages"], ["cpp", "python"])
                    self.assertEqual(hybrid["workspace_component"], "hybrid")
                    self.assertTrue((repository_root / hybrid["script"]).is_file())

                    workflow = build_mesh_validation_cases(
                        repository_root, case_id, "laminar_flat_plate",
                        implementation_id="hybrid",
                    )
                    self.assertEqual([step["id"] for step in workflow], expected_steps)
                    self.assertEqual(
                        workflow[0]["directory"],
                        f"{family_directory}/{route}/automatic_tetrahedra/hybrid",
                    )
                    expected_manifest = (
                        repository_root / family_directory / route
                        / "automatic_tetrahedra" / "expected.json"
                    )
                    expected_mesh = json.loads(
                        expected_manifest.read_text(encoding="utf-8")
                    )["artifact"]["mesh_file"]
                    self.assertEqual(
                        workflow[0]["outputs"][0]["path"],
                        f"results/{expected_mesh}",
                    )
                    self.assertEqual(workflow[1]["inputs"][0]["artifact"], "gmsh_mesh")
                    self.assertEqual(workflow[2]["inputs"][0]["artifact"], "cgns_mesh")
                    self.assertEqual(workflow[3]["inputs"][0]["artifact"], "oneflow_grid")

    def test_geometry_producer_choices_and_case_registration_are_catalog_driven(self):
        from tools.oneflow_gui.mesh_validation import _catalog

        repository_root = Path(__file__).resolve().parents[2]
        pipe_bend = mesh_case_implementation_options(
            repository_root, "stl_to_gmsh_pipe_bend_90_degree"
        )
        s_bend_routes = (
            "generic_planar_cut", "manual_stl", "occ_native", "occ_to_stl"
        )
        for route in s_bend_routes:
            expected_cpp_label = (
                "Native C++ (Production)" if route == "manual_stl" else "Native C++"
            )
            expected = (
                ("python_reference", "Python Reference", False),
                ("hybrid", "C++ & Python", False),
                ("native_cpp_geometry", expected_cpp_label, False),
            )
            self.assertEqual(
                mesh_case_implementation_options(
                    repository_root, f"stl_to_gmsh_pipe_bend_s_bend_{route}"
                ),
                expected,
            )
        self.assertEqual(
            mesh_case_implementation_options(
                repository_root, "stl_to_gmsh_pipe_bend_s_bend"
            ),
            (
                ("python_reference", "Python Reference", False),
                ("hybrid", "Hybrid (Not Applicable)", False),
                ("native_cpp_geometry", "Native C++ (Not Applicable)", False),
            ),
        )

        self.assertEqual(
            [(identifier, label, is_default) for identifier, label, is_default in pipe_bend],
            [
                ("python_reference", "Python Reference", False),
                ("hybrid", "C++ & Python", False),
                ("native_cpp_geometry", "Native C++ (Production)", False),
            ],
        )
        tee = mesh_case_implementation_options(
            repository_root, "stl_to_gmsh_pipe_tee_oecd_nea_vattenfall_occ_to_stl"
        )
        self.assertEqual(
            [item[0] for item in tee],
            ["python_stl_regions", "hybrid", "cpp"],
        )
        self.assertEqual(
            [item[1] for item in tee],
            ["Python", "C++ & Python", "C++"],
        )
        for route, expected_ids in (
            ("occ_native", ["python_reference", "hybrid", "cpp"]),
            ("occ_to_stl", ["python_stl_regions", "hybrid", "cpp"]),
            ("manual_stl", ["python_reference", "hybrid", "cpp"]),
            ("generic_planar_cut", ["python_reference", "hybrid", "cpp"]),
        ):
            options = mesh_case_implementation_options(
                repository_root,
                f"stl_to_gmsh_pipe_tee_oecd_nea_vattenfall_{route}"
                if route != "occ_native"
                else "stl_to_gmsh_pipe_tee_oecd_nea_vattenfall",
            )
            self.assertEqual([item[0] for item in options], expected_ids, route)
            self.assertEqual([item[2] for item in options], [False, False, False], route)
            hybrid = next(item for item in options if item[0] == "hybrid")
            self.assertEqual(hybrid[1], "C++ & Python")
            cpp = next(item for item in options if item[0] == "cpp")
            self.assertEqual(cpp[1], "C++")
            catalog_entry = next(
                item for item in _catalog(repository_root)["cases"]
                if item["id"] == (
                    "stl_to_gmsh_pipe_tee_oecd_nea_vattenfall"
                    if route == "occ_native"
                    else f"stl_to_gmsh_pipe_tee_oecd_nea_vattenfall_{route}"
                )
            )
            cpp_entry = next(
                item for item in catalog_entry["execution"]["implementations"]
                if item["id"] == "cpp"
            )
            self.assertEqual(cpp_entry["kind"], "cpp")
            if cpp_entry.get("runner") == "native_cli":
                self.assertTrue(cpp_entry.get("command"))
                self.assertIsNone(cpp_entry.get("script"))
            else:
                self.assertTrue(cpp_entry.get("script"))
                self.assertTrue((repository_root / cpp_entry["script"]).is_file())
        self.assertEqual(
            mesh_case_implementation_options(
                repository_root, "stl_to_gmsh_cube_single_hex"
            ),
            (),
        )

        grouped = dict(mesh_case_groups(repository_root))
        three_d_cases = dict(grouped["3D"])
        expected_case_ids = {
            "stl_to_gmsh_cube_single_hex",
            "stl_to_gmsh_pipe_bend_90_degree",
            "stl_to_gmsh_pipe_tee_oecd_nea_vattenfall",
            "stl_to_gmsh_pipe_tee_oecd_nea_vattenfall_occ_to_stl",
            "stl_to_gmsh_pipe_tee_oecd_nea_vattenfall_manual_stl",
            "stl_to_gmsh_pipe_tee_oecd_nea_vattenfall_generic_planar_cut",
            "stl_to_gmsh_pipe_tee_circular_duct_occ_native",
            "stl_to_gmsh_pipe_tee_circular_duct_occ_to_stl",
            "stl_to_gmsh_pipe_tee_circular_duct_manual_stl",
            "stl_to_gmsh_pipe_tee_square_duct_occ_native",
            "stl_to_gmsh_pipe_tee_square_duct_occ_to_stl",
            "stl_to_gmsh_pipe_tee_square_duct",
            "stl_to_gmsh_pipe_tee_square_duct_generic_planar_cut",
            "stl_to_gmsh_rectangular_duct_occ_native",
            "stl_to_gmsh_rectangular_duct_occ_to_stl",
            "stl_to_gmsh_rectangular_duct_manual_stl",
            "stl_to_gmsh_rectangular_duct_generic_planar_cut",
            "stl_to_gmsh_pipe_bend_s_bend",
            "stl_to_gmsh_pipe_bend_s_bend_occ_native",
            "stl_to_gmsh_pipe_bend_s_bend_generic_planar_cut",
        }
        self.assertTrue(expected_case_ids.issubset(three_d_cases))
        self.assertTrue(all(
            isinstance(three_d_cases[case_id], str) and three_d_cases[case_id].strip()
            for case_id in expected_case_ids
        ))

        square_generic_id = "stl_to_gmsh_pipe_tee_square_duct_generic_planar_cut"
        choices = dict(mesh_case_choices(repository_root))
        self.assertIn(square_generic_id, choices)
        self.assertEqual(
            mesh_case_implementation_language(repository_root, square_generic_id),
            "Python",
        )
        square_generic_entry = next(
            item for item in _catalog(repository_root)["cases"]
            if item["id"] == square_generic_id
        )
        self.assertEqual(square_generic_entry["execution"]["kind"], "python")

    def test_oecd_tee_gui_separates_python_hybrid_and_pure_cpp(self):
        from tools.oneflow_gui.mesh_validation_dialog import MeshValidationDialog

        repository_root = Path(__file__).resolve().parents[2]
        case_ids = {
            "stl_to_gmsh_pipe_tee_oecd_nea_vattenfall",
            "stl_to_gmsh_pipe_tee_oecd_nea_vattenfall_occ_to_stl",
            "stl_to_gmsh_pipe_tee_oecd_nea_vattenfall_manual_stl",
            "stl_to_gmsh_pipe_tee_oecd_nea_vattenfall_generic_planar_cut",
        }
        dialog = MeshValidationDialog(repository_root)
        try:
            pending = [dialog.case_tree.invisibleRootItem()]
            found = {case_id: {} for case_id in case_ids}
            while pending:
                parent = pending.pop()
                for index in range(parent.childCount()):
                    child = parent.child(index)
                    case_id = child.data(0, Qt.ItemDataRole.UserRole)
                    if case_id in found:
                        found[case_id][child.parent().text(0)] = child
                    pending.append(child)

            for case_id, implementations in found.items():
                self.assertEqual(
                    set(implementations), {"Python", "Hybrid", "C++"}, case_id
                )
                self.assertFalse(implementations["Python"].isDisabled(), case_id)
                self.assertFalse(implementations["Hybrid"].isDisabled(), case_id)
                self.assertFalse(implementations["C++"].isDisabled(), case_id)
                self.assertIn("C++", implementations["C++"].text(0))
        finally:
            dialog.close()

    def test_validation_output_label_tracks_selected_case_and_implementation(self):
        from tools.oneflow_gui.mesh_validation_dialog import MeshValidationDialog

        repository_root = Path(__file__).resolve().parents[2]
        case_id = "stl_to_gmsh_pipe_tee_circular_duct_occ_native"
        dialog = MeshValidationDialog(repository_root)
        try:
            leaves = [
                item for items in dialog._case_items.values() for item in items
            ]
            dialog.case_tree.blockSignals(True)
            for item in leaves:
                item.setCheckState(0, Qt.CheckState.Unchecked)
            matches = [
                item for item in leaves
                if item.data(0, Qt.ItemDataRole.UserRole) == case_id
            ]
            self.assertTrue(matches, "Prolate Spheroid must be present in the validation tree")
            cpp_item = next(
                item for item in matches
                if item.data(0, Qt.ItemDataRole.UserRole + 1) == "native_cpp_geometry"
            )
            cpp_item.setCheckState(0, Qt.CheckState.Checked)
            dialog.case_tree.blockSignals(False)
            dialog._refresh_workspace_label()
            expected = mesh_validation_workspace(
                repository_root, case_id,
                dialog.operating_mode_combo.currentData(),
                "native_cpp_geometry",
            )
            self.assertEqual(
                dialog.workspace_label.text(), "Validation output: " + str(expected)
            )

            python_item = next(
                item for item in matches
                if item.data(0, Qt.ItemDataRole.UserRole + 1) == "python_reference"
            )
            dialog.case_tree.blockSignals(True)
            cpp_item.setCheckState(0, Qt.CheckState.Unchecked)
            python_item.setCheckState(0, Qt.CheckState.Checked)
            dialog.case_tree.blockSignals(False)
            dialog._refresh_workspace_label()
            python_expected = mesh_validation_workspace(
                repository_root, case_id,
                dialog.operating_mode_combo.currentData(),
                "python_reference",
            )
            self.assertEqual(
                dialog.workspace_label.text(),
                "Validation output: " + str(python_expected),
            )
            self.assertNotEqual(expected, python_expected)
        finally:
            dialog.close()
            dialog.deleteLater()

    def test_validation_output_label_resolves_prolate_spheroid_with_default_mode_control(self):
        from tools.oneflow_gui.mesh_validation_dialog import MeshValidationDialog

        repository_root = Path(__file__).resolve().parents[2]
        case_id = "stl_to_gmsh_prolate_spheroid_automatic_tetrahedra"
        dialog = MeshValidationDialog(repository_root)
        try:
            leaves = [item for items in dialog._case_items.values() for item in items]
            dialog.case_tree.blockSignals(True)
            for item in leaves:
                item.setCheckState(0, Qt.CheckState.Unchecked)
            selected = next(
                item for item in leaves
                if item.data(0, Qt.ItemDataRole.UserRole) == case_id
            )
            selected.setCheckState(0, Qt.CheckState.Checked)
            dialog.case_tree.blockSignals(False)

            dialog._refresh_workspace_label()
            expected = mesh_validation_workspace(repository_root, case_id)
            self.assertEqual(
                dialog.workspace_label.text(), "Validation output: " + str(expected)
            )
            self.assertIn("prolate_spheroid", str(expected))
        finally:
            dialog.close()
            dialog.deleteLater()

    def test_square_generic_planar_cut_is_present_in_actual_validation_tree(self):
        from tools.oneflow_gui.mesh_validation_dialog import MeshValidationDialog

        repository_root = Path(__file__).resolve().parents[2]
        case_id = "stl_to_gmsh_pipe_tee_square_duct_generic_planar_cut"
        dialog = MeshValidationDialog(repository_root)
        try:
            diagnostic = dialog.repository_catalog_label.text()
            self.assertIn(
                "Catalog: " + str(repository_root / "grid" / "case_catalog.json"),
                diagnostic,
            )
            self.assertIn("Square Generic Planar Cut: FOUND in catalog", diagnostic)
            self.assertIn("INCLUDED in GUI grouping", diagnostic)
            pending = [dialog.case_tree.invisibleRootItem()]
            matches = []
            while pending:
                parent = pending.pop()
                for index in range(parent.childCount()):
                    child = parent.child(index)
                    if child.data(0, Qt.ItemDataRole.UserRole) == case_id:
                        matches.append(child)
                    pending.append(child)

            self.assertEqual(len(matches), 3)
            self.assertEqual({item.parent().text(0) for item in matches}, {"Python", "Hybrid", "C++"})
            for item in matches:
                self.assertIn("Generic Planar Cut", item.text(0))
                self.assertEqual(item.parent().parent().text(0), "STL to Gmsh")
                self.assertEqual(item.parent().parent().parent().text(0), "3D")
                self.assertTrue(item.flags() & Qt.ItemFlag.ItemIsUserCheckable)
        finally:
            dialog.close()
            dialog.deleteLater()

    def test_resolved_geometry_implementation_id_is_preserved_for_run_evidence(self):
        from tools.oneflow_gui.mesh_validation import _catalog, _resolve_mesh_execution

        repository_root = Path(__file__).resolve().parents[2]
        entry = next(
            item for item in _catalog(repository_root)["cases"]
            if item["id"] == "stl_to_gmsh_pipe_bend_90_degree"
        )
        resolved = _resolve_mesh_execution(entry, "native_cpp_geometry")
        self.assertEqual(
            resolved["_resolved_implementation_id"], "native_cpp_geometry"
        )
        with self.assertRaisesRegex(ValueError, "select one explicitly"):
            _resolve_mesh_execution(entry)

    def test_pipe_bend_mesh_to_cfd_selects_native_cpp_geometry_implementation(self):
        repository_root = Path(__file__).resolve().parents[2]
        case_id = "stl_to_gmsh_pipe_bend_90_degree"
        cases = build_mesh_validation_cases(
            repository_root, case_id, "laminar_flat_plate",
            implementation_id="native_cpp_geometry",
        )
        self.assertEqual(
            [item["id"] for item in cases],
            ["stl_to_gmsh", "gmsh_to_cgns", "cgns_to_oneflow", "oneflow_cfd_solve"],
        )
        default_cases = build_mesh_validation_cases(
            repository_root, case_id, "laminar_flat_plate",
            implementation_id="python_reference",
        )
        self.assertEqual(
            cases[1:], default_cases[1:],
            "Changing Geometry Producer must not alter downstream conversion or CFD stages.",
        )
        self.assertNotEqual(cases[0]["directory"], default_cases[0]["directory"])
        self.assertEqual(cases[0]["outputs"], default_cases[0]["outputs"])
        self.assertEqual(cases[0]["validation"], default_cases[0]["validation"])
        catalog = json.loads(
            (repository_root / "grid/case_catalog.json").read_text(encoding="utf-8")
        )
        entry = next(item for item in catalog["cases"] if item["id"] == case_id)
        command = _mesh_case_command(
            repository_root, entry, Path("OneFLOW.exe"), Path("gmsh"),
            Path("stage"), implementation_id="native_cpp_geometry",
        )
        self.assertEqual(command[0], sys.executable)
        self.assertEqual(
            Path(command[1]).resolve(),
            (repository_root / "grid/stl_to_gmsh/3d/pipe_bend/90_degree/automatic_tetrahedra/cpp/run_case.py").resolve(),
        )
        hybrid_command = _mesh_case_command(
            repository_root, entry, Path("OneFLOW.exe"), Path("gmsh"),
            Path("stage"), implementation_id="hybrid",
        )
        self.assertEqual(
            Path(hybrid_command[1]).resolve(),
            (repository_root / "grid/stl_to_gmsh/3d/pipe_bend/90_degree/automatic_tetrahedra/hybrid/run_case.py").resolve(),
        )
        hybrid_workspace = mesh_validation_workspace(
            repository_root, case_id, implementation_id="hybrid"
        )
        self.assertEqual(hybrid_workspace.name, "hybrid")
        self.assertIn("--case-directory", command)
        self.assertIn("--gmsh", command)
        with self.assertRaisesRegex(
            ValueError, "select one explicitly"
        ):
            _mesh_case_command(
                repository_root, entry, Path("OneFLOW.exe"), Path("gmsh"),
                Path("stage"),
            )
        cpp_workspace = mesh_validation_workspace(
            repository_root, case_id, implementation_id="native_cpp_geometry"
        )
        python_workspace = mesh_validation_workspace(
            repository_root, case_id, implementation_id="python_reference"
        )
        self.assertNotEqual(cpp_workspace, python_workspace)
        self.assertEqual(cpp_workspace.name, "cpp")
        self.assertEqual(python_workspace.name, "python")
        shared_workspace = mesh_validation_workspace(repository_root, case_id)
        self.assertEqual(cpp_workspace.parent, shared_workspace)
        self.assertEqual(python_workspace.parent, shared_workspace)
        with self.assertRaisesRegex(ValueError, "no implementation"):
            build_mesh_validation_cases(
                repository_root, case_id, "laminar_flat_plate",
                implementation_id="missing_variant",
            )

    def test_s_bend_generic_planar_cut_has_python_workspace(self):
        repository_root = Path(__file__).resolve().parents[2]
        case_id = "stl_to_gmsh_pipe_bend_s_bend_generic_planar_cut"
        options = mesh_case_implementation_options(repository_root, case_id)
        self.assertEqual(
            options,
            (
                ("python_reference", "Python Reference", False),
                ("hybrid", "C++ & Python", False),
                ("native_cpp_geometry", "Native C++", False),
            ),
        )
        paths = SimpleNamespace(mesh_validation=self.root / ".oneflow" / "mesh-validation")
        with mock.patch(
            "tools.oneflow_gui.mesh_validation.UserDataPaths.discover",
            return_value=paths,
        ):
            workspace = mesh_validation_workspace(
                repository_root, case_id, implementation_id="python_reference"
            )
        self.assertEqual(
            workspace,
            paths.mesh_validation / "pipe_bend" / "s_bend"
            / "generic_planar_cut" / "automatic_tetrahedra"
            / "inlet_outlet" / "python",
        )

    def test_90_degree_occ_routes_have_python_and_cpp_workspaces(self):
        repository_root = Path(__file__).resolve().parents[2]
        catalog = json.loads(
            (repository_root / "grid/case_catalog.json").read_text(encoding="utf-8")
        )
        paths = SimpleNamespace(
            mesh_validation=self.root / ".oneflow" / "mesh-validation"
        )
        expected_options = (
            ("python_reference", "Python", False),
            ("hybrid", "C++ & Python", False),
            ("native_cpp_geometry", "C++", False),
        )
        for route in ("occ_native", "occ_to_stl"):
            case_id = f"stl_to_gmsh_pipe_bend_90_degree_{route}"
            entry = next(item for item in catalog["cases"] if item["id"] == case_id)
            self.assertEqual(
                mesh_case_implementation_options(repository_root, case_id),
                expected_options,
            )
            implementations = {
                item["id"]: item
                for item in entry["execution"]["implementations"]
            }
            expected_root = (
                paths.mesh_validation / "pipe_bend" / "90_degree"
                / route / "automatic_tetrahedra" / "inlet_outlet"
            )
            with mock.patch(
                "tools.oneflow_gui.mesh_validation.UserDataPaths.discover",
                return_value=paths,
            ):
                for implementation_id, component in (
                    ("python_reference", "python"),
                    ("hybrid", "hybrid"),
                    ("native_cpp_geometry", "cpp"),
                ):
                    with self.subTest(route=route, implementation=implementation_id):
                        workspace = mesh_validation_workspace(
                            repository_root, case_id,
                            implementation_id=implementation_id,
                        )
                        self.assertEqual(workspace, expected_root / component)
                        command = _mesh_case_command(
                            repository_root, entry, Path("OneFLOW.exe"),
                            Path("gmsh"), Path("stage"),
                            implementation_id=implementation_id,
                        )
                        self.assertEqual(
                            Path(command[1]).resolve(),
                            (repository_root / implementations[implementation_id]["script"]).resolve(),
                        )

    def test_90_degree_manual_stl_uses_symmetric_cpp_python_workspaces(self):
        repository_root = Path(__file__).resolve().parents[2]
        catalog = json.loads(
            (repository_root / "grid/case_catalog.json").read_text(encoding="utf-8")
        )
        entry = next(
            item for item in catalog["cases"]
            if item["id"] == "stl_to_gmsh_pipe_bend_90_degree_manual_stl"
        )
        self.assertEqual(
            mesh_case_implementation_options(repository_root, entry["id"]),
            (
                ("python_reference", "Python Reference", False),
                ("hybrid", "C++ & Python", False),
                ("native_cpp_geometry", "Native C++ (Production)", False),
            ),
        )
        paths = SimpleNamespace(
            mesh_validation=self.root / ".oneflow" / "mesh-validation"
        )
        with mock.patch(
            "tools.oneflow_gui.mesh_validation.UserDataPaths.discover",
            return_value=paths,
        ):
            python_workspace = mesh_validation_workspace(
                repository_root, entry["id"], implementation_id="python_reference"
            )
            cpp_workspace = mesh_validation_workspace(
                repository_root, entry["id"], implementation_id="native_cpp_geometry"
            )
            hybrid_workspace = mesh_validation_workspace(
                repository_root, entry["id"], implementation_id="hybrid"
            )
        expected = (
            paths.mesh_validation / "pipe_bend" / "90_degree"
            / "manual_stl" / "automatic_tetrahedra" / "inlet_outlet"
        )
        self.assertEqual(python_workspace, expected / "python")
        self.assertEqual(hybrid_workspace, expected / "hybrid")
        self.assertEqual(cpp_workspace, expected / "cpp")
        python_command = _mesh_case_command(
            repository_root, entry, Path("OneFLOW.exe"), Path("gmsh"),
            Path("stage"), implementation_id="python_reference",
        )
        self.assertEqual(
            Path(python_command[1]).resolve(),
            (repository_root / entry["execution"]["implementations"][0]["script"]).resolve(),
        )
        hybrid_command = _mesh_case_command(
            repository_root, entry, Path("OneFLOW.exe"), Path("gmsh"),
            Path("stage"), implementation_id="hybrid",
        )
        self.assertEqual(
            Path(hybrid_command[1]).resolve(),
            (repository_root / "grid/stl_to_gmsh/run_pipe_geometry_hybrid_case.py").resolve(),
        )
        cpp_command = _mesh_case_command(
            repository_root, entry, Path("OneFLOW.exe"), Path("gmsh"),
            Path("stage"), implementation_id="native_cpp_geometry",
        )
        self.assertEqual(
            Path(cpp_command[1]).resolve(),
            (repository_root / "grid/stl_to_gmsh/run_pipe_geometry_native_cpp_case.py").resolve(),
        )
        geometry_index = cpp_command.index("--geometry")
        self.assertEqual(cpp_command[geometry_index + 1], "pipe-bend")

    def test_hybrid_choice_is_presented_as_cpp_and_python(self):
        repository_root = Path(__file__).resolve().parents[2]
        options = mesh_case_implementation_options(
            repository_root, "stl_to_gmsh_pipe_tee_circular_duct_occ_native"
        )
        hybrid = next(item for item in options if item[0] == "hybrid")
        self.assertEqual(hybrid[1], "C++ & Python")

    def test_pipe_tee_validation_supports_all_three_operating_modes(self):
        repository_root = Path(__file__).resolve().parents[2]
        catalog = json.loads(
            (repository_root / "grid/case_catalog.json").read_text(encoding="utf-8")
        )
        entry = next(
            item for item in catalog["cases"]
            if item["id"] == "stl_to_gmsh_pipe_tee_oecd_nea_vattenfall"
        )
        for mode, expected_boundaries in (
            ("main_left_branch_inlets", {"main_left_inflow", "branch_inflow", "main_right_outflow"}),
            ("main_inlets", {"main_left_inflow", "main_right_inflow", "branch_outflow"}),
            ("branch_inlet", {"main_left_outflow", "main_right_outflow", "branch_inflow"}),
        ):
            with mock.patch(
                "tools.oneflow_gui.mesh_validation.discover_geometry_executable",
                return_value=repository_root / "build/bin/Debug/OneFLOW_Geometry_CLI",
            ):
                command = _mesh_case_command(
                    repository_root, entry, Path("OneFLOW.exe"), Path("gmsh"),
                    Path("stage"), mode, implementation_id="cpp",
                )
            mode_index = command.index("--operating-mode")
            self.assertEqual(command[mode_index + 1], mode)
            groups = _pipe_tee_required_physical_groups(mode)
            self.assertEqual(
                {item["name"] for item in groups if item["dimension"] == 2},
                {"wall", *expected_boundaries},
            )
            self.assertEqual(
                [item for item in groups if item["dimension"] == 3],
                [{"name": "fluid_domain", "dimension": 3}],
            )
        with self.assertRaisesRegex(ValueError, "Unsupported T-junction operating mode"):
            _pipe_tee_required_physical_groups("benchmark")
        occ_workspace = mesh_validation_workspace(
            repository_root, "stl_to_gmsh_pipe_tee_circular_duct_occ_native"
        )
        stl_workspace = mesh_validation_workspace(
            repository_root, "stl_to_gmsh_pipe_tee_circular_duct_occ_to_stl",
            implementation_id="python_reference",
        )
        self.assertEqual(occ_workspace.parts[-4:], (
            "circular_duct", "occ_native", "automatic_tetrahedra", "main_left_branch_inlets",
        ))
        self.assertEqual(stl_workspace.parts[-5:], (
            "circular_duct", "occ_to_stl", "automatic_tetrahedra",
            "main_left_branch_inlets", "python",
        ))
        self.assertNotEqual(occ_workspace, stl_workspace)
        python_workspace = mesh_validation_workspace(
            repository_root, "stl_to_gmsh_pipe_tee_circular_duct_occ_native",
            implementation_id="python_reference",
        )
        cpp_workspace = mesh_validation_workspace(
            repository_root, "stl_to_gmsh_pipe_tee_circular_duct_occ_native",
            implementation_id="native_cpp_geometry",
        )
        self.assertEqual(python_workspace, occ_workspace / "python")
        self.assertEqual(cpp_workspace, occ_workspace / "cpp")
        self.assertEqual(occ_workspace.parts[-5], "pipe_tee")
        self.assertEqual(stl_workspace.parts[-6], "pipe_tee")
        for route in ("occ_native", "occ_to_stl", "manual_stl", "generic_planar_cut"):
            case_id = f"stl_to_gmsh_pipe_tee_circular_duct_{route}"
            route_entry = next(item for item in catalog["cases"] if item["id"] == case_id)
            implementations = {
                item["id"]: item for item in route_entry["execution"]["implementations"]
            }
            self.assertEqual(set(implementations), {"python_reference", "hybrid", "native_cpp_geometry"})
            hybrid = implementations["hybrid"]
            self.assertEqual(hybrid["kind"], "hybrid")
            self.assertTrue((repository_root / hybrid["script"]).is_file(), case_id)
            options = mesh_case_implementation_options(repository_root, case_id)
            self.assertEqual(
                [item[0] for item in options],
                ["python_reference", "hybrid", "native_cpp_geometry"],
                case_id,
            )
            self.assertEqual(options[1][1], "C++ & Python", case_id)
            cpp = implementations["native_cpp_geometry"]
            self.assertEqual(cpp["kind"], "cpp")
            with mock.patch(
                "tools.oneflow_gui.mesh_validation.discover_geometry_executable",
                return_value=Path("OneFLOW_Geometry_CLI.exe"),
            ):
                command = _mesh_case_command(
                    repository_root, route_entry, Path("OneFLOW.exe"), Path("gmsh"),
                    Path("stage"), implementation_id="native_cpp_geometry",
                )
            if cpp.get("runner") == "native_cli":
                self.assertTrue(cpp.get("command"), case_id)
                self.assertNotIn("script", cpp, case_id)
                self.assertEqual(Path(command[0]), Path("OneFLOW_Geometry_CLI.exe"))
                self.assertEqual(command[1], cpp["command"])
                self.assertIn("--case-directory", command)
                self.assertIn("--gmsh", command)
                self.assertEqual(
                    command[command.index("--operating-mode") + 1],
                    "main_left_branch_inlets",
                )
            else:
                cpp_script = repository_root / cpp["script"]
                self.assertTrue(cpp_script.is_file(), case_id)
                self.assertEqual(Path(command[1]).resolve(), cpp_script.resolve())
                self.assertIn("--executable", command)
                self.assertEqual(command[-2:], ["--operating-mode", "main_left_branch_inlets"])
            cpp_route_workspace = mesh_validation_workspace(
                repository_root, case_id, implementation_id="native_cpp_geometry",
            )
            self.assertEqual(cpp_route_workspace.parts[-1], "cpp")
            hybrid_workspace = mesh_validation_workspace(
                repository_root, case_id, implementation_id="hybrid",
            )
            self.assertEqual(hybrid_workspace.parts[-1], "hybrid")
            for shared_script in route_entry["execution"]["shared_runner_scripts"]:
                self.assertTrue((repository_root / shared_script).is_file(), shared_script)
        ordered_3d_ids = [
            case_id
            for dimension, cases in mesh_case_groups(repository_root)
            if dimension == "3D"
            for case_id, _title in cases
        ]
        circular_route_order = (
            "stl_to_gmsh_pipe_tee_circular_duct_occ_native",
            "stl_to_gmsh_pipe_tee_circular_duct_occ_to_stl",
            "stl_to_gmsh_pipe_tee_circular_duct_manual_stl",
            "stl_to_gmsh_pipe_tee_circular_duct_generic_planar_cut",
        )
        circular_start = ordered_3d_ids.index(circular_route_order[0])
        self.assertEqual(
            ordered_3d_ids[circular_start:circular_start + len(circular_route_order)],
            list(circular_route_order),
            "Circular Duct routes must remain adjacent in Mesh-to-CFD Validation.",
        )
        self.assertNotIn("stl_to_gmsh_pipe_tee_oecd_nea_vattenfall", occ_workspace.parts)
        self.assertNotEqual(
            mesh_validation_workspace(
                repository_root, "stl_to_gmsh_pipe_tee_oecd_nea_vattenfall", "main_inlets"
            ),
            mesh_validation_workspace(
                repository_root, "stl_to_gmsh_pipe_tee_oecd_nea_vattenfall", "branch_inlet"
            ),
        )
        with self.assertRaisesRegex(ValueError, "only supported"):
            mesh_validation_workspace(
                repository_root, "stl_to_gmsh_pipe_bend_90_degree", "main_inlets"
            )

    def test_s_bend_manual_stl_native_cpp_uses_shared_geometry_runner(self):
        repository_root = Path(__file__).resolve().parents[2]
        catalog = json.loads(
            (repository_root / "grid/case_catalog.json").read_text(encoding="utf-8")
        )
        entry = next(
            item for item in catalog["cases"]
            if item["id"] == "stl_to_gmsh_pipe_bend_s_bend_manual_stl"
        )
        implementations = {
            item["id"]: item for item in entry["execution"]["implementations"]
        }
        cpp = implementations["native_cpp_geometry"]
        command = _mesh_case_command(
            repository_root, entry, Path("OneFLOW.exe"), Path("gmsh"),
            Path("stage"), implementation_id="native_cpp_geometry",
        )
        cpp_script = repository_root / cpp["script"]
        self.assertEqual(Path(command[1]).resolve(), cpp_script.resolve())
        self.assertEqual(
            cpp["script"], "grid/stl_to_gmsh/run_pipe_geometry_native_cpp_case.py"
        )
        self.assertEqual(cpp.get("geometry"), "s-bend")
        cpp_source = cpp_script.read_text(encoding="utf-8")
        self.assertIn('"s-bend": "s_bend"', cpp_source)
        self.assertIn('"mesh-stl-volume"', cpp_source)

        hybrid = implementations["hybrid"]
        hybrid_command = _mesh_case_command(
            repository_root, entry, Path("OneFLOW.exe"), Path("gmsh"),
            Path("stage"), implementation_id="hybrid",
        )
        self.assertEqual(
            Path(hybrid_command[1]).resolve(),
            (repository_root / hybrid["script"]).resolve(),
        )
        self.assertEqual(
            hybrid_command[hybrid_command.index("--geometry") + 1],
            hybrid["geometry"],
        )
        hybrid_workspace = mesh_validation_workspace(
            repository_root, entry["id"], implementation_id="hybrid"
        )
        self.assertEqual(hybrid_workspace.parts[-1], "hybrid")
        geometry_index = command.index("--geometry")
        self.assertEqual(command[geometry_index + 1], cpp["geometry"])
        cpp_workspace = mesh_validation_workspace(
            repository_root, entry["id"], implementation_id="native_cpp_geometry"
        )
        self.assertEqual(cpp_workspace.parts[-1], "cpp")


    def test_pipe_tee_runs_the_complete_three_dimensional_cfd_smoke_chain(self):
        repository_root = Path(__file__).resolve().parents[2]
        case_id = "stl_to_gmsh_pipe_tee_oecd_nea_vattenfall"
        cases = build_mesh_validation_cases(
            repository_root, case_id, "laminar_flat_plate",
            implementation_id="python_reference",
        )
        expected_steps = [
            "stl_to_gmsh", "gmsh_to_cgns", "cgns_to_oneflow",
            "oneflow_cfd_solve",
        ]
        self.assertEqual([item["id"] for item in cases], expected_steps)
        from tools.oneflow_gui.mesh_validation import _catalog

        catalog_entry = next(
            item for item in _catalog(repository_root)["cases"]
            if item["id"] == case_id
        )
        python_implementation = next(
            item for item in catalog_entry["execution"]["implementations"]
            if item["id"] == "python_reference"
        )
        python_case_directory = (
            Path(catalog_entry["directory"]) / python_implementation["workspace_component"]
        ).as_posix()
        self.assertEqual(cases[0]["directory"], python_case_directory)
        expected_mesh = json.loads(
            (repository_root / python_case_directory / "expected.json").read_text(
                encoding="utf-8"
            )
        )
        mesh_stem = Path(expected_mesh["artifact"]["mesh_file"]).stem
        self.assertEqual(
            cases[0]["outputs"][0]["path"],
            f"results/{expected_mesh['artifact']['mesh_file']}",
        )
        self.assertEqual(cases[2]["outputs"], [
            {"id": "oneflow_grid", "path": f"results/{mesh_stem}.oneflow.grid",
             "parameter_file": "script/grid.txt", "setting": "targetGridFileName"},
            {"id": "bc_region_map", "path": f"results/{mesh_stem}_bcRegionMap.txt",
             "parameter_file": "script/grid.txt", "setting": "bcRegionMapFile"},
            {"id": "grid_info", "path": f"results/{mesh_stem}.info.json",
             "parameter_file": "script/grid.txt", "setting": "gridInfoFileName"},
        ])
        self.assertEqual(cases[3]["runtime_directory"], "oneflow_cfd_solve")
        self.assertEqual(cases[3]["directory"], "test/cfd/plateuns2dslau2")
        self.assertEqual(cases[3]["inputs"][0]["artifact"], "oneflow_grid")
        self.assertEqual(cases[3]["inputs"][1]["artifact"], "bc_region_map")
        self.assertEqual(cases[3]["inputs"][0]["setting"], "gridFileName")
        self.assertEqual(cases[3]["inputs"][1]["setting"], "bcRegionMapFile")

        lifecycle = mesh_case_lifecycle_summary(repository_root, case_id)
        self.assertEqual(
            lifecycle["verification_stages"],
            ["geometry", "surface_regions", "volume_mesh", "msh_to_cgns",
             "oneflow_ingestion", "cfd_smoke"],
        )
        stage_states = {item["id"]: item for item in lifecycle["stages"]}
        for stage_id in ("oneflow_ingestion", "cfd_smoke"):
            self.assertEqual(stage_states[stage_id]["implementation_status"], "implemented")
            self.assertTrue(stage_states[stage_id]["in_current_scope"])
        self.assertEqual(stage_states["oneflow_ingestion"]["verification_status"], "not_run")
        self.assertEqual(stage_states["cfd_smoke"]["verification_status"], "not_run")

    def test_native_cube_single_hex_runs_the_complete_cfd_smoke_chain(self):
        cases = build_mesh_validation_cases(self.root, "native_cube", "laminar_flat_plate")
        self.assertEqual([item["id"] for item in cases],
                         ["stl_to_gmsh", "gmsh_to_cgns", "cgns_to_oneflow",
                          "oneflow_cfd_solve"])
        self.assertEqual(cases[0]["directory"], "grid/stl_to_gmsh/3d/fixtures/cube/single_hex/cpp")
        self.assertEqual(cases[0]["runtime_directory"], "stl_to_gmsh")
        self.assertEqual(cases[3]["directory"], "test/cfd/plateuns2dslau2")
        self.assertEqual(cases[3]["runtime_directory"], "oneflow_cfd_solve")
        self.assertEqual(cases[3]["inputs"][0]["artifact"], "oneflow_grid")
        self.assertEqual(cases[3]["inputs"][1]["artifact"], "bc_region_map")
        self.assertEqual(cases[0]["outputs"][0]["path"], "results/cube_single_hex.msh")
        self.assertEqual(cases[2]["outputs"], [
            {"id": "oneflow_grid", "path": "results/cube_single_hex.oneflow.grid",
             "parameter_file": "script/grid.txt", "setting": "targetGridFileName"},
            {"id": "bc_region_map", "path": "results/cube_single_hex_bcRegionMap.txt",
             "parameter_file": "script/grid.txt", "setting": "bcRegionMapFile"},
            {"id": "grid_info", "path": "results/cube_single_hex.info.json",
             "parameter_file": "script/grid.txt", "setting": "gridInfoFileName"},
        ])

    def test_existing_cylinder_mesh_runs_the_complete_3d_cfd_smoke_chain(self):
        cases = build_mesh_validation_cases(
            self.root, "cylinder_existing_mesh", "laminar_flat_plate"
        )
        self.assertEqual(
            [item["id"] for item in cases],
            ["stl_to_gmsh", "gmsh_to_cgns", "cgns_to_oneflow", "oneflow_cfd_solve"],
        )
        self.assertEqual(cases[0]["directory"],
                         "grid/stl_to_gmsh/3d/fixtures/cylinder_internal_flow")
        self.assertEqual(cases[0]["outputs"][0]["path"],
                         "results/cylinder_internal_flow.msh")
        self.assertEqual(cases[3]["runtime_directory"], "oneflow_cfd_solve")
        self.assertEqual(cases[3]["directory"], "test/cfd/plateuns2dslau2")
        self.assertEqual(cases[3]["inputs"][0]["artifact"], "oneflow_grid")
        self.assertEqual(cases[3]["inputs"][1]["artifact"], "bc_region_map")

    def test_unit_sphere_cases_run_the_complete_3d_cfd_smoke_chain(self):
        choices = dict(mesh_case_choices(self.root))
        self.assertIn("native_sphere", choices)
        self.assertIn("python_sphere", choices)
        groups = dict(mesh_case_groups(self.root))
        self.assertIn("native_sphere", dict(groups["3D"]))
        self.assertIn("python_sphere", dict(groups["3D"]))

        native = build_mesh_validation_cases(
            self.root, "native_sphere", "laminar_flat_plate"
        )
        python = build_mesh_validation_cases(
            self.root, "python_sphere", "laminar_flat_plate"
        )
        expected_steps = ["stl_to_gmsh", "gmsh_to_cgns", "cgns_to_oneflow", "oneflow_cfd_solve"]
        self.assertEqual([item["id"] for item in native], expected_steps)
        self.assertEqual([item["id"] for item in python], expected_steps)
        self.assertEqual(
            native[0]["directory"],
            "grid/stl_to_gmsh/3d/fixtures/sphere/automatic_tetrahedra/cpp",
        )
        self.assertEqual(
            native[0]["outputs"][0]["path"],
            "results/sphere_automatic_tetrahedra.msh",
        )
        self.assertEqual(
            python[0]["directory"],
            "grid/stl_to_gmsh/3d/fixtures/sphere/automatic_tetrahedra/python",
        )
        self.assertEqual(
            python[0]["outputs"][0]["path"],
            "results/sphere_automatic_tetrahedra.msh",
        )
        self.assertEqual(
            native[2]["outputs"][0]["path"],
            "results/sphere_automatic_tetrahedra.oneflow.grid",
        )
        self.assertEqual(native[3]["runtime_directory"], "oneflow_cfd_solve")
        self.assertEqual(python[3]["runtime_directory"], "oneflow_cfd_solve")
        self.assertEqual(native[3]["directory"], "test/cfd/plateuns2dslau2")
        self.assertEqual(python[3]["directory"], "test/cfd/plateuns2dslau2")

    def test_oblique_cut_native_and_python_cases_are_registered_for_validation(self):
        native_id = "stl_to_gmsh_cylinder_internal_flow_oblique_cut"
        python_id = "stl_to_gmsh_python_cylinder_internal_flow_oblique_cut"
        choices = dict(mesh_case_choices(self.root))
        self.assertIn(native_id, choices)
        self.assertIn(python_id, choices)

        native = build_mesh_validation_cases(
            self.root, native_id, "laminar_flat_plate"
        )
        python = build_mesh_validation_cases(
            self.root, python_id, "laminar_flat_plate"
        )
        expected_steps = [
            "stl_to_gmsh", "gmsh_to_cgns", "cgns_to_oneflow",
            "oneflow_cfd_solve",
        ]
        self.assertEqual([item["id"] for item in native], expected_steps)
        self.assertEqual([item["id"] for item in python], expected_steps)
        self.assertEqual(
            native[0]["directory"],
            "grid/stl_to_gmsh/3d/fixtures/cylinder_internal_flow/oblique_cut/cpp",
        )
        self.assertEqual(
            native[0]["outputs"][0]["path"],
            "results/cylinder_oblique_cut.msh",
        )
        self.assertEqual(
            python[0]["directory"],
            "grid/stl_to_gmsh/3d/fixtures/cylinder_internal_flow/oblique_cut/python",
        )
        self.assertEqual(
            python[0]["outputs"][0]["path"],
            "results/cylinder_oblique_cut.msh",
        )
        self.assertEqual(native[0]["runtime_directory"], "stl_to_gmsh")
        self.assertEqual(native[3]["directory"], "test/cfd/plateuns2dslau2")

    def test_python_cube_single_hex_runs_the_complete_cfd_smoke_chain(self):
        cube_dir = self.root / "grid/stl_to_gmsh/3d/fixtures/cube/single_hex/python"
        (cube_dir / "script").mkdir(parents=True, exist_ok=True)
        (cube_dir / "script/layout.json").write_text(
            json.dumps({"mesh_dimension": 3}), encoding="utf-8"
        )
        (cube_dir / "expected.json").write_text(
            json.dumps({"artifact": {"mesh_file": "cube_single_hex.msh"}}),
            encoding="utf-8",
        )
        cases = build_mesh_validation_cases(
            self.root, "python_cube", "laminar_flat_plate"
        )
        self.assertEqual([item["id"] for item in cases],
                         ["stl_to_gmsh", "gmsh_to_cgns", "cgns_to_oneflow",
                          "oneflow_cfd_solve"])
        self.assertEqual(cases[0]["validation"], {
            "kind": "gmsh_msh4", "path": "results/cube_single_hex.msh"
        })
        self.assertEqual(cases[2]["outputs"][1]["path"],
                         "results/cube_single_hex_bcRegionMap.txt")
        self.assertEqual(cases[2]["outputs"][2]["path"],
                         "results/cube_single_hex.info.json")
        self.assertIn("oneflow_cfd_solve", [item["id"] for item in cases])

    def test_first_cfd_template_is_the_existing_laminar_flat_plate_case(self):
        self.assertEqual(cfd_template_choices(), (("laminar_flat_plate", "Laminar Flat Plate"),))

    def test_selected_case_builds_conversion_chain_and_real_cfd_consumer(self):
        cases = build_mesh_validation_cases(self.root, "stl_to_gmsh_square", "laminar_flat_plate")
        self.assertEqual(len(cases), 4)
        self.assertEqual(cases[0]["id"], "stl_to_gmsh")
        self.assertEqual(cases[0]["outputs"][0]["id"], "gmsh_mesh")
        self.assertEqual(cases[0]["outputs"][0]["path"], "results/square.msh")
        self.assertEqual(
            [item["runtime_directory"] for item in cases],
            ["stl_to_gmsh", "gmsh_to_cgns", "cgns_to_oneflow", "oneflow_cfd_solve"],
        )
        self.assertEqual(cases[1]["id"], "gmsh_to_cgns")
        self.assertEqual(cases[1]["depends_on"], ["stl_to_gmsh"])
        self.assertEqual(cases[1]["directory"], "grid/conversion/gmsh_to_cgns")
        self.assertEqual(cases[1]["outputs"][0], {
            "id": "cgns_mesh", "path": "results/square.cgns",
            "parameter_file": "script/grid.txt", "setting": "targetGridFileName",
        })
        self.assertEqual(cases[2]["id"], "cgns_to_oneflow")
        self.assertEqual(cases[2]["depends_on"], ["gmsh_to_cgns"])
        self.assertEqual(cases[2]["directory"], "grid/conversion/cgns_to_oneflow")
        self.assertEqual(cases[2]["outputs"], [
            {"id": "oneflow_grid", "path": "results/square.oneflow.grid",
             "parameter_file": "script/grid.txt", "setting": "targetGridFileName"},
            {"id": "bc_region_map", "path": "results/square_bcRegionMap.txt",
             "parameter_file": "script/grid.txt", "setting": "bcRegionMapFile"},
            {"id": "grid_info", "path": "results/square.info.json",
             "parameter_file": "script/grid.txt", "setting": "gridInfoFileName"},
        ])
        self.assertEqual(cases[3]["id"], "oneflow_cfd_solve")
        self.assertEqual(cases[3]["depends_on"], ["cgns_to_oneflow"])
        self.assertEqual(cases[3]["directory"], "test/cfd/plateuns2dslau2")
        self.assertEqual(cases[3]["inputs"], [
            {"artifact": "oneflow_grid", "setting": "gridFileName",
             "parameter_file": "script/cfd.txt"},
            {"artifact": "bc_region_map", "setting": "bcRegionMapFile",
             "parameter_file": "script/cfd.txt"},
        ])

    def test_run_report_rows_are_ready_for_gui_display(self):
        rows = run_report_stage_rows({
            "stages": {
                "mesh_generation": {"status": "PASS", "message": "MSH checked."},
                "gmsh_to_cgns": {"status": "FAIL", "message": "CGNS writer failed."},
                "cfd_smoke": {"status": "NOT_RUN"},
            }
        })
        self.assertEqual(rows, (
            ("mesh_generation", "PASS", "MSH checked."),
            ("gmsh_to_cgns", "FAIL", "CGNS writer failed."),
            ("cfd_smoke", "NOT_RUN", ""),
        ))
        with self.assertRaisesRegex(ValueError, "must be an object"):
            run_report_stage_rows({"stages": []})

    def test_workflow_graph_maps_to_common_report_states(self):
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

    def test_existing_mesh_report_names_the_input_stage_without_claiming_generation(self):
        result = WorkflowGraphRunResult("succeeded", (
            CaseExecutionResult("stl_to_gmsh", "succeeded", "Staged existing mesh."),
            CaseExecutionResult("gmsh_to_cgns", "succeeded", "CGNS written."),
            CaseExecutionResult("cgns_to_oneflow", "succeeded", "Grid loaded."),
        ))
        stages = _mesh_validation_stage_results(result, existing_mesh=True)
        self.assertIn("existing_msh_input", stages)
        self.assertNotIn("mesh_generation", stages)
        self.assertEqual(stages["existing_msh_input"]["status"], "PASS")

    def test_successful_handoff_does_not_claim_cfd_or_quality_validation(self):
        result = WorkflowGraphRunResult("succeeded", (
            CaseExecutionResult("stl_to_gmsh", "succeeded", "MSH inspected."),
            CaseExecutionResult("gmsh_to_cgns", "succeeded", "CGNS written."),
            CaseExecutionResult("cgns_to_oneflow", "succeeded", "Grid loaded."),
        ))
        stages = _mesh_validation_stage_results(result)
        self.assertEqual(stages["cfd_smoke"]["status"], "NOT_RUN")
        self.assertEqual(stages["mesh_quality"]["status"], "NOT_CHECKED")
        self.assertEqual(stages["cfd_accuracy"]["status"], "NOT_CHECKED")

    def test_report_records_final_graph_status_and_blocked_steps(self):
        result = WorkflowGraphRunResult("failed", (
            CaseExecutionResult("stl_to_gmsh", "succeeded", "OneFLOW exited successfully."),
            CaseExecutionResult(
                "gmsh_to_cgns", "failed",
                "Declared output artifacts were not produced: results/mesh.cgns",
            ),
            CaseExecutionResult(
                "cgns_to_oneflow", "skipped", "Blocked by unsuccessful dependencies: gmsh_to_cgns",
            ),
            CaseExecutionResult(
                "oneflow_cfd_solve", "skipped", "Blocked by unsuccessful dependencies: cgns_to_oneflow",
            ),
        ))
        self.assertEqual(_graph_step_records(result), [
            {"case_id": "stl_to_gmsh", "status": "succeeded",
             "message": "OneFLOW exited successfully.", "return_code": None,
             "cleanup": None, "output_errors": []},
            {"case_id": "gmsh_to_cgns", "status": "failed",
             "message": "Declared output artifacts were not produced: results/mesh.cgns",
             "return_code": None, "cleanup": None, "output_errors": []},
            {"case_id": "cgns_to_oneflow", "status": "skipped",
             "message": "Blocked by unsuccessful dependencies: gmsh_to_cgns",
             "return_code": None, "cleanup": None, "output_errors": []},
            {"case_id": "oneflow_cfd_solve", "status": "skipped",
             "message": "Blocked by unsuccessful dependencies: cgns_to_oneflow",
             "return_code": None, "cleanup": None, "output_errors": []},
        ])

    def test_graph_step_records_preserve_process_diagnostics(self):
        cleanup = ProcessCleanupResult(
            "posix_process_group",
            (ProcessCleanupOperation("posix_process_group", True, False, "permission denied"),),
        )
        errors = ("stdout read failed: OSError: pipe closed",)
        result = WorkflowGraphRunResult("failed", (
            CaseExecutionResult(
                "stl_to_gmsh", "failed", "Process output stream failed; cleanup failed",
                return_code=0, cleanup=cleanup, output_errors=errors,
            ),
        ))

        record = _graph_step_records(result)[0]
        self.assertEqual(record["return_code"], 0)
        self.assertEqual(record["cleanup"]["success"], False)
        self.assertEqual(record["output_errors"], list(errors))

    def test_prolate_spheroid_native_and_python_cases_are_validation_choices(self):
        repository_root = Path(__file__).resolve().parents[2]
        choices = {case_id for case_id, _title in mesh_case_choices(repository_root)}
        for case_id in (
            "stl_to_gmsh_prolate_spheroid_automatic_tetrahedra",
            "stl_to_gmsh_python_prolate_spheroid_automatic_tetrahedra",
        ):
            self.assertIn(case_id, choices)
            graph = build_mesh_validation_cases(
                repository_root, case_id, "laminar_flat_plate"
            )
            self.assertEqual(len(graph), 4)
            self.assertEqual(graph[0]["id"], "stl_to_gmsh")
            self.assertEqual(
                graph[0]["outputs"][0]["path"],
                "results/prolate_spheroid_automatic_tetrahedra.msh",
            )
            self.assertEqual(graph[-1]["id"], "oneflow_cfd_solve")

    def test_downstream_lineage_artifacts_are_collected_from_validation_cases(self):
        steps = [
            {"id": "stl_to_gmsh", "runtime_directory": "stl_to_gmsh",
             "outputs": [{"id": "gmsh_mesh", "path": "results/mesh.msh"}]},
            {"id": "gmsh_to_cgns", "runtime_directory": "gmsh_to_cgns",
             "outputs": [{"id": "cgns_mesh", "path": "results/mesh.cgns"}]},
            {"id": "cgns_to_oneflow", "runtime_directory": "cgns_to_oneflow",
             "outputs": [
                 {"id": "oneflow_grid", "path": "results/mesh.oneflow.grid"},
                 {"id": "bc_region_map", "path": "results/mesh_bcRegionMap.txt"},
             ]},
        ]
        run_root = Path("validation")
        artifacts = _downstream_lineage_artifacts(steps, run_root)
        self.assertEqual(
            artifacts,
            [
                {"role": "CGNS volume mesh", "format": "CGNS",
                 "path": run_root / "gmsh_to_cgns/results/mesh.cgns",
                 "parent": "derived_mesh"},
                {"role": "OneFLOW native grid", "format": "OneFLOW native grid",
                 "path": run_root / "cgns_to_oneflow/results/mesh.oneflow.grid",
                 "parent": "cgns_mesh"},
            ],
        )

    def test_existing_cylinder_mesh_is_a_3d_cfd_smoke_validation_entry(self):
        choices = dict(mesh_case_choices(self.root))
        self.assertNotIn("cylinder_existing_mesh", choices)
        groups = dict(mesh_case_groups(self.root))
        grouped_ids = {
            case_id for dimension_choices in groups.values()
            for case_id, _title in dimension_choices
        }
        self.assertNotIn("cylinder_existing_mesh", grouped_ids)

        steps = build_mesh_validation_cases(
            self.root, "cylinder_existing_mesh", "laminar_flat_plate"
        )
        self.assertEqual(
            [step["id"] for step in steps],
            ["stl_to_gmsh", "gmsh_to_cgns", "cgns_to_oneflow", "oneflow_cfd_solve"],
        )
        self.assertEqual(
            steps[0]["outputs"][0]["path"],
            "results/cylinder_internal_flow.msh",
        )
        self.assertEqual(steps[0]["validation"]["kind"], "gmsh_msh4")

    def test_cylinder_msh_requires_all_three_surface_patches_and_volume(self):
        entry = {
            "required_physical_groups": [
                {"name": "wall", "dimension": 2},
                {"name": "inflow", "dimension": 2},
                {"name": "outflow", "dimension": 2},
                {"name": "fluid_domain", "dimension": 3},
            ]
        }
        mesh_info = {
            "physical_groups": [
                {"name": "wall", "dimension": 2},
                {"name": "inflow", "dimension": 2},
                {"name": "outflow", "dimension": 2},
                {"name": "fluid_domain", "dimension": 3},
            ]
        }
        _validate_required_physical_groups(mesh_info, entry)

        mesh_info["physical_groups"].pop(1)
        with self.assertRaisesRegex(ValueError, "inflow"):
            _validate_required_physical_groups(mesh_info, entry)

        mesh_info["physical_groups"].append({"name": "inflow", "dimension": 3})
        with self.assertRaisesRegex(ValueError, "inflow"):
            _validate_required_physical_groups(mesh_info, entry)

    def test_pipe_bend_is_registered_as_a_generated_mesh_case(self):
        repository_root = Path(__file__).resolve().parents[2]
        case_id = "stl_to_gmsh_pipe_bend_90_degree"
        choices = dict(mesh_case_choices(repository_root))
        self.assertIn(case_id, choices)
        self.assertIn("90-Degree Pipe Bend", choices[case_id])
        catalog = json.loads(
            (repository_root / "grid/case_catalog.json").read_text(encoding="utf-8")
        )
        entry = next(item for item in catalog["cases"] if item["id"] == case_id)
        self.assertEqual(entry["execution"]["kind"], "python")
        self.assertEqual(
            entry["execution"]["script"],
            "grid/stl_to_gmsh/3d/pipe_bend/90_degree/automatic_tetrahedra/run_pipe_bend_case.py",
        )
        self.assertEqual(
            {(item["dimension"], item["name"]) for item in entry["required_physical_groups"]},
            {(2, "wall"), (2, "inflow"), (2, "outflow"), (3, "fluid_domain")},
        )
        categories = dict(mesh_case_group_categories(repository_root))
        self.assertTrue(any(
            item[0] == "STL to Gmsh" and case_id in dict(item[1])
            for item in categories["3D"]
        ))
        self.assertFalse(any(
            item[0] == "Existing Gmsh Mesh" and case_id in dict(item[1])
            for item in categories["3D"]
        ))
        steps = build_mesh_validation_cases(
            repository_root, case_id, "laminar_flat_plate",
            implementation_id="python_reference",
        )
        self.assertEqual(
            [step["id"] for step in steps],
            ["stl_to_gmsh", "gmsh_to_cgns", "cgns_to_oneflow", "oneflow_cfd_solve"],
        )
        self.assertEqual(steps[0]["outputs"][0]["path"], "results/pipe_bend_90_degree.msh")
        command = _mesh_case_command(
            repository_root, entry, Path("OneFLOW.exe"), Path("gmsh.exe"),
            Path("case-directory"),
            implementation_id="python_reference",
        )
        runner_path = Path(command[1])
        self.assertEqual(runner_path.name, "run_case.py")
        self.assertEqual(runner_path.parent.name, "python")
        self.assertEqual(command[2:4], ["--case-directory", "case-directory"])

    def test_pipe_bend_lifecycle_summary_distinguishes_current_and_future_stages(self):
        repository_root = Path(__file__).resolve().parents[2]
        summary = mesh_case_lifecycle_summary(
            repository_root, "stl_to_gmsh_pipe_bend_90_degree"
        )
        self.assertIsNotNone(summary)
        self.assertEqual(
            summary["verification_scope"],
            "geometry_regions_gmsh_volume_mesh_cgns_conversion_oneflow_ingestion_and_cfd_smoke",
        )
        stages = {stage["id"]: stage for stage in summary["stages"]}
        self.assertTrue(stages["geometry"]["in_current_scope"])
        self.assertTrue(stages["surface_regions"]["in_current_scope"])
        self.assertTrue(stages["volume_mesh"]["in_current_scope"])
        self.assertTrue(stages["msh_to_cgns"]["in_current_scope"])
        self.assertFalse(stages["mesh_quality"]["in_current_scope"])
        self.assertEqual(stages["mesh_quality"]["implementation_status"], "implemented")
        self.assertTrue(stages["oneflow_ingestion"]["in_current_scope"])
        self.assertTrue(stages["cfd_smoke"]["in_current_scope"])
        self.assertFalse(stages["cfd_validation"]["in_current_scope"])
        self.assertEqual(stages["geometry"]["implementation_status"], "implemented")
        self.assertEqual(stages["geometry"]["verification_status"], "not_run")
        self.assertEqual(stages["msh_to_cgns"]["implementation_status"], "implemented")
        self.assertEqual(stages["msh_to_cgns"]["verification_status"], "not_run")
        self.assertEqual(stages["oneflow_ingestion"]["implementation_status"], "implemented")
        self.assertEqual(stages["oneflow_ingestion"]["verification_status"], "not_run")
        self.assertEqual(stages["cfd_smoke"]["implementation_status"], "implemented")
        self.assertEqual(stages["cfd_smoke"]["verification_status"], "not_run")
        self.assertFalse(stages["cfd_validation"]["in_current_scope"])
        contract_path = (
            repository_root / "grid" / "stl_to_gmsh" / "3d" / "pipe_bend"
            / "90_degree" / "automatic_tetrahedra" / "case-lifecycle.json"
        )
        contract = json.loads(contract_path.read_text(encoding="utf-8"))
        contract_stages = {stage["id"]: stage for stage in contract["stages"]}
        self.assertEqual(
            contract_stages["oneflow_ingestion"]["depends_on"],
            ["msh_to_cgns"],
        )
        self.assertEqual(
            contract["quality_policy"]["role"], "diagnostic"
        )
        self.assertFalse(contract["quality_policy"]["blocking"])
        self.assertFalse(contract["quality_policy"]["affects_oneflow_ingestion"])
        self.assertFalse(contract["quality_policy"]["affects_cfd_smoke"])
        self.assertIn(
            {"id": "native_cpp_geometry", "kind": "cpp", "status": "implemented"},
            stages["geometry"]["implementations"],
        )
        self.assertIn(
            {"id": "native_cpp_region_export", "kind": "cpp", "status": "implemented"},
            stages["surface_regions"]["implementations"],
        )
        self.assertEqual(stages["cfd_validation"]["implementation_status"], "planned")

    def test_cases_without_lifecycle_contract_have_no_milestone_summary(self):
        repository_root = Path(__file__).resolve().parents[2]
        self.assertIsNone(
            mesh_case_lifecycle_summary(repository_root, "stl_to_gmsh_square")
        )
        legacy_steps = build_mesh_validation_cases(
            repository_root, "stl_to_gmsh_square", "laminar_flat_plate"
        )
        self.assertEqual(
            [step["id"] for step in legacy_steps],
            ["stl_to_gmsh", "gmsh_to_cgns", "cgns_to_oneflow", "oneflow_cfd_solve"],
        )
        self.assertTrue(
            mesh_case_requires_oneflow_executable(
                repository_root, "stl_to_gmsh_square"
            )
        )
        # The pipe-bend lifecycle now includes the shared native-grid
        # ingestion and bounded CFD smoke stages.
        self.assertTrue(
            mesh_case_requires_oneflow_executable(
                repository_root, "stl_to_gmsh_pipe_bend_90_degree",
                implementation_id="native_cpp_geometry",
            )
        )
        pipe_bend_steps = build_mesh_validation_cases(
            repository_root, "stl_to_gmsh_pipe_bend_90_degree",
            "laminar_flat_plate", implementation_id="native_cpp_geometry",
        )
        self.assertEqual(
            [step["id"] for step in pipe_bend_steps],
            ["stl_to_gmsh", "gmsh_to_cgns", "cgns_to_oneflow", "oneflow_cfd_solve"],
        )
        self.assertTrue(
            any(step["id"] == "cgns_to_oneflow" for step in pipe_bend_steps)
        )
        self.assertTrue(
            any(step["id"] == "oneflow_cfd_solve" for step in pipe_bend_steps)
        )

    def test_unknown_mesh_case_and_template_are_rejected(self):
        with self.assertRaisesRegex(ValueError, "Unknown mesh-generation Case"):
            build_mesh_validation_cases(self.root, "missing", "laminar_flat_plate")
        with self.assertRaisesRegex(ValueError, "Unknown CFD template"):
            build_mesh_validation_cases(self.root, "stl_to_gmsh_square", "missing")



    def test_existing_mesh_is_copied_to_an_isolated_stage(self):
        with tempfile.TemporaryDirectory() as temporary:
            root = Path(temporary)
            source = root / "project" / "mesh.msh"
            source.parent.mkdir()
            source.write_text("$MeshFormat\n4.1 0 8\n$EndMeshFormat\n", encoding="ascii")
            destination = root / "validation" / "run-1" / "producer" / "results" / "mesh.msh"
            _copy_existing_mesh(source, destination)
            self.assertEqual(destination.read_bytes(), source.read_bytes())
            self.assertTrue(source.is_file())
            self.assertNotEqual(source.resolve(), destination.resolve())

    def test_existing_mesh_copy_rejects_missing_or_non_msh_sources(self):
        with tempfile.TemporaryDirectory() as temporary:
            root = Path(temporary)
            with self.assertRaisesRegex(FileNotFoundError, "not found"):
                _copy_existing_mesh(root / "missing.msh", root / "stage" / "mesh.msh")
            invalid = root / "mesh.stl"
            invalid.write_text("solid mesh\nendsolid mesh\n", encoding="ascii")
            with self.assertRaisesRegex(ValueError, "extension"):
                _copy_existing_mesh(invalid, root / "stage" / "mesh.msh")

    def test_project_validation_workspace_flattens_legacy_run_directory(self):
        with tempfile.TemporaryDirectory() as temporary:
            workspace = Path(temporary) / "pipe_bend_90_degree" / "validation"
            legacy = workspace / "run-20261125T153212Z-a3ce16f7"
            (legacy / "gmsh_to_cgns" / "results").mkdir(parents=True)
            (legacy / "mesh-validation-report.json").write_text(
                '{"status":"SUCCEEDED"}', encoding="utf-8"
            )
            (legacy / "gmsh_to_cgns" / "results" / "mesh.cgns").write_text(
                "cgns", encoding="ascii"
            )
            prepared = prepare_mesh_validation_run_workspace(
                workspace, preserve_history=False, run_id="next-run"
            )
            self.assertTrue(prepared.samefile(workspace))
            self.assertTrue((workspace / "mesh-validation-report.json").is_file())
            self.assertTrue(
                (workspace / "gmsh_to_cgns" / "results" / "mesh.cgns").is_file()
            )
            self.assertFalse(legacy.exists())
            self.assertFalse(any(
                child.is_dir() and child.name.startswith("run-")
                for child in workspace.iterdir()
            ))

    def test_gui_validation_run_uses_stable_case_directory_without_run_subfolder(self):
        with tempfile.TemporaryDirectory() as temporary:
            workspace = Path(temporary) / "stl_to_gmsh" / "3d" / "pipe_bend" / "90_degree" / "automatic_tetrahedra"
            prepared = prepare_mesh_validation_run_workspace(
                workspace, preserve_history=True, run_id="20261125T191006Z-ac08120a"
            )
            self.assertTrue(prepared.samefile(workspace))
            self.assertTrue(workspace.is_dir())
            self.assertFalse(any(
                child.is_dir() and child.name.startswith("run-")
                for child in workspace.iterdir()
            ))
            (workspace / "mesh-validation-report.json").write_text(
                '{"status":"SUCCEEDED"}', encoding="utf-8"
            )
            prepared_again = prepare_mesh_validation_run_workspace(
                workspace, preserve_history=True, run_id="next-run"
            )
            self.assertTrue(prepared_again.samefile(workspace))
            self.assertFalse((workspace / "mesh-validation-report.json").exists())

    def test_square_duct_case_uses_one_registered_route_workspace(self):
        repository_root = Path(__file__).resolve().parents[2]
        paths = type(
            "Paths", (),
            {"mesh_validation": self.root / ".oneflow" / "mesh-validation"},
        )()
        with mock.patch(
            "tools.oneflow_gui.mesh_validation.UserDataPaths.discover",
            return_value=paths,
        ):
            generated = mesh_validation_workspace(
                repository_root, "stl_to_gmsh_pipe_tee_square_duct"
            )
            with self.assertRaisesRegex(ValueError, "Unknown mesh-generation Case"):
                mesh_validation_workspace(
                    repository_root, "stl_to_gmsh_pipe_tee_square_duct_smoke"
                )
        self.assertEqual(generated.parts[-4:], (
            "square_duct", "manual_stl", "automatic_tetrahedra",
            "main_left_branch_inlets",
        ))
        self.assertIn("pipe_tee", generated.parts)

    def test_s_bend_uses_geometry_route_algorithm_and_operating_mode_workspace(self):
        repository_root = Path(__file__).resolve().parents[2]
        paths = type(
            "Paths", (),
            {"mesh_validation": self.root / ".oneflow" / "mesh-validation"},
        )()
        with mock.patch(
            "tools.oneflow_gui.mesh_validation.UserDataPaths.discover",
            return_value=paths,
        ):
            workspace = mesh_validation_workspace(
                repository_root, "stl_to_gmsh_pipe_bend_s_bend"
            )
            explicit_mode = mesh_validation_workspace(
                repository_root, "stl_to_gmsh_pipe_bend_s_bend", "inlet_outlet"
            )
        expected = (
            self.root / ".oneflow" / "mesh-validation" / "pipe_bend"
            / "s_bend" / "generated_stl" / "automatic_tetrahedra" / "inlet_outlet"
        )
        self.assertEqual(workspace, expected)
        self.assertEqual(explicit_mode, expected)
        self.assertNotIn("stl_to_gmsh", workspace.parts)
        self.assertNotIn("automatic_tetrahedra", workspace.parts[:-2])

    def test_planar_cut_routes_share_a_consistent_workspace_taxonomy(self):
        from tools.oneflow_gui.mesh_validation import _catalog, _mesh_geometry_contract

        repository_root = Path(__file__).resolve().parents[2]
        paths = type(
            "Paths", (),
            {"mesh_validation": self.root / ".oneflow" / "mesh-validation"},
        )()
        with mock.patch(
            "tools.oneflow_gui.mesh_validation.UserDataPaths.discover",
            return_value=paths,
        ):
            rectangular_cut = mesh_validation_workspace(
                repository_root, "stl_to_gmsh_rectangular_duct_generic_planar_cut"
            )
            rectangular_manual = mesh_validation_workspace(
                repository_root, "stl_to_gmsh_rectangular_duct_manual_stl"
            )
            diffuser_cut = mesh_validation_workspace(
                repository_root, "stl_to_gmsh_variable_section_diffuser_generic_planar_cut"
            )

        expected_root = self.root / ".oneflow" / "mesh-validation"
        self.assertEqual(
            rectangular_cut,
            expected_root / "straight_duct" / "rectangular_duct"
            / "generic_planar_cut" / "automatic_tetrahedra" / "inlet_outlet",
        )
        self.assertEqual(
            diffuser_cut,
            expected_root / "variable_section_duct" / "straight_circular_diffuser"
            / "generic_planar_cut" / "automatic_tetrahedra" / "inlet_outlet",
        )
        self.assertEqual(
            rectangular_manual,
            expected_root / "straight_duct" / "rectangular_duct"
            / "manual_stl" / "automatic_tetrahedra" / "inlet_outlet",
        )
        self.assertNotEqual(rectangular_cut, rectangular_manual)

        catalog = _catalog(repository_root)
        rectangular_entry = next(
            item for item in catalog["cases"]
            if item["id"] == "stl_to_gmsh_rectangular_duct_generic_planar_cut"
        )
        diffuser_entry = next(
            item for item in catalog["cases"]
            if item["id"] == "stl_to_gmsh_variable_section_diffuser_generic_planar_cut"
        )
        self.assertEqual(
            _mesh_geometry_contract(rectangular_entry)["geometry_source"],
            "generic_planar_cut",
        )
        self.assertEqual(
            _mesh_geometry_contract(diffuser_entry)["geometry_source"],
            "generic_planar_cut",
        )
        self.assertNotIn("surface_operation", _mesh_geometry_contract(rectangular_entry))
        self.assertIn("independent Manual STL", rectangular_entry["geometry_provenance"]["notes"])

    def test_geometry_contract_accepts_new_variants_and_sources_without_allowlists(self):
        from tools.oneflow_gui.mesh_validation import _mesh_geometry_contract

        entry = {
            "id": "stl_to_gmsh_curved_duct_cad_import",
            "benchmark_family": "duct_network",
            "geometry_variant": "curved_branch",
            "geometry_source": "cad_import",
            "volume_mesh_method": "hybrid_prism_tetrahedra",
            "port_identities": ["inlet_a", "outlet_b"],
        }
        self.assertEqual(
            _mesh_geometry_contract(entry),
            {
                "benchmark_family": "duct_network",
                "geometry_variant": "curved_branch",
                "geometry_source": "cad_import",
                "volume_mesh_method": "hybrid_prism_tetrahedra",
                "port_identities": ["inlet_a", "outlet_b"],
            },
        )

        entry["port_identities"] = ["inlet_a", "inlet_a"]
        with self.assertRaisesRegex(ValueError, "port identity"):
            _mesh_geometry_contract(entry)

    def test_pipe_tee_geometry_sources_are_explicit_and_workspace_scoped(self):
        from tools.oneflow_gui.mesh_validation import _catalog, _mesh_geometry_contract

        repository_root = Path(__file__).resolve().parents[2]
        catalog = _catalog(repository_root)
        entries = {
            item["id"]: item
            for item in [*catalog["cases"], *catalog.get("mesh_validation_inputs", [])]
        }
        geometry_entries = [
            entry for entry in entries.values()
            if _mesh_geometry_contract(entry).get("benchmark_family") == "pipe_tee"
        ]
        self.assertTrue(
            geometry_entries,
            "The catalog must register T-junction geometry routes.",
        )
        paths = type(
            "Paths", (),
            {"mesh_validation": self.root / ".oneflow" / "mesh-validation"},
        )()
        workspaces = []
        with mock.patch(
            "tools.oneflow_gui.mesh_validation.UserDataPaths.discover",
            return_value=paths,
        ):
            for entry in geometry_entries:
                contract = _mesh_geometry_contract(entry)
                self.assertEqual(contract["geometry_variant"], entry["geometry_variant"])
                self.assertEqual(contract["geometry_source"], entry["geometry_source"])
                self.assertEqual(contract["volume_mesh_method"], entry["volume_mesh_method"])
                self.assertEqual(contract["port_identities"], entry["port_identities"])
                workspaces.append(mesh_validation_workspace(repository_root, entry["id"]))
        self.assertEqual(len(workspaces), len(set(workspaces)))

        # Every registered route must execute the runner declared by its catalog
        # entry. New geometry sources therefore need no test-side script whitelist.
        for entry in geometry_entries:
            implementations = entry["execution"].get("implementations", [])
            selected_id = implementations[0]["id"] if implementations else None
            command = _mesh_case_command(
                repository_root, entry, Path("OneFLOW"), Path("gmsh"),
                Path("mesh-run"), "branch_inlet",
                implementation_id=selected_id,
            )
            expected_script = (
                implementations[0]["script"]
                if implementations else entry["execution"]["script"]
            )
            self.assertEqual(
                Path(command[1]).resolve(),
                (repository_root / expected_script).resolve(),
            )
            self.assertEqual(
                command[command.index("--operating-mode") + 1],
                "branch_inlet",
            )

    def test_workspace_uses_mesh_case_relative_directory(self):
        paths = type(
            "Paths", (),
            {"mesh_validation": self.root / ".oneflow" / "mesh-validation"},
        )()
        with mock.patch(
            "tools.oneflow_gui.mesh_validation.UserDataPaths.discover",
            return_value=paths,
        ):
            workspace = mesh_validation_workspace(self.root, "stl_to_gmsh_square")
        self.assertEqual(
            workspace,
            self.root / ".oneflow" / "mesh-validation" / "stl_to_gmsh" / "2d" / "square" / "single_quad" / "cpp",
        )


    def test_existing_mesh_validation_uses_project_validation_directory_without_run_stamp(self):
        with tempfile.TemporaryDirectory() as temporary:
            project = Path(temporary) / "mesh-generation" / "sphere"
            project.mkdir(parents=True)
            workspace = project_mesh_validation_workspace(project)
            self.assertEqual(workspace, (project / "validation").resolve())
            self.assertEqual(workspace.name, "validation")
            self.assertNotIn("T", workspace.name)

    def test_workspace_rejects_cases_outside_grid(self):
        catalog = json.loads(
            (self.root / "grid/case_catalog.json").read_text(encoding="utf-8")
        )
        catalog["cases"][0]["directory"] = "../outside"
        (self.root / "grid/case_catalog.json").write_text(
            json.dumps(catalog), encoding="utf-8"
        )
        with self.assertRaisesRegex(ValueError, "below grid"):
            mesh_validation_workspace(self.root, "stl_to_gmsh_square")

    def test_reset_clears_only_the_selected_case_directory(self):
        with tempfile.TemporaryDirectory() as temporary:
            root = Path(temporary)
            selected = root / "mesh-validation/stl_to_gmsh/2d/square"
            sibling = root / "mesh-validation/stl_to_gmsh/2d/square_2x2"
            selected.mkdir(parents=True)
            sibling.mkdir(parents=True)
            (selected / "stale.txt").write_text("old", encoding="utf-8")
            (sibling / "keep.txt").write_text("keep", encoding="utf-8")
            reset_mesh_validation_workspace(selected)
            self.assertFalse((selected / "stale.txt").exists())
            self.assertTrue((sibling / "keep.txt").is_file())


    def test_explicit_stage_root_uses_direct_output_and_resets_stale_artifacts(self):
        with tempfile.TemporaryDirectory() as temporary:
            stage_root = Path(temporary) / "oneflow-generic-curved-shell-validation"
            stage_root.mkdir()
            (stage_root / "stale-report.json").write_text("stale", encoding="utf-8")
            (stage_root / "old-stage").mkdir()
            run_root = prepare_mesh_validation_run_workspace(
                stage_root, preserve_history=False, run_id="ci-run"
            )
            self.assertEqual(run_root, stage_root.resolve())
            self.assertFalse((run_root / "stale-report.json").exists())
            self.assertFalse((run_root / "old-stage").exists())
            (run_root / "mesh-validation-report.json").write_text(
                "{}", encoding="utf-8"
            )
            (run_root / "gmsh_to_cgns").mkdir()
            (run_root / "cgns_to_oneflow").mkdir()
            self.assertTrue((stage_root / "mesh-validation-report.json").is_file())
            self.assertTrue((stage_root / "gmsh_to_cgns").is_dir())
            self.assertTrue((stage_root / "cgns_to_oneflow").is_dir())

    def test_each_run_gets_an_isolated_directory_and_preserves_history(self):
        with tempfile.TemporaryDirectory() as temporary:
            base = Path(temporary) / "project" / "validation"
            old_run = base / "run-20261115T173711-ae8d11f2"
            old_run.mkdir(parents=True)
            (old_run / "mesh-validation-report.json").write_text(
                json.dumps({"status": "success", "mesh_case_id": "old_case"}), encoding="utf-8"
            )
            first = create_mesh_validation_run_workspace(base, "first123")
            second = create_mesh_validation_run_workspace(base, "second123")
            self.assertNotEqual(first, second)
            self.assertEqual(first.parent, base.resolve())
            self.assertTrue((old_run / "mesh-validation-report.json").is_file())

    def test_run_history_lists_reports_and_interrupted_runs(self):
        with tempfile.TemporaryDirectory() as temporary:
            base = Path(temporary) / "validation"
            complete, interrupted = base / "run-complete", base / "run-interrupted"
            complete.mkdir(parents=True)
            interrupted.mkdir()
            (complete / "mesh-validation-report.json").write_text(
                json.dumps({"status": "success", "mesh_case_id": "sphere_case",
                            "started_at": "2026-11-24T10:00:00Z"}), encoding="utf-8"
            )
            (interrupted / "mesh-validation-run.json").write_text(
                json.dumps({"schema": "oneflow.mesh-validation-run", "version": 1,
                            "mesh_case_id": "cylinder_case",
                            "started_at_utc": "2026-11-24T11:00:00Z"}), encoding="utf-8"
            )
            nested = base / "stl_to_gmsh" / "3d" / "sphere" / "run-nested"
            nested.mkdir(parents=True)
            (nested / "mesh-validation-run.json").write_text(
                json.dumps({"schema": "oneflow.mesh-validation-run", "version": 1,
                            "mesh_case_id": "nested_sphere",
                            "started_at_utc": "2026-11-24T12:00:00Z"}), encoding="utf-8"
            )
            records = list_mesh_validation_runs(base)
            self.assertEqual([item["mesh_case_id"] for item in records],
                             ["nested_sphere", "cylinder_case", "sphere_case"])
            self.assertEqual(records[0]["status"], "RECOVERABLE")
            self.assertEqual(records[1]["status"], "RECOVERABLE")
            self.assertEqual(records[2]["status"], "SUCCESS")



class SBendMeshValidationRegistrationTest(unittest.TestCase):
    def test_s_bend_is_selectable_and_builds_the_full_mesh_to_cfd_chain(self):
        root = Path(__file__).resolve().parents[2]
        case_id = "stl_to_gmsh_pipe_bend_s_bend"
        choices = dict(mesh_case_choices(root))
        self.assertIn(case_id, choices)
        self.assertEqual(
            choices[case_id],
            "S-bend Pipe Generated STL with Automatic TETRA_4 Volume Mesh",
        )
        grouped = {
            selected_id
            for dimension, cases in mesh_case_groups(root)
            if dimension == "3D"
            for selected_id, _title in cases
        }
        self.assertIn(case_id, grouped)
        steps = build_mesh_validation_cases(
            root, case_id, "laminar_flat_plate",
            implementation_id="python_reference",
        )
        self.assertEqual(
            [step["id"] for step in steps],
            ["stl_to_gmsh", "gmsh_to_cgns", "cgns_to_oneflow", "oneflow_cfd_solve"],
        )
        self.assertTrue(
            mesh_case_requires_oneflow_executable(
                root, case_id, implementation_id="python_reference"
            )
        )


class VariableSectionDiffuserMeshValidationRegistrationTest(unittest.TestCase):
    def test_circular_diffuser_manual_stl_gui_has_one_entry_per_language(self):
        from tools.oneflow_gui.mesh_validation_dialog import MeshValidationDialog

        root = Path(__file__).resolve().parents[2]
        case_id = "stl_to_gmsh_variable_section_diffuser_manual_stl"
        dialog = MeshValidationDialog(root)
        try:
            items = dialog._case_items[case_id]
            self.assertEqual(
                [item.parent().text(0) for item in items],
                ["Python", "Hybrid", "C++"],
            )
            ids = [item.data(0, Qt.ItemDataRole.UserRole + 1) for item in items]
            self.assertEqual(ids, ["python_reference", "hybrid", "native_cpp_geometry"])
            self.assertTrue(all(not item.isDisabled() for item in items))
        finally:
            dialog.close()
            dialog.deleteLater()

    def test_all_diffuser_routes_are_selectable_and_build_the_full_mesh_to_cfd_chain(self):
        root = Path(__file__).resolve().parents[2]
        routes = (
            "occ_native",
            "occ_to_stl",
            "manual_stl",
            "generic_planar_cut",
        )
        choices = dict(mesh_case_choices(root))
        grouped = {
            selected_id
            for dimension, cases in mesh_case_groups(root)
            if dimension == "3D"
            for selected_id, _title in cases
        }
        expected_groups = [
            {"name": "wall", "dimension": 2},
            {"name": "inflow", "dimension": 2},
            {"name": "outflow", "dimension": 2},
            {"name": "fluid_domain", "dimension": 3},
        ]
        for route in routes:
            with self.subTest(route=route):
                case_id = f"stl_to_gmsh_variable_section_diffuser_{route}"
                self.assertIn(case_id, choices)
                self.assertIn(case_id, grouped)
                self.assertTrue(choices[case_id].strip())
                steps = build_mesh_validation_cases(
                    root, case_id, "laminar_flat_plate",
                    implementation_id="python_reference",
                )
                self.assertEqual(
                    [step["id"] for step in steps],
                    ["stl_to_gmsh", "gmsh_to_cgns", "cgns_to_oneflow", "oneflow_cfd_solve"],
                )
                cpp_steps = build_mesh_validation_cases(
                    root, case_id, "laminar_flat_plate",
                    implementation_id="native_cpp_geometry",
                )
                self.assertEqual(
                    [step["id"] for step in cpp_steps],
                    ["stl_to_gmsh", "gmsh_to_cgns", "cgns_to_oneflow", "oneflow_cfd_solve"],
                )
                self.assertTrue(mesh_case_requires_oneflow_executable(root, case_id))
                from tools.oneflow_gui.mesh_validation import _catalog
                catalog = _catalog(root)
                entry = next(item for item in catalog["cases"] if item["id"] == case_id)
                self.assertEqual(entry["required_physical_groups"], expected_groups)
                self.assertEqual(entry["mesh_validation"], "cfd_smoke")
                implementations = {item["id"]: item for item in entry["execution"]["implementations"]}
                self.assertEqual(
                    set(implementations),
                    {"python_reference", "hybrid", "native_cpp_geometry"},
                )
                self.assertEqual(implementations["hybrid"]["kind"], "hybrid")
                self.assertEqual(entry["required_implementation_kinds"], ["python", "cpp"])
                migration = implementations["native_cpp_geometry"]
                visible_options = mesh_case_implementation_options(root, case_id)
                if route == "manual_stl":
                    self.assertEqual(migration["kind"], "cpp")
                    self.assertEqual(set(migration["work_languages"]), {"cpp"})
                else:
                    self.assertEqual(migration["kind"], "cpp")
                    self.assertEqual(migration["target_kind"], "cpp")
                    self.assertEqual(migration["migration"]["status"], "in_progress")
                    self.assertEqual(set(migration["work_languages"]), {"cpp", "python"})
                self.assertEqual(
                    [option[0] for option in visible_options],
                    ["python_reference", "hybrid", "native_cpp_geometry"],
                )
                cpp_runner = root / migration["script"]
                self.assertTrue(cpp_runner.is_file(), f"Missing C++ route adapter: {cpp_runner}")
                cpp_steps = build_mesh_validation_cases(
                    root, case_id, "laminar_flat_plate",
                    implementation_id="native_cpp_geometry",
                )
                self.assertEqual(
                    [step["id"] for step in cpp_steps],
                    ["stl_to_gmsh", "gmsh_to_cgns", "cgns_to_oneflow", "oneflow_cfd_solve"],
                )



class RectangularStraightDiffuserMeshValidationRegistrationTest(unittest.TestCase):
    def test_four_rectangular_straight_diffuser_routes_are_registered_for_mesh_to_cfd(self):
        root = Path(__file__).resolve().parents[2]
        routes = ("occ_native", "occ_to_stl", "manual_stl", "generic_planar_cut")
        choices = dict(mesh_case_choices(root))
        grouped = {
            selected_id
            for dimension, entries in mesh_case_groups(root)
            if dimension == "3D"
            for selected_id, _title in entries
        }
        expected_groups = [
            {"name": "wall", "dimension": 2},
            {"name": "inflow", "dimension": 2},
            {"name": "outflow", "dimension": 2},
            {"name": "fluid_domain", "dimension": 3},
        ]
        workspaces = []
        from tools.oneflow_gui.mesh_validation import _catalog
        catalog = _catalog(root)
        for route in routes:
            case_id = f"stl_to_gmsh_rectangular_straight_diffuser_{route}"
            with self.subTest(route=route):
                self.assertIn(case_id, choices)
                self.assertIn(case_id, grouped)
                entry = next(item for item in catalog["cases"] if item["id"] == case_id)
                self.assertEqual(entry["benchmark_family"], "variable_section_duct")
                self.assertEqual(entry["geometry_variant"], "straight_rectangular_diffuser")
                self.assertEqual(entry["geometry_source"], route)
                self.assertEqual(entry["required_physical_groups"], expected_groups)
                self.assertEqual(entry["mesh_validation"], "cfd_smoke")
                expected = json.loads((root / entry["directory"] / "expected.json").read_text())
                self.assertEqual(expected["artifact"]["mesh_file"], "rectangular_straight_diffuser.msh")
                steps = build_mesh_validation_cases(
                    root, case_id, "laminar_flat_plate",
                    implementation_id="python_reference",
                )
                self.assertEqual(
                    [step["id"] for step in steps],
                    ["stl_to_gmsh", "gmsh_to_cgns", "cgns_to_oneflow", "oneflow_cfd_solve"],
                )
                command = _mesh_case_command(
                    root, entry, Path("OneFLOW"), Path("gmsh"), Path("case-run"),
                    implementation_id="python_reference",
                )
                self.assertEqual(Path(command[1]).resolve(), (root / entry["execution"]["script"]).resolve())
                self.assertIn("--case-directory", command)
                self.assertIn("--gmsh", command)

                cpp = next(
                    item for item in entry["execution"]["implementations"]
                    if item["id"] == "native_cpp_geometry"
                )
                self.assertEqual(cpp["implementation_status"], "Implemented")
                self.assertEqual(cpp["verification_status"], "Not Verified")
                self.assertTrue((root / cpp["script"]).is_file())
                cpp_steps = build_mesh_validation_cases(
                    root, case_id, "laminar_flat_plate",
                    implementation_id="native_cpp_geometry",
                )
                self.assertEqual(
                    [step["id"] for step in cpp_steps],
                    ["stl_to_gmsh", "gmsh_to_cgns", "cgns_to_oneflow", "oneflow_cfd_solve"],
                )
                cpp_command = _mesh_case_command(
                    root, entry, Path("OneFLOW"), Path("gmsh"), Path("case-run"),
                    implementation_id="native_cpp_geometry",
                )
                self.assertEqual(
                    Path(cpp_command[1]).resolve(),
                    (root / cpp["script"]).resolve(),
                )
                self.assertIn("--implementation-id", cpp_command)

                workspace = mesh_validation_workspace(
                    root, case_id, implementation_id="native_cpp_geometry"
                )
                self.assertEqual(
                    workspace.parts[-6:],
                    (
                        "variable_section_duct", "straight_rectangular_diffuser",
                        route, "automatic_tetrahedra", "inlet_outlet", "cpp",
                    ),
                )
                workspaces.append(workspace)
        self.assertEqual(len(workspaces), len(set(workspaces)))


class RectangularCBendMeshValidationRegistrationTest(unittest.TestCase):
    def test_four_rectangular_c_bend_routes_are_registered_for_mesh_to_cfd(self):
        root = Path(__file__).resolve().parents[2]
        routes = ("occ_native", "occ_to_stl", "manual_stl", "generic_planar_cut")
        choices = dict(mesh_case_choices(root))
        workspaces = []
        expected_groups = [
            {"name": "wall", "dimension": 2},
            {"name": "inflow", "dimension": 2},
            {"name": "outflow", "dimension": 2},
            {"name": "fluid_domain", "dimension": 3},
        ]
        from tools.oneflow_gui.mesh_validation import _catalog
        catalog = _catalog(root)
        for route in routes:
            case_id = f"stl_to_gmsh_rectangular_c_bend_diffuser_{route}"
            with self.subTest(route=route):
                self.assertIn(case_id, choices)
                entry = next(item for item in catalog["cases"] if item["id"] == case_id)
                self.assertEqual(entry["benchmark_family"], "variable_section_duct")
                self.assertEqual(entry["geometry_variant"], "rectangular_c_bend_diffuser")
                self.assertEqual(entry["geometry_source"], route)
                self.assertEqual(entry["required_physical_groups"], expected_groups)
                self.assertEqual(entry["mesh_validation"], "cfd_smoke")
                expected_path = root / entry["directory"] / "expected.json"
                expected = json.loads(expected_path.read_text(encoding="utf-8"))
                self.assertEqual(expected["artifact"]["mesh_file"], "rectangular_c_bend_diffuser.msh")

                declared = entry["execution"].get("implementations", [])
                implementation_ids = [item["id"] for item in declared] if declared else [None]
                for implementation_id in implementation_ids:
                    steps = build_mesh_validation_cases(
                        root, case_id, "laminar_flat_plate",
                        implementation_id=implementation_id,
                    )
                    self.assertEqual(
                        [step["id"] for step in steps],
                        ["stl_to_gmsh", "gmsh_to_cgns", "cgns_to_oneflow", "oneflow_cfd_solve"],
                    )
                    if implementation_id in {"native_cpp_geometry", "hybrid"}:
                        with mock.patch(
                            "tools.oneflow_gui.mesh_validation.discover_geometry_executable",
                            return_value=Path("OneFLOW_Geometry_CLI"),
                        ):
                            command = _mesh_case_command(
                                root, entry, Path("OneFLOW"), Path("gmsh"), Path("case-run"),
                                implementation_id=implementation_id,
                            )
                    else:
                        command = _mesh_case_command(
                            root, entry, Path("OneFLOW"), Path("gmsh"), Path("case-run"),
                            implementation_id=implementation_id,
                        )
                    if implementation_id in {"native_cpp_geometry", "hybrid"}:
                        implementation = next(
                            item for item in declared if item["id"] == implementation_id
                        )
                        self.assertEqual(
                            Path(command[1]).resolve(),
                            (root / implementation["script"]).resolve(),
                        )
                        self.assertIn("--geometry-executable", command)
                    else:
                        script_path = (root / entry["execution"]["script"]).resolve()
                        self.assertEqual(Path(command[1]).resolve(), script_path)
                    self.assertIn("--case-directory", command)
                    self.assertIn("--gmsh", command)
                    workspaces.append(mesh_validation_workspace(
                        root, case_id, implementation_id=implementation_id
                    ))
        self.assertEqual(len(workspaces), len(set(workspaces)))




class RectangularDiffuserGeometryKernelTest(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        import importlib.util
        root = Path(__file__).resolve().parents[2]
        module_path = (
            root / "grid/stl_to_gmsh/3d/variable_section_duct/"
            "rectangular_straight_diffuser/geometry/python/rectangular_diffuser.py"
        )
        spec = importlib.util.spec_from_file_location(
            "oneflow_rectangular_diffuser_geometry_test", module_path
        )
        if spec is None or spec.loader is None:
            raise RuntimeError("Cannot load rectangular diffuser geometry module")
        cls.module = importlib.util.module_from_spec(spec)
        spec.loader.exec_module(cls.module)
        cls.config_dir = module_path.parents[1] / "configs"

    def load(self, name="generic.json"):
        return self.module.load_config(self.config_dir / name)

    def test_generic_and_literature_configs_share_station_contract(self):
        generic = self.load()
        literature = self.load("cherry_2008_diffuser_1.json")
        self.assertEqual(generic["geometry"]["kind"], literature["geometry"]["kind"])
        self.assertEqual(len(self.module.sample_stations(generic)), 41)
        self.assertEqual(len(self.module.sample_stations(literature)), 41)
        self.assertEqual(literature["provenance"]["kind"], "literature_geometry")

    def test_configurable_geometry_and_occ_geo_use_the_same_profile(self):
        config = self.load()
        first, last = config["geometry"]["stations"][0], config["geometry"]["stations"][-1]
        self.assertAlmostEqual(first["y_max"] - first["y_min"], 0.04)
        self.assertAlmostEqual(first["z_max"] - first["z_min"], 0.02)
        self.assertAlmostEqual(last["y_max"] - last["y_min"], 0.08)
        self.assertAlmostEqual(last["z_max"] - last["z_min"], 0.04)
        self.assertGreater(self.module.analytic_volume(config), 0.0)
        geo = self.module.build_occ_geo(config, 0.005)
        self.assertIn("ThruSections(1)", geo)
        for group in ('Physical Surface("wall"', 'Physical Surface("inflow"',
                      'Physical Surface("outflow"', 'Physical Volume("fluid_domain"'):
            self.assertIn(group, geo)

    def test_generated_surface_is_watertight_and_has_named_regions(self):
        import tempfile
        config_path = self.config_dir / "generic.json"
        with tempfile.TemporaryDirectory() as temporary:
            output = Path(temporary) / "generic" / "rectangular_diffuser.stl"
            report = self.module.generate_stl(config_path, output)
            self.assertTrue(output.is_file())
            self.assertTrue(Path(report["manifest"]).is_file())
            self.assertTrue(Path(report["region_manifest"]).is_file())
            self.assertTrue(report["surface"]["watertight"])
            self.assertEqual(set(report["region_triangle_counts"]), {"wall", "inflow", "outflow"})
            self.assertTrue(all(count > 0 for count in report["region_triangle_counts"].values()))

    def test_invalid_station_order_and_collapsed_section_are_rejected(self):
        import copy
        config = copy.deepcopy(self.load())
        config["geometry"]["stations"][1]["x"] = config["geometry"]["stations"][0]["x"]
        with self.assertRaisesRegex(ValueError, "strictly increasing"):
            self.module.validate_config(config)
        config = copy.deepcopy(self.load())
        config["geometry"]["stations"][0]["y_max"] = config["geometry"]["stations"][0]["y_min"]
        with self.assertRaisesRegex(ValueError, "positive width and height"):
            self.module.validate_config(config)




class CircularDuctWorkspaceLayoutTest(unittest.TestCase):
    def test_all_four_circular_duct_python_routes_have_python_workspace_component(self):
        root = Path(__file__).resolve().parents[2]
        user_paths = SimpleNamespace(
            mesh_validation=Path(tempfile.gettempdir()) / "oneflow-circular-duct-workspace-test"
        )
        expected = {
            "stl_to_gmsh_pipe_tee_circular_duct_manual_stl": "manual_stl",
            "stl_to_gmsh_pipe_tee_circular_duct_occ_to_stl": "occ_to_stl",
            "stl_to_gmsh_pipe_tee_circular_duct_occ_native": "occ_native",
            "stl_to_gmsh_pipe_tee_circular_duct_generic_planar_cut": "generic_planar_cut",
        }
        with mock.patch(
            "tools.oneflow_gui.mesh_validation.UserDataPaths.discover",
            return_value=user_paths,
        ):
            for case_id, source in expected.items():
                implementation_id = "python_reference"
                workspace = mesh_validation_workspace(
                    root, case_id, "main_left_branch_inlets", implementation_id
                )
                self.assertEqual(
                    workspace.parts[-4:],
                    (source, "automatic_tetrahedra", "main_left_branch_inlets", "python"),
                    msg=f"Unexpected Python workspace for {case_id}: {workspace}",
                )

    def test_circular_duct_occ_native_cpp_workspace_remains_separate(self):
        root = Path(__file__).resolve().parents[2]
        user_paths = SimpleNamespace(
            mesh_validation=Path(tempfile.gettempdir()) / "oneflow-circular-duct-workspace-test"
        )
        with mock.patch(
            "tools.oneflow_gui.mesh_validation.UserDataPaths.discover",
            return_value=user_paths,
        ):
            workspace = mesh_validation_workspace(
                root, "stl_to_gmsh_pipe_tee_circular_duct_occ_native",
                "main_left_branch_inlets", "native_cpp_geometry",
            )
        self.assertEqual(
            workspace.parts[-4:],
            ("occ_native", "automatic_tetrahedra", "main_left_branch_inlets", "cpp"),
        )
class OECDNEACircularDuctImplementationLayoutTest(unittest.TestCase):
    ROUTES = {
        "stl_to_gmsh_pipe_tee_oecd_nea_vattenfall": (
            "occ_native", "oecd-nea-vattenfall-occ-native-case", 0.05,
        ),
        "stl_to_gmsh_pipe_tee_oecd_nea_vattenfall_occ_to_stl": (
            "occ_to_stl", "oecd-nea-vattenfall-occ-to-stl-case", 0.03,
        ),
        "stl_to_gmsh_pipe_tee_oecd_nea_vattenfall_manual_stl": (
            "manual_stl", "oecd-nea-vattenfall-manual-stl-alias-case", 0.03,
        ),
        "stl_to_gmsh_pipe_tee_oecd_nea_vattenfall_generic_planar_cut": (
            "generic_planar_cut", "oecd-nea-vattenfall-generic-planar-cut-case", 0.03,
        ),
    }

    def test_four_routes_keep_python_hybrid_and_cpp_choices_distinct(self):
        from tools.oneflow_gui.mesh_validation import _catalog
        root = Path(__file__).resolve().parents[2]
        catalog = _catalog(root)
        user_paths = SimpleNamespace(
            mesh_validation=Path(tempfile.gettempdir()) / "oneflow-oecd-implementation-layout-test"
        )
        with mock.patch("tools.oneflow_gui.mesh_validation.UserDataPaths.discover", return_value=user_paths):
            for case_id, (_route, command_name, _mesh_size) in self.ROUTES.items():
                entry = next(item for item in catalog["cases"] if item["id"] == case_id)
                python, hybrid, cpp = entry["execution"]["implementations"]
                self.assertEqual([item["label"] for item in (python, hybrid, cpp)], ["Python", "Hybrid", "C++"])

                for implementation, component in ((python, "python"), (hybrid, "hybrid")):
                    script = root / implementation["script"]
                    self.assertTrue(script.is_file(), script)
                    self.assertTrue((script.parent / "expected.json").is_file())
                    if component == "hybrid":
                        self.assertTrue((script.parent / "benchmark.json").is_file())
                    workspace = mesh_validation_workspace(
                        root, case_id, "main_left_branch_inlets", implementation["id"]
                    )
                    self.assertEqual(workspace.name, component)
                    self.assertEqual(workspace.parent.name, "main_left_branch_inlets")

                self.assertEqual(cpp["kind"], "cpp")
                self.assertEqual(cpp["workspace_component"], "cpp")
                self.assertEqual(cpp["runner"], "native_cli")
                self.assertEqual(cpp["command"], command_name)
                self.assertNotIn("script", cpp)
                cpp_directory = root / entry["directory"] / "cpp"
                self.assertTrue(cpp_directory.is_dir())
                self.assertTrue((cpp_directory / "expected.json").is_file())
                self.assertTrue((cpp_directory / "benchmark.json").is_file())
                workspace = mesh_validation_workspace(
                    root, case_id, "main_left_branch_inlets", cpp["id"]
                )
                self.assertEqual(workspace.name, "cpp")
                self.assertEqual(workspace.parent.name, "main_left_branch_inlets")

                hybrid_runner = root / entry["directory"] / "hybrid" / "run_pipe_tee_cpp_case.py"
                self.assertTrue(hybrid_runner.is_file())
                if _route == "generic_planar_cut":
                    hybrid_entry = (root / hybrid["script"]).read_text(encoding="utf-8")
                    self.assertIn("generate_volume_mesh", hybrid_entry)

    def test_mesh_validation_stages_only_the_selected_oecd_implementation_directory(self):
        from tools.oneflow_gui.mesh_validation import _catalog

        root = Path(__file__).resolve().parents[2]
        catalog = _catalog(root)
        for case_id in self.ROUTES:
            entry = next(item for item in catalog["cases"] if item["id"] == case_id)
            for implementation in entry["execution"]["implementations"]:
                component = implementation["workspace_component"]
                cases = build_mesh_validation_cases(
                    root, case_id, "laminar_flat_plate",
                    implementation_id=implementation["id"],
                )
                stage = cases[0]
                expected_directory = Path(entry["directory"]) / component
                self.assertEqual(
                    Path(stage["directory"]), expected_directory,
                    f"{case_id} [{implementation['id']}] must stage only its selected implementation directory",
                )
                self.assertTrue(
                    (root / expected_directory / "expected.json").is_file(),
                    f"{case_id} [{implementation['id']}] has no selected runtime template",
                )
                for sibling in {"cpp", "hybrid", "python"} - {component}:
                    self.assertFalse(
                        (root / expected_directory / sibling).exists(),
                        f"{case_id} [{implementation['id']}] unexpectedly nests {sibling}/",
                    )

    def test_cpp_native_cli_routes_write_events_outside_results(self):
        root = Path(__file__).resolve().parents[2]
        source = (root / "tools/geometry_cli/OneFLOW_Geometry_CLI.cpp").read_text(
            encoding="utf-8"
        )
        route_start = source.index("int run_oecd_nea_vattenfall_case")
        route_end = source.index("\nint main(", route_start)
        route_source = source[route_start:route_end]
        self.assertIn('caseDirectory / "events"', route_source)
        # The shared helper creates and refreshes the persistent directory.
        # Keep this route-level contract focused on using that common lifecycle.
        self.assertIn("void refresh_route_event_directory(", source)
        self.assertIn("refresh_route_event_directory(eventsDirectory);", route_source)
        self.assertIn('pipelineEvents = eventsDirectory /', route_source)
        self.assertIn(
            'genericPlanarCut ? "source_stl_generation" : "source_geometry_producer"',
            route_source,
        )
        self.assertIn(
            'eventsDirectory / (sourceStageId + ".events.jsonl")',
            route_source,
        )
        self.assertIn(
            'genericPlanarCut ? "volume_mesh_generation" : "native_volume_mesh"',
            route_source,
        )
        self.assertIn(
            'eventsDirectory / (volumeStageId + ".events.jsonl")',
            route_source,
        )
        self.assertIn('eventsDirectory / "surface_cut.events.jsonl"', route_source)
        self.assertIn('eventsDirectory / "stl_shell_inspection.events.jsonl"', route_source)
        self.assertIn('eventsDirectory / "stl_volume_mesh_adapter.events.jsonl"', route_source)
        self.assertNotIn('resultsDirectory / (route + ".events.jsonl")', route_source)
        self.assertNotIn('resultsDirectory / "source_geometry.events.jsonl"', route_source)
        self.assertNotIn('resultsDirectory / "stl_volume_mesh_adapter.events.jsonl"', route_source)

    def test_cpp_choices_build_benchmark_specific_native_cli_commands(self):
        from tools.oneflow_gui.mesh_validation import _catalog
        root = Path(__file__).resolve().parents[2]
        catalog = _catalog(root)
        executable = (root / "build/bin/Debug/OneFLOW_Geometry_CLI.exe").resolve()
        with mock.patch(
            "tools.oneflow_gui.mesh_validation.discover_geometry_executable",
            return_value=executable,
        ) as discover:
            for case_id, (_route, expected_command, expected_mesh_size) in self.ROUTES.items():
                entry = next(item for item in catalog["cases"] if item["id"] == case_id)
                command = _mesh_case_command(
                    root, entry, Path("OneFLOW.exe"), Path("gmsh.exe"),
                    root / ".oneflow/staged" / case_id,
                    operating_mode="main_left_branch_inlets",
                    implementation_id="cpp",
                )
                self.assertEqual(command[0], str(executable))
                self.assertEqual(command[1], expected_command)
                self.assertNotIn(sys.executable, command)
                self.assertEqual(
                    command[command.index("--mesh-size") + 1],
                    str(expected_mesh_size),
                )
                self.assertIn("--operating-mode", command)
                if expected_command == "oecd-nea-vattenfall-generic-planar-cut-case":
                    self.assertEqual(
                        command[command.index("--cut-inset-diameter-factor") + 1],
                        "0.5",
                    )
        self.assertEqual(discover.call_count, len(self.ROUTES))


class HybridCppInventoryTest(unittest.TestCase):
    def test_every_catalogued_cpp_route_has_an_independent_hybrid_counterpart(self):
        root = Path(__file__).resolve().parents[2]
        catalog = json.loads(
            (root / "grid" / "case_catalog.json").read_text(encoding="utf-8")
        )
        entries = [*catalog.get("cases", []), *catalog.get("mesh_validation_inputs", [])]
        checked = 0
        for entry in entries:
            implementations = (entry.get("execution") or {}).get("implementations", [])
            cpp_routes = [
                item for item in implementations
                if _is_cpp_workspace_implementation(item) and item.get("id") != "hybrid"
            ]
            if not cpp_routes:
                continue
            hybrid_routes = [
                item for item in implementations
                if item.get("id") == "hybrid"
                or item.get("workspace_component") == "hybrid"
            ]
            self.assertEqual(
                len(hybrid_routes), 1,
                f"{entry.get('id')}: every CPP-target route needs exactly one separately registered Hybrid counterpart",
            )
            hybrid = hybrid_routes[0]
            option_ids = [item[0] for item in mesh_case_implementation_options(root, entry["id"])]
            self.assertIn("hybrid", option_ids, entry["id"])
            self.assertEqual(hybrid.get("workspace_component"), "hybrid", entry["id"])
            self.assertEqual(hybrid.get("kind"), "hybrid", entry["id"])
            self.assertIn("Hybrid", hybrid.get("label", ""), entry["id"])
            for cpp in cpp_routes:
                self.assertNotEqual(cpp.get("id"), "hybrid", entry["id"])
                if cpp.get("implementation_status") in {"Not Implemented", "Not Applicable"}:
                    self.assertEqual(
                        hybrid.get("implementation_status"),
                        cpp.get("implementation_status"),
                        entry["id"],
                    )
                    self.assertIsNone(cpp.get("script"), entry["id"])
                    self.assertIsNone(cpp.get("command"), entry["id"])
                    self.assertIsNone(hybrid.get("script"), entry["id"])
                    self.assertIsNone(hybrid.get("command"), entry["id"])
                    self.assertTrue(cpp.get("reason"), entry["id"])
                    self.assertTrue(hybrid.get("reason"), entry["id"])
                    continue
                if hybrid.get("implementation_status") in {"Not Implemented", "Not Applicable"}:
                    # Hybrid is an independent implementation, not a required
                    # mirror of the CPP migration state. A CPP route may be
                    # implemented while its Python+C++ parity workflow remains
                    # intentionally unavailable.
                    self.assertIsNone(hybrid.get("script"), entry["id"])
                    self.assertIsNone(hybrid.get("command"), entry["id"])
                    self.assertTrue(hybrid.get("reason"), entry["id"])
                    if cpp.get("runner") == "native_cli":
                        self.assertTrue(cpp.get("command"), entry["id"])
                        self.assertIsNone(cpp.get("script"), entry["id"])
                    else:
                        self.assertTrue(cpp.get("script"), entry["id"])
                        cpp_script = root / cpp["script"]
                        self.assertTrue(cpp_script.is_file(), f"Missing original C++ runner: {cpp_script}")
                    continue
                self.assertTrue(hybrid.get("script"), entry["id"])
                hybrid_script = root / hybrid["script"]
                self.assertTrue(hybrid_script.is_file(), f"Missing frozen Hybrid runner: {hybrid_script}")
                hybrid_source = hybrid_script.read_text(encoding="utf-8")
                if cpp.get("runner") == "native_cli":
                    # Native CLI implementations are command declarations, not
                    # Python scripts. Their independent Hybrid counterpart
                    # remains a script in its own workspace component.
                    self.assertTrue(cpp.get("command"), entry["id"])
                    self.assertIsNone(cpp.get("script"), entry["id"])
                    self.assertEqual(hybrid.get("runner", "script"), "script", entry["id"])
                else:
                    self.assertTrue(cpp.get("script"), entry["id"])
                    cpp_script = root / cpp["script"]
                    self.assertTrue(cpp_script.is_file(), f"Missing original C++ runner: {cpp_script}")
                    self.assertNotEqual(cpp_script, hybrid_script, entry["id"])
                    cpp_source = cpp_script.read_text(encoding="utf-8")
                    if (
                        entry["id"].startswith("stl_to_gmsh_pipe_tee_circular_duct_")
                        and cpp_script.name == "run_case.py"
                    ):
                        self.assertIn("from run_native_cpp_route import", cpp_source, entry["id"])
                        self.assertIn("from run_cpp_route import", hybrid_source, entry["id"])
                        self.assertTrue(
                            (cpp_script.parents[2] / "run_native_cpp_route.py").is_file(),
                            entry["id"],
                        )
                    elif entry["id"] == "stl_to_gmsh_pipe_bend_90_degree_generic_planar_cut":
                        # The native C++ runner is a new independent implementation;
                        # the pre-existing Hybrid route deliberately retains its
                        # Python-backed composite workflow.
                        self.assertIn("generate_volume_mesh", hybrid_source)
                        self.assertNotIn("generate_volume_mesh", cpp_source)
                        self.assertIn("OneFLOW_Geometry_CLI", cpp_source)
                    elif entry["id"] == "stl_to_gmsh_pipe_bend_90_degree_manual_stl":
                        # The frozen Hybrid path continues to use Python volume
                        # meshing; only the independent CPP adapter calls mesh-stl-volume.
                        self.assertIn("generate_volume_mesh", hybrid_source)
                        self.assertNotIn("generate_volume_mesh", cpp_source)
                        self.assertEqual(cpp_script.name, "run_pipe_geometry_native_cpp_case.py")
                        native_source = (
                            root / "grid" / "stl_to_gmsh"
                            / "run_pipe_geometry_native_cpp_case.py"
                        ).read_text(encoding="utf-8")
                        self.assertIn('"mesh-stl-volume"', native_source)
                        self.assertIn('"--region-manifest"', native_source)
                        self.assertNotIn("sys.executable", native_source)
                    elif entry["id"] == "stl_to_gmsh_pipe_bend_90_degree_occ_to_stl":
                        # The C++ OCC-to-STL route now owns source-surface export,
                        # shell validation and volume meshing. Keep the frozen
                        # Hybrid route on its Python exporter and volume mesher.
                        self.assertIn("run_pipe_bend_route", hybrid_source)
                        self.assertIn("use_cpp_geometry=True", hybrid_source)
                        self.assertNotIn("generate_volume_mesh", cpp_source)
                        self.assertIn("pipe-bend-occ-to-stl-case", cpp_source)
                        shared_runner = cpp_script.parents[3] / "automatic_tetrahedra" / "run_pipe_bend_route.py"
                        self.assertIn("generate_volume_mesh", shared_runner.read_text(encoding="utf-8"))
                    elif entry["id"] == "stl_to_gmsh_pipe_tee_oecd_nea_vattenfall_generic_planar_cut":
                        # The C++ Generic Planar Cut entry delegates to the shared
                        # native C++ route; the frozen Hybrid keeps its Python
                        # volume-meshing implementation.
                        self.assertIn("generate_volume_mesh", hybrid_source)
                        self.assertNotIn("generate_volume_mesh", cpp_source)
                        self.assertIn("SHARED_RUNNER", cpp_source)
                        shared_runner = cpp_script.parent.parent / "run_cpp_case.py"
                        shared_source = shared_runner.read_text(encoding="utf-8")
                        native_cli_source = (
                            root / "tools" / "geometry_cli" / "OneFLOW_Geometry_CLI.cpp"
                        ).read_text(encoding="utf-8")
                        self.assertIn(
                            "oecd-nea-vattenfall-generic-planar-cut-case",
                            shared_source,
                        )
                        self.assertIn(
                            '"OneFLOW_Geometry_CLI", "mesh-stl-volume"',
                            native_cli_source,
                        )
                        self.assertIn("native_cpp_stl_volume_mesher", native_cli_source)
                    elif entry["id"] == "stl_to_gmsh_variable_section_diffuser_manual_stl":
                        # Native C++ owns the Manual STL volume and MSH checks;
                        # the frozen Hybrid keeps Python parity and meshing.
                        self.assertIn("use_native_cpp_mesher=True", cpp_source)
                        self.assertNotIn("use_native_cpp_mesher", hybrid_source)
                        shared_source = (
                            root / "grid" / "stl_to_gmsh"
                            / "run_variable_section_pipe_cpp_case.py"
                        ).read_text(encoding="utf-8")
                        self.assertIn("generate_volume_mesh", shared_source)
                        self.assertIn("run_native_cpp_stl_volume_mesh", shared_source)
                    elif entry["id"] in {
                        "stl_to_gmsh_rectangular_duct_manual_stl",
                        "stl_to_gmsh_hexagonal_duct_manual_stl",
                        "stl_to_gmsh_rectangular_straight_diffuser_manual_stl",
                    }:
                        if entry["id"] == "stl_to_gmsh_rectangular_straight_diffuser_manual_stl":
                            self.assertIn("native_cpp_volume_mesh=True", cpp_source)
                            self.assertNotIn("native_cpp_volume_mesh", hybrid_source)
                            shared_source = (
                                root / "grid" / "stl_to_gmsh"
                                / "run_rectangular_diffuser_cpp_case.py"
                            ).read_text(encoding="utf-8")
                            self.assertIn("run_native_cpp_stl_volume_mesh", shared_source)
                        else:
                            # These Manual STL C++ adapters use the native
                            # volume pipeline while Hybrid keeps Python meshing.
                            self.assertIn("use_native_cpp_mesher=True", cpp_source)
                            self.assertNotIn("use_native_cpp_mesher", hybrid_source)
                    elif entry["id"] == "stl_to_gmsh_rectangular_c_bend_diffuser_manual_stl":
                        # CPP has migrated this Manual STL route to the native
                        # volume pipeline; the independent Hybrid reference
                        # intentionally retains its Python volume-meshing path.
                        self.assertIn("native_cpp_volume_mesh=True", cpp_source)
                        self.assertNotIn("native_cpp_volume_mesh", hybrid_source)
                    elif entry["id"] == "stl_to_gmsh_pipe_bend_s_bend_manual_stl":
                        # The CPP Catalog entry delegates both source STL generation
                        # and volume meshing to the shared native geometry runner.
                        self.assertEqual(
                            cpp.get("script"),
                            "grid/stl_to_gmsh/run_pipe_geometry_native_cpp_case.py",
                        )
                        self.assertEqual(cpp.get("geometry"), "s-bend")
                        self.assertIn('"s-bend": "s_bend"', cpp_source)
                        self.assertIn('"mesh-stl-volume"', cpp_source)
                        self.assertEqual(hybrid_script.name, "run_case.py")
                    # No generic source-copy assertion here. The Hybrid runner is
                    # a frozen split-point baseline; CPP migration must not require
                    # its source to track the evolving C++ implementation.
                self.assertTrue(
                    "hybrid" in hybrid_script.parts
                    or "hybrid" in hybrid_script.stem.lower(),
                    f"Hybrid runner must live in a distinct Hybrid path: {hybrid_script}",
                )
                languages = cpp.get("work_languages")
                if languages is not None:
                    self.assertIn(set(languages), ({"cpp", "python"}, {"cpp"}), entry["id"])
                    # The catalog kind controls the GUI language category;
                    # migration state and event logs describe implementation
                    # completeness separately.
                    self.assertEqual(cpp.get("kind"), "cpp", entry["id"])
                else:
                    self.assertIn(cpp.get("kind"), {"cpp", "hybrid"}, entry["id"])
                self.assertEqual(cpp.get("workspace_component"), "cpp", entry["id"])
                self.assertEqual(hybrid.get("kind"), "hybrid", entry["id"])
            checked += 1
        self.assertGreaterEqual(checked, 40)

    def test_circular_pipe_is_registered_as_python_fixture_only(self):
        root = Path(__file__).resolve().parents[2]
        catalog = json.loads(
            (root / "grid" / "case_catalog.json").read_text(encoding="utf-8")
        )
        entry = next(item for item in catalog["cases"] if item["id"] == "stl_to_gmsh_circular_pipe")
        self.assertIs(entry["fixture"], True)
        self.assertEqual(entry["group"], "STL to Gmsh")
        self.assertEqual(
            entry["directory"],
            "grid/stl_to_gmsh/3d/fixtures/circular_pipe/automatic_tetrahedra",
        )
        implementations = entry["execution"]["implementations"]
        self.assertEqual([item["id"] for item in implementations], ["python_reference"])
        python = implementations[0]
        self.assertEqual(python["kind"], "python")
        self.assertEqual(python["workspace_component"], "python")
        self.assertEqual(entry["execution"]["script"], python["script"])
        python_runner = root / python["script"]
        self.assertTrue(python_runner.is_file())
        self.assertIn("generate_circular_pipe.py", python_runner.read_text(encoding="utf-8"))
        self.assertTrue((root / entry["directory"] / "expected.json").is_file())
        automatic = root / entry["directory"]
        for obsolete in ("manual_stl", "occ_native", "occ_to_stl", "generic_planar_cut", "cpp", "hybrid"):
            self.assertFalse((automatic / obsolete).exists(), obsolete)
        self.assertNotIn("lifecycle_contract", entry)


    def test_all_standalone_cpp_mesh_cases_have_visible_hybrid_choices(self):
        root = Path(__file__).resolve().parents[2]
        catalog = json.loads(
            (root / "grid" / "case_catalog.json").read_text(encoding="utf-8")
        )
        choices = dict(mesh_case_choices(root))
        for entry in catalog["cases"]:
            if entry.get("group") != "STL to Gmsh":
                continue
            if not str(entry.get("directory", "")).endswith("/cpp"):
                continue
            hybrid_id = f"{entry['id']}_hybrid"
            self.assertIn(hybrid_id, choices, entry["id"])
            self.assertTrue(choices[hybrid_id].endswith("(Hybrid)"), hybrid_id)

    def test_route_level_cpp_and_hybrid_directories_are_independent(self):
        root = Path(__file__).resolve().parents[2]
        catalog = json.loads(
            (root / "grid" / "case_catalog.json").read_text(encoding="utf-8")
        )
        checked = 0
        for entry in catalog["cases"]:
            implementations = (entry.get("execution") or {}).get("implementations", [])
            cpp = next(
                (item for item in implementations
                 if _is_cpp_workspace_implementation(item) and item.get("id") != "hybrid"),
                None,
            )
            hybrid = next(
                (item for item in implementations
                 if item.get("id") == "hybrid"
                 or item.get("workspace_component") == "hybrid"),
                None,
            )
            if cpp is None or hybrid is None or cpp.get("implementation_status") == "Not Applicable":
                continue

            case_directory = root / entry["directory"]
            cpp_component = cpp.get("workspace_component") or cpp.get("target_kind") or "cpp"
            hybrid_component = hybrid.get("workspace_component") or "hybrid"
            cpp_directory = (
                case_directory
                if case_directory.name == cpp_component
                else case_directory / cpp_component
            )
            hybrid_directory = (
                case_directory.parent / hybrid_component
                if case_directory.name == cpp_component
                else case_directory / hybrid_component
            )
            # A workspace directory is required only when the catalogued
            # runner is physically stored in that workspace. Some routes share
            # a route-level adapter and declare their workspace component as
            # metadata; that does not require a duplicate cpp/ or hybrid/ tree.
            cpp_script = root / cpp["script"] if isinstance(cpp.get("script"), str) else None
            hybrid_script = root / hybrid["script"] if isinstance(hybrid.get("script"), str) else None
            if cpp_script is not None and cpp_component in cpp_script.parts:
                self.assertTrue(cpp_directory.is_dir(), f"{entry['id']}: {cpp_directory}")
            if hybrid_script is not None and hybrid_component in hybrid_script.parts:
                self.assertTrue(hybrid_directory.is_dir(), f"{entry['id']}: {hybrid_directory}")
            if cpp_script is not None and hybrid_script is not None:
                self.assertNotEqual(cpp_script.resolve(), hybrid_script.resolve(), entry["id"])
            checked += 1
        self.assertGreaterEqual(checked, 30)

    def test_hybrid_and_cpp_workspaces_are_independently_resolved(self):
        root = Path(__file__).resolve().parents[2]
        catalog = json.loads(
            (root / "grid" / "case_catalog.json").read_text(encoding="utf-8")
        )
        entries = [*catalog.get("cases", []), *catalog.get("mesh_validation_inputs", [])]
        user_paths = SimpleNamespace(
            mesh_validation=Path(tempfile.gettempdir()) / "oneflow-hybrid-cpp-inventory-test"
        )
        checked = 0
        with mock.patch(
            "tools.oneflow_gui.mesh_validation.UserDataPaths.discover",
            return_value=user_paths,
        ):
            for entry in entries:
                implementations = (entry.get("execution") or {}).get("implementations", [])
                if not any(item.get("id") == "hybrid" for item in implementations):
                    continue
                cpp = next(
                    (item for item in implementations
                     if _is_cpp_workspace_implementation(item) and item.get("id") != "hybrid"),
                    None,
                )
                if cpp is None or cpp.get("implementation_status") == "Not Applicable":
                    continue
                hybrid = next(item for item in implementations if item.get("id") == "hybrid")
                cpp_workspace = mesh_validation_workspace(
                    root, entry["id"], implementation_id=cpp["id"]
                )
                hybrid_workspace = mesh_validation_workspace(
                    root, entry["id"], implementation_id="hybrid"
                )
                self.assertNotEqual(cpp_workspace, hybrid_workspace, entry["id"])
                self.assertEqual(hybrid_workspace.name, "hybrid", entry["id"])
                checked += 1
        self.assertGreaterEqual(checked, 40)



    def test_target_kind_selects_workspace_when_component_is_omitted(self):
        repository_root = Path(__file__).resolve().parents[2]
        from tools.oneflow_gui.mesh_validation import _catalog

        catalog = _catalog(repository_root)
        case_id = "stl_to_gmsh_variable_section_diffuser_occ_native"
        entry = next(item for item in catalog["cases"] if item["id"] == case_id)
        cpp = next(
            item for item in entry["execution"]["implementations"]
            if item["id"] == "native_cpp_geometry"
        )
        self.assertEqual(cpp.get("target_kind"), "cpp")
        cpp.pop("workspace_component", None)
        with mock.patch(
            "tools.oneflow_gui.mesh_validation._catalog",
            return_value=catalog,
        ):
            workspace = mesh_validation_workspace(
                repository_root, case_id, implementation_id="native_cpp_geometry"
            )
            steps = build_mesh_validation_cases(
                repository_root, case_id, "laminar_flat_plate",
                implementation_id="native_cpp_geometry",
            )
        self.assertEqual(workspace.name, "cpp")
        self.assertEqual(
            steps[0]["directory"],
            f"{entry['directory']}/cpp",
        )
        self.assertTrue((repository_root / entry["directory"] / "expected.json").is_file())
        self.assertFalse(
            (repository_root / entry["directory"] / "cpp" / "expected.json").exists(),
            "The selected implementation must reuse the shared route manifest.",
        )

class ImplementationKindCatalogSemanticsTest(unittest.TestCase):
    def test_native_cli_resolution_drops_unselected_python_launcher(self):
        from tools.oneflow_gui.mesh_validation import _resolve_mesh_execution

        case = {
            "id": "native_cpp_case",
            "execution": {
                "kind": "python",
                "script": "grid/python_default.py",
                "implementation": "python",
                "implementations": [{
                    "id": "native_cpp_geometry",
                    "kind": "cpp",
                    "runner": "native_cli",
                    "command": "mesh-volume",
                }],
            },
        }
        resolved = _resolve_mesh_execution(case, "native_cpp_geometry")
        self.assertEqual(resolved["kind"], "cpp")
        self.assertEqual(resolved["runner"], "native_cli")
        self.assertEqual(resolved["native_command"], "mesh-volume")
        self.assertNotIn("script", resolved)
        self.assertNotIn("implementation", resolved)

    def test_oecd_hybrid_routes_retain_python_workflow_responsibilities(self):
        repository_root = Path(__file__).resolve().parents[2]
        from tools.oneflow_gui.mesh_validation import _catalog
        catalog = _catalog(repository_root)
        case_ids = (
            "stl_to_gmsh_pipe_tee_oecd_nea_vattenfall",
            "stl_to_gmsh_pipe_tee_oecd_nea_vattenfall_occ_to_stl",
            "stl_to_gmsh_pipe_tee_oecd_nea_vattenfall_manual_stl",
            "stl_to_gmsh_pipe_tee_oecd_nea_vattenfall_generic_planar_cut",
        )
        for case_id in case_ids:
            entry = next(item for item in catalog["cases"] if item["id"] == case_id)
            hybrid = next(
                item for item in entry["execution"]["implementations"]
                if item["id"] == "hybrid"
            )
            self.assertEqual(hybrid["kind"], "hybrid", case_id)
            self.assertEqual(hybrid["label"], "Hybrid", case_id)
            self.assertEqual(hybrid["workspace_component"], "hybrid", case_id)
            self.assertTrue((repository_root / hybrid["script"]).is_file(), case_id)



class NativeMeshValidationReportConsumerTest(unittest.TestCase):
    def setUp(self):
        self.temporary = tempfile.TemporaryDirectory()
        self.addCleanup(self.temporary.cleanup)
        self.root = Path(self.temporary.name)
        self.report_dir = self.root / "native"
        self.report_dir.mkdir()
        self.run_report = {
            "schema": "oneflow.run-report", "version": 1,
            "artifacts": {"run_directory": str(self.root), "files": []},
        }

    def add_native_report(self, name, validations, *, schema="oneflow.native-volume-mesh-report", version=1):
        path = self.report_dir / name
        path.write_text(json.dumps({
            "schema": schema, "version": version, "validations": validations,
        }), encoding="utf-8")
        self.run_report["artifacts"]["files"].append({
            "path": path.relative_to(self.root).as_posix(),
        })
        return path

    def test_reads_pass_warn_fail_and_preserves_structured_evidence(self):
        evidence = {"checked_entities": 12, "details": {"minimum_gap": 0.25}}
        self.add_native_report("mesh.msh.report.json", [
            {"validator_id": "geometry.pass", "status": "PASS", "message": "Passed.", "evidence": {}},
            {"validator_id": "geometry.warn", "status": "WARN", "message": "Review needed.", "evidence": evidence},
            {"validator_id": "geometry.fail", "status": "FAIL", "message": "Failed.", "evidence": {}},
        ])
        rows = native_mesh_validation_rows(self.run_report)
        self.assertEqual([row["status"] for row in rows], ["PASS", "WARN", "FAIL"])
        self.assertEqual(rows[1]["evidence"], evidence)
        self.assertEqual(rows[1]["validator_id"], "geometry.warn")

    def test_reads_multiple_native_reports_and_records(self):
        self.add_native_report("first.msh.report.json", [
            {"validator_id": "first", "status": "PASS", "message": "", "evidence": {}},
        ])
        self.add_native_report("second.msh.report.json", [
            {"validator_id": "second-a", "status": "WARN", "message": "a", "evidence": {}},
            {"validator_id": "second-b", "status": "PASS", "message": "b", "evidence": {}},
        ])
        rows = native_mesh_validation_rows(self.run_report)
        self.assertEqual([row["validator_id"] for row in rows], ["first", "second-a", "second-b"])

    def test_legacy_report_without_native_artifacts_remains_compatible(self):
        self.assertEqual(native_mesh_validation_rows(self.run_report), ())

    def test_native_report_without_validator_records_is_not_malformed(self):
        self.add_native_report("empty.msh.report.json", [])
        # The native pipeline may have no configured validators; older report
        # writers may omit the optional array entirely.
        path = self.report_dir / "empty-legacy.msh.report.json"
        path.write_text(json.dumps({
            "schema": "oneflow.native-volume-mesh-report", "version": 1,
        }), encoding="utf-8")
        self.run_report["artifacts"]["files"].append({"path": path.relative_to(self.root).as_posix()})
        rows = native_mesh_validation_rows(self.run_report)
        self.assertEqual([row["status"] for row in rows], ["NO_VALIDATIONS", "NO_VALIDATIONS"])

    def test_unhashable_status_is_reported_as_invalid(self):
        self.add_native_report("bad-status.msh.report.json", [
            {"validator_id": "bad.status", "status": [], "message": "bad", "evidence": {}},
        ])
        rows = native_mesh_validation_rows(self.run_report)
        self.assertEqual(rows[0]["status"], "INVALID")

    def test_missing_native_report_listed_in_manifest_is_visible(self):
        self.run_report["artifacts"]["files"].append({
            "path": "native/missing.msh.report.json",
        })
        rows = native_mesh_validation_rows(self.run_report)
        self.assertEqual(rows[0]["status"], "MISSING")
        self.assertIn("is missing", rows[0]["message"])

    def test_native_pipeline_failure_before_validators_keeps_error_visible(self):
        path = self.report_dir / "failed.msh.report.json"
        path.write_text(json.dumps({
            "schema": "oneflow.native-volume-mesh-report",
            "version": 1,
            "status": "failed",
            "error": "Gmsh generation failed.",
        }), encoding="utf-8")
        self.run_report["artifacts"]["files"].append({
            "path": path.relative_to(self.root).as_posix(),
        })
        rows = native_mesh_validation_rows(self.run_report)
        self.assertEqual(rows[0]["status"], "NO_VALIDATIONS")
        self.assertIn("Gmsh generation failed", rows[0]["message"])

    def test_malformed_native_json_is_reported_without_raising(self):
        path = self.report_dir / "broken.msh.report.json"
        path.write_text("{", encoding="utf-8")
        self.run_report["artifacts"]["files"].append({"path": path.relative_to(self.root).as_posix()})
        rows = native_mesh_validation_rows(self.run_report)
        self.assertEqual(len(rows), 1)
        self.assertEqual(rows[0]["status"], "INVALID")

    def test_unsupported_schema_version_and_validation_shape_are_reported(self):
        self.add_native_report("schema.msh.report.json", [], schema="wrong.schema")
        self.add_native_report("version.msh.report.json", [], version=2)
        self.add_native_report("shape.msh.report.json", {"not": "a list"})
        rows = native_mesh_validation_rows(self.run_report)
        self.assertEqual([row["status"] for row in rows], ["INVALID", "INVALID", "INVALID"])

    def test_path_traversal_is_rejected(self):
        self.run_report["artifacts"]["files"].append({"path": "../outside.msh.report.json"})
        rows = native_mesh_validation_rows(self.run_report)
        self.assertEqual(len(rows), 1)
        self.assertEqual(rows[0]["status"], "INVALID")
        self.assertIn("safe relative path", rows[0]["message"])



class ExecutionProgressProtocolTest(unittest.TestCase):
    def test_parse_versioned_progress_event(self):
        event = {
            "schema": "oneflow.execution-progress",
            "version": 1,
            "case_id": "stl_to_gmsh",
            "stage_id": "stl_to_gmsh",
            "status": "running",
            "completed_stages": 0,
            "total_stages": 5,
            "overall_percent": 0,
            "message": "Stage started.",
        }
        self.assertEqual(
            parse_progress_event(PROGRESS_EVENT_PREFIX + json.dumps(event)),
            event,
        )

    def test_parse_backend_substage_progress_without_workflow_percent(self):
        event = {
            "schema": "oneflow.execution-progress",
            "version": 1,
            "workflow": "mesh_validation",
            "case_id": "stl_to_gmsh",
            "stage_id": "native_geometry.gmsh_surface_mesh",
            "status": "running",
            "progress_scope": "substage",
            "completed_substages": 1,
            "total_substages": 6,
            "substage_percent": 16,
            "message": "Gmsh is generating the OCC surface mesh.",
        }
        self.assertEqual(
            parse_progress_event(PROGRESS_EVENT_PREFIX + json.dumps(event)),
            event,
        )

    def test_ignore_unstructured_or_unsupported_progress_output(self):
        self.assertIsNone(parse_progress_event("ordinary Gmsh output"))
        self.assertIsNone(parse_progress_event(PROGRESS_EVENT_PREFIX + "{"))
        unsupported = {
            "schema": "oneflow.execution-progress",
            "version": 2,
            "case_id": "stl_to_gmsh",
            "stage_id": "stl_to_gmsh",
            "status": "running",
        }
        self.assertIsNone(parse_progress_event(
            PROGRESS_EVENT_PREFIX + json.dumps(unsupported)
        ))


class YJunctionMeshValidationRegistrationTest(unittest.TestCase):
    def test_crawford_routes_are_registered_for_all_languages_in_route_order(self):
        from tools.oneflow_gui.mesh_validation_dialog import MeshValidationDialog
        from tools.oneflow_gui.mesh_validation import _catalog
        from tools.implementation_status import format_implementation_label

        root = Path(__file__).resolve().parents[2]
        catalog = _catalog(root)
        route_ids = (
            "stl_to_gmsh_pipe_y_junction_crawford_2005_occ_native",
            "stl_to_gmsh_pipe_y_junction_crawford_2005_occ_to_stl",
            "stl_to_gmsh_pipe_y_junction_crawford_2005_manual_stl",
            "stl_to_gmsh_pipe_y_junction_crawford_2005_generic_planar_cut",
        )
        expected_implementations = {
            "python_reference", "hybrid", "native_cpp_geometry",
        }

        grouped = dict(
            (case_id, title)
            for dimension, cases in mesh_case_groups(root)
            if dimension == "3D"
            for case_id, title in cases
        )
        self.assertTrue(set(route_ids).issubset(grouped))
        displayed_routes = tuple(case_id for case_id in grouped if case_id in route_ids)
        self.assertEqual(displayed_routes, route_ids)
        self.assertIn("OCC Native", grouped[route_ids[0]])
        self.assertNotIn("Dividing + Combining", grouped[route_ids[0]])

        dialog = MeshValidationDialog(root)
        try:
            for case_id in route_ids:
                with self.subTest(case_id=case_id):
                    items = dialog._case_items[case_id]
                    by_implementation = {
                        item.data(0, Qt.ItemDataRole.UserRole + 1): item
                        for item in items
                    }
                    self.assertEqual(set(by_implementation), expected_implementations)
                    if case_id in route_ids:
                        records = {
                            item["id"]: item
                            for item in next(
                                entry for entry in catalog["cases"] if entry["id"] == case_id
                            )["execution"]["implementations"]
                        }
                        for implementation_id, record in records.items():
                            item = by_implementation[implementation_id]
                            self.assertFalse(
                                item.isDisabled(),
                                f"{case_id}: registered {implementation_id} must remain selectable "
                                "regardless of implementation status",
                            )
                            self.assertTrue(
                                item.flags() & Qt.ItemFlag.ItemIsUserCheckable,
                                f"{case_id}: registered {implementation_id} must remain checkable",
                            )
                            if record["implementation_status"] != "Implemented":
                                self.assertIn("selectable", item.toolTip(0).lower())
                        python_record = next(
                            item for item in next(
                                entry for entry in catalog["cases"] if entry["id"] == case_id
                            )["execution"]["implementations"]
                            if item["id"] == "python_reference"
                        )
                        expected_label = format_implementation_label(
                            "Python Reference", python_record
                        )
                        verification_status = python_record["verification_status"]
                        self.assertEqual(
                            "Not Verified" in expected_label,
                            verification_status == "Not Verified",
                        )
                        tooltip = by_implementation["python_reference"].toolTip(0)
                        if verification_status == "Not Verified":
                            self.assertIn("Not Verified", tooltip)
                        else:
                            self.assertNotIn("Not Verified", tooltip)
                        self.assertEqual(
                            python_record["implementation_status"], "Implemented"
                        )
                    else:
                        self.assertTrue(all(item.isDisabled() for item in items))
                        self.assertTrue(all(
                            "does not permit execution" in item.toolTip(0)
                            for item in items
                        ))
        finally:
            dialog.close()
            dialog.deleteLater()

    def test_operating_modes_get_distinct_validation_workspaces(self):
        root = Path(__file__).resolve().parents[2]
        case_id = "stl_to_gmsh_pipe_y_junction_crawford_2005_occ_native"

        dividing = mesh_validation_workspace(
            root, case_id, "dividing", "python_reference",
        )
        combining = mesh_validation_workspace(
            root, case_id, "combining", "python_reference",
        )

        self.assertNotEqual(dividing, combining)
        # Workspace paths use the implementation component (python), not
        # the user-facing selector ID (python_reference).
        self.assertEqual(dividing.name, "python")
        self.assertEqual(combining.name, "python")
        self.assertEqual(dividing.parent.name, "dividing")
        self.assertEqual(combining.parent.name, "combining")

    def test_crawford_catalog_matches_per_port_occ_physical_groups(self):
        from tools.oneflow_gui.mesh_validation import (
            _catalog, _y_junction_required_physical_groups,
        )

        root = Path(__file__).resolve().parents[2]
        case_id = "stl_to_gmsh_pipe_y_junction_crawford_2005_occ_native"
        catalog = _catalog(root)
        case = next(item for item in catalog["cases"] if item["id"] == case_id)
        expected = {
            "dividing": {
                (2, "wall"), (2, "leg_1_outflow"),
                (2, "leg_2_outflow"), (2, "leg_3_inflow"),
                (3, "fluid_domain"),
            },
            "combining": {
                (2, "wall"), (2, "leg_1_inflow"),
                (2, "leg_2_inflow"), (2, "leg_3_outflow"),
                (3, "fluid_domain"),
            },
        }
        for configuration, expected_groups in expected.items():
            required = _y_junction_required_physical_groups(case, configuration)
            actual = {
                (item["dimension"], item["name"])
                for item in required
            }
            self.assertEqual(actual, expected_groups)
            _validate_required_physical_groups(
                {"physical_groups": [
                    {"dimension": dimension, "name": name}
                    for dimension, name in expected_groups
                ]},
                {"required_physical_groups": required},
            )
            with self.assertRaises(ValueError):
                _validate_required_physical_groups(
                    {"physical_groups": [
                        {"dimension": 2, "name": "wall"},
                        {"dimension": 3, "name": "fluid_domain"},
                    ]},
                    {"required_physical_groups": required},
                )

        combining_steps = build_mesh_validation_cases(
            root, case_id, "laminar_flat_plate",
            implementation_id="python_reference",
            flow_configuration="combining",
        )
        self.assertEqual(
            combining_steps[0]["outputs"][0]["path"],
            "results/crawford_2005_y_junction_combining.msh",
        )
        producer_command = _mesh_case_command(
            root, case, Path("OneFLOW"), Path("gmsh"), Path("case"),
            operating_mode="combining", implementation_id="python_reference",
        )
        self.assertIn("--flow-configuration", producer_command)
        self.assertEqual(
            producer_command[producer_command.index("--flow-configuration") + 1],
            "combining",
        )

    def test_crawford_2005_y_junction_is_visible_and_runnable_in_mesh_to_cfd_gui(self):
        from tools.oneflow_gui.mesh_validation_dialog import MeshValidationDialog

        root = Path(__file__).resolve().parents[2]
        case_id = "stl_to_gmsh_pipe_y_junction_crawford_2005_occ_native"
        expected_title = (
            "Y-Junction — Crawford (2005), 60° Circular: OCC Native "
            "with Automatic TETRA_4 Volume Mesh"
        )

        choices = dict(mesh_case_choices(root))
        self.assertEqual(choices[case_id], expected_title)
        grouped = {
            selected_id: title
            for dimension, cases in mesh_case_groups(root)
            if dimension == "3D"
            for selected_id, title in cases
        }
        self.assertEqual(grouped[case_id], expected_title)

        dialog = MeshValidationDialog(root)
        try:
            items = dialog._case_items[case_id]
            self.assertEqual(len(items), 3)
            python_item = next(
                item for item in items
                if item.data(0, Qt.ItemDataRole.UserRole + 1) == "python_reference"
            )
            self.assertEqual(python_item.parent().text(0), "Python")
            self.assertEqual(python_item.text(0), expected_title + " (Python)")
            self.assertFalse(python_item.isDisabled())
            for implementation_id in ("hybrid", "native_cpp_geometry"):
                item = next(
                    candidate for candidate in items
                    if candidate.data(0, Qt.ItemDataRole.UserRole + 1) == implementation_id
                )
                self.assertFalse(item.isDisabled())
                self.assertTrue(item.flags() & Qt.ItemFlag.ItemIsUserCheckable)
                self.assertIn("selectable", item.toolTip(0).lower())
        finally:
            dialog.close()
            dialog.deleteLater()

        steps = build_mesh_validation_cases(
            root, case_id, "laminar_flat_plate",
            implementation_id="python_reference",
        )
        self.assertEqual(
            [step["id"] for step in steps],
            [
                "stl_to_gmsh", "gmsh_to_cgns", "cgns_to_oneflow",
                "oneflow_cfd_solve",
            ],
        )
        self.assertEqual(steps[-1]["depends_on"], ["cgns_to_oneflow"])
        self.assertEqual(steps[-1]["inputs"][0]["artifact"], "oneflow_grid")
        lifecycle = mesh_case_lifecycle_summary(root, case_id)
        self.assertIn("cfd_smoke", lifecycle["verification_stages"])
        self.assertTrue(
            mesh_case_requires_oneflow_executable(
                root, case_id, implementation_id="python_reference"
            )
        )



class CrawfordManualStlCatalogTest(unittest.TestCase):
    def setUp(self):
        self.root = Path(__file__).resolve().parents[2]
        from tools.mesh_cases import load_catalog

        self.catalog = load_catalog(self.root / "grid" / "case_catalog.json")
        self.case_id = "stl_to_gmsh_pipe_y_junction_crawford_2005_manual_stl"

    def _entry(self):
        return copy.deepcopy(next(
            entry for entry in self.catalog["cases"] if entry["id"] == self.case_id
        ))

    def test_manual_stl_python_route_is_executable_but_unverified(self):
        from tools.oneflow_gui.case_repository import build_case_command, load_cases

        case = next(item for item in load_cases(self.root) if item.case_id == self.case_id)
        expected_script = (
            self.root / "grid/stl_to_gmsh/3d/pipe_y_junction/crawford_2005/"
            "automatic_tetrahedra/manual_stl/python/run_case.py"
        )
        self.assertEqual(case.execution_script, expected_script)
        self.assertEqual(
            tuple(item.implementation_id for item in case.implementations),
            ("python_reference",),
        )
        command = build_case_command(
            case, case.case_directory,
            python_executable=sys.executable,
            gmsh_executable="gmsh",
            implementation_id="python_reference",
        )
        self.assertEqual(command[0], sys.executable)
        self.assertEqual(Path(command[1]), expected_script)
        self.assertIn("--gmsh", command)

    def test_metadata_only_case_still_requires_reason_for_unimplemented_variants(self):
        from tools.mesh_cases import validate_case

        entry = self._entry()
        hybrid = next(
            item for item in entry["execution"]["implementations"]
            if item["id"] == "hybrid"
        )
        hybrid.pop("reason")
        errors = validate_case(self.root, entry)
        self.assertTrue(any(
            "Not Implemented requires a non-empty implementation reason" in error
            for error in errors
        ))

    def test_manual_stl_catalog_declares_independent_source_generation(self):
        from tools.mesh_cases import validate_case

        entry = self._entry()
        self.assertEqual(validate_case(self.root, entry), [])
        implementation = entry["execution"]["implementations"][0]
        self.assertEqual(implementation["implementation_status"], "Implemented")
        self.assertEqual(implementation["verification_status"], "Not Verified")
        self.assertTrue((self.root / implementation["script"]).is_file())
        self.assertIn("independent", entry["geometry_provenance"]["notes"].lower())
        self.assertIn("OCC-to-STL", entry["geometry_provenance"]["notes"])


    def test_manual_stl_uses_shared_mesh_to_cfd_graph_for_both_flow_roles(self):
        from tools.oneflow_gui.mesh_validation import (
            build_mesh_validation_cases,
            mesh_case_lifecycle_summary,
        )

        expected_steps = [
            "stl_to_gmsh", "gmsh_to_cgns", "cgns_to_oneflow",
            "oneflow_cfd_solve",
        ]
        expected_meshes = {
            "dividing": "results/crawford_2005_y_junction_dividing.manual_stl.msh",
            "combining": "results/crawford_2005_y_junction_combining.manual_stl.msh",
        }
        for configuration, mesh_path in expected_meshes.items():
            with self.subTest(configuration=configuration):
                steps = build_mesh_validation_cases(
                    self.root,
                    self.case_id,
                    "laminar_flat_plate",
                    implementation_id="python_reference",
                    flow_configuration=configuration,
                )
                self.assertEqual([step["id"] for step in steps], expected_steps)
                self.assertEqual(steps[0]["outputs"][0]["path"], mesh_path)
                self.assertEqual(
                    steps[1]["inputs"][0]["artifact"], "gmsh_mesh"
                )
                self.assertEqual(
                    steps[2]["inputs"][0]["artifact"], "cgns_mesh"
                )
                self.assertEqual(
                    steps[3]["inputs"][0]["artifact"], "oneflow_grid"
                )

        lifecycle = mesh_case_lifecycle_summary(self.root, self.case_id)
        self.assertEqual(
            lifecycle["verification_stages"],
            ["geometry", "volume_mesh", "msh_to_cgns",
             "oneflow_ingestion", "cfd_smoke"],
        )


    def test_occ_to_stl_declares_route_specific_mesh_artifact_for_both_flow_modes(self):
        from tools.oneflow_gui.mesh_validation import build_mesh_validation_cases

        case_id = "stl_to_gmsh_pipe_y_junction_crawford_2005_occ_to_stl"
        expected_meshes = {
            "dividing": "results/crawford_2005_y_junction_dividing.occ_to_stl.msh",
            "combining": "results/crawford_2005_y_junction_combining.occ_to_stl.msh",
        }
        for configuration, mesh_path in expected_meshes.items():
            with self.subTest(configuration=configuration):
                steps = build_mesh_validation_cases(
                    self.root,
                    case_id,
                    "laminar_flat_plate",
                    implementation_id="python_reference",
                    flow_configuration=configuration,
                )
                self.assertEqual(steps[0]["outputs"][0]["path"], mesh_path)
                self.assertEqual(
                    steps[1]["inputs"][0]["artifact"], "gmsh_mesh"
                )


if __name__ == "__main__":
    unittest.main()
