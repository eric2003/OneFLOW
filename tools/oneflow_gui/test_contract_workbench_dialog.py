"""Tests for the unified Contract Workbench domain navigation."""

from __future__ import annotations

import os
import tempfile
import unittest
from pathlib import Path
from unittest.mock import Mock, patch

os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")

from PySide6.QtCore import QEvent, Qt
from PySide6.QtWidgets import QApplication

from tools.verification.execution_records import (
    ExecutionArtifact,
    ExecutionRecord,
    ExecutionRecordStore,
)

from tools.oneflow_gui.verification_curve_dialog import VerificationCurveDialog
from tools.oneflow_gui.contract_workbench_dialog import (
    ContractDomainDialog,
    ContractWorkbenchDialog,
)


class ContractWorkbenchDialogTest(unittest.TestCase):
    @classmethod
    def setUpClass(cls) -> None:
        cls.application = QApplication.instance() or QApplication([])
        cls.repository_root = Path(__file__).resolve().parents[2]

    def _close_dialog(self, dialog) -> None:
        """Delete only the dialog owned by the current test, before its wrappers go stale."""
        dialog.setAttribute(Qt.WidgetAttribute.WA_DeleteOnClose, True)
        dialog.close()
        self.application.sendPostedEvents(
            dialog, QEvent.Type.DeferredDelete
        )
        self.application.processEvents()

    def test_domain_hub_exposes_current_contract_domains(self) -> None:
        dialog = ContractWorkbenchDialog(self.repository_root)
        try:
            self.assertEqual(
                set(dialog.domain_buttons),
                {"formula", "geometry", "mesh", "boundary", "parameter", "case", "runtime", "workflow"},
            )
            self.assertEqual(
                dialog.domain_buttons["formula"].text(),
                "Formula & Knowledge",
            )
            self.assertEqual(dialog.domain_buttons["mesh"].text(), "Mesh")
            self.assertEqual(dialog.domain_buttons["boundary"].text(), "Boundary Conditions")
            self.assertEqual(dialog.domain_buttons["parameter"].text(), "Parameter")
            self.assertEqual(dialog.domain_buttons["case"].text(), "Case")
            self.assertEqual(dialog.domain_buttons["runtime"].text(), "Runtime")
            self.assertEqual(dialog.domain_buttons["workflow"].text(), "Workflow")
        finally:
            self._close_dialog(dialog)

    def test_boundary_conditions_domain_is_first_class_and_source_backed(self) -> None:
        dialog = ContractDomainDialog(self.repository_root, "boundary")
        try:
            self.assertEqual(dialog.windowTitle(), "Contract Workbench - Boundary Conditions")
            self.assertIsNotNone(dialog.search_edit)
            names = [dialog.tabs.tabText(i) for i in range(dialog.tabs.count())]
            self.assertIn("Boundary Model", names)
            ids = {
                dialog.contract_list.item(i).data(Qt.ItemDataRole.UserRole)
                for i in range(dialog.contract_list.count())
                if dialog.contract_list.item(i).data(Qt.ItemDataRole.UserRole)
            }
            self.assertIn("boundary/semantic-model", ids)
            row = next(i for i in range(dialog.contract_list.count())
                       if dialog.contract_list.item(i).data(Qt.ItemDataRole.UserRole) == "boundary/semantic-model")
            dialog.contract_list.setCurrentRow(row)
            mapping = dialog.boundary_mapping_view.toPlainText()
            self.assertIn("BCWallViscous", mapping)
            self.assertIn("BC::SOLID_SURFACE", mapping)
            self.assertIn("BCTypeUserDefined", mapping)
            dialog.search_edit.setText("PressureInlet")
            filtered = {
                dialog.contract_list.item(i).data(Qt.ItemDataRole.UserRole)
                for i in range(dialog.contract_list.count())
                if dialog.contract_list.item(i).data(Qt.ItemDataRole.UserRole)
            }
            self.assertIn("boundary/semantic-model", filtered)
        finally:
            self._close_dialog(dialog)

    def test_main_home_exposes_boundary_conditions_directly(self) -> None:
        from tools.oneflow_gui.application_settings import ApplicationSettings
        from tools.oneflow_gui.home_window import WorkbenchHomeWindow

        settings = ApplicationSettings(
            repository_root=self.repository_root,
            build_configuration="Debug",
            executable_path="",
            run_mode="single_case",
        )
        with patch(
            "tools.oneflow_gui.home_window.ApplicationSettings.load",
            return_value=settings,
        ), patch("tools.oneflow_gui.home_window.QTimer.singleShot"):
            window = WorkbenchHomeWindow(self.repository_root)
        try:
            self.assertEqual(window.boundary_conditions_button.text(), "Boundary Conditions...")
            with patch("tools.oneflow_gui.home_window.BoundaryConditionsWorkbenchDialog") as dialog_type:
                window._open_boundary_conditions()
            dialog_type.assert_called_once_with(self.repository_root.resolve(), window)
            dialog_type.return_value.exec.assert_called_once()
        finally:
            window.close()

    def test_mesh_domain_uses_grouped_source_backed_knowledge_catalog(self) -> None:
        dialog = ContractDomainDialog(self.repository_root, "mesh")
        try:
            self.assertIsNotNone(dialog.search_edit)
            names = [dialog.tabs.tabText(i) for i in range(dialog.tabs.count())]
            for name in ("Overview", "Principle", "Reference", "Architecture",
                         "Implementation", "Code", "Documentation",
                         "Verification / Evidence", "Mesh Knowledge"):
                self.assertIn(name, names)
            ids = {
                dialog.contract_list.item(i).data(Qt.ItemDataRole.UserRole)
                for i in range(dialog.contract_list.count())
                if dialog.contract_list.item(i).data(Qt.ItemDataRole.UserRole)
            }
            self.assertTrue({"mesh/core-concepts", "mesh/unstructured-cgns-writer", "mesh/gmsh", "mesh/plot3d", "mesh/cgns"}.issubset(ids))
            headers = [
                dialog.contract_list.item(i).text()
                for i in range(dialog.contract_list.count())
                if dialog.contract_list.item(i).data(Qt.ItemDataRole.UserRole) is None
            ]
            self.assertTrue(any(item.startswith("Mesh Core Concepts") for item in headers))
            self.assertTrue(any(item.startswith("Interchange Formats") for item in headers))
            self.assertTrue(any(item.startswith("Mesh Generation") for item in headers))
            self.assertIn("mesh/stl-unit-sphere-to-gmsh", ids)
            sphere_row = next(
                i for i in range(dialog.contract_list.count())
                if dialog.contract_list.item(i).data(Qt.ItemDataRole.UserRole)
                == "mesh/stl-unit-sphere-to-gmsh"
            )
            dialog.contract_list.setCurrentRow(sphere_row)
            sphere_overview = dialog.overview_view.toPlainText()
            self.assertIn("unit-sphere", sphere_overview)
            self.assertIn("partially_verified", sphere_overview)
            self.assertIn("generate_volume_mesh.py", sphere_overview)
            self.assertIn("--mesh-size-min 0.10 --mesh-size-max 0.20", sphere_overview)
            self.assertIn(
                "Geometry reconstruction and volume creation",
                dialog.documentation_view.toPlainText(),
            )
            gmsh_row = next(i for i in range(dialog.contract_list.count())
                            if dialog.contract_list.item(i).data(Qt.ItemDataRole.UserRole) == "mesh/gmsh")
            dialog.contract_list.setCurrentRow(gmsh_row)
            self.assertIn("MSH 4.1", dialog.mesh_knowledge_view.toPlainText())
            self.assertIn("Physical Groups", dialog.mesh_knowledge_view.toPlainText())
            writer_row = next(i for i in range(dialog.contract_list.count())
                               if dialog.contract_list.item(i).data(Qt.ItemDataRole.UserRole) == "mesh/unstructured-cgns-writer")
            dialog.contract_list.setCurrentRow(writer_row)
            self.assertIn("UnstructuredCgnsZoneWriter", dialog.mesh_knowledge_view.toPlainText())
            self.assertIn("Su2Grid", dialog.mesh_knowledge_view.toPlainText())
            self.assertTrue(dialog.open_mesh_topology_button.isEnabled())
            dialog.search_edit.setText("plot3d")
            filtered = {
                dialog.contract_list.item(i).data(Qt.ItemDataRole.UserRole)
                for i in range(dialog.contract_list.count())
                if dialog.contract_list.item(i).data(Qt.ItemDataRole.UserRole)
            }
            self.assertEqual(filtered, {"mesh/plot3d", "mesh/unstructured-cgns-writer"})
        finally:
            self._close_dialog(dialog)

    def test_mesh_domain_exposes_topology_and_separate_evidence(self) -> None:
        from tools.oneflow_gui.mesh_contract_dialog import MeshContractDialog

        dialog = MeshContractDialog(self.repository_root)
        try:
            tab_names = [dialog.tabs.tabText(i) for i in range(dialog.tabs.count())]
            self.assertEqual(tab_names, ["Overview", "Principle", "Reference", "Architecture", "Implementation", "Code", "Documentation", "Topology", "Verification / Evidence"])
            self.assertIn("NOT RUN", dialog.validation_view.toPlainText())
            self.assertIn("does not execute", dialog.conversion_view.toPlainText())
            self.assertIn("MeshSnapshot v1", dialog.tabs.widget(6).toPlainText())
            self.assertIn("validate_snapshot", dialog.tabs.widget(5).toPlainText())
            self.assertEqual([dialog.entity_selector.itemText(i) for i in range(dialog.entity_selector.count())], ["Nodes", "Cells", "Faces", "Groups"])
        finally:
            self._close_dialog(dialog)

    def test_mesh_domain_loads_snapshot_and_populates_topology_without_conversion(self) -> None:
        from tools.oneflow_gui.mesh_contract_dialog import MeshContractDialog

        dialog = MeshContractDialog(self.repository_root)
        try:
            fixture = self.repository_root / "tools" / "mesh_contracts" / "examples" / "square_snapshot.json"
            self.assertTrue(dialog._load_snapshot_file(fixture))
            self.assertIn("PASSED", dialog.validation_view.toPlainText())
            self.assertIn("NOT RUN", dialog.conversion_view.toPlainText())
            self.assertEqual(dialog.topology_table.rowCount(), 4)
            dialog.entity_selector.setCurrentText("Cells")
            self.assertEqual(dialog.topology_table.rowCount(), 2)
            dialog.entity_selector.setCurrentText("Faces")
            self.assertEqual(dialog.topology_table.rowCount(), 5)
            dialog.entity_selector.setCurrentText("Groups")
            self.assertEqual(dialog.topology_table.rowCount(), 2)
        finally:
            self._close_dialog(dialog)

    def test_parameter_domain_lists_source_backed_parameter_contracts(self) -> None:
        dialog = ContractDomainDialog(self.repository_root, "parameter")
        try:
            contract_ids = {
                dialog.contract_list.item(index).data(Qt.ItemDataRole.UserRole)
                for index in range(dialog.contract_list.count())
            }
            self.assertTrue(
                {
                    "parameter/time_integral",
                    "parameter/rk_stage",
                    "parameter/mach_ref",
                }.issubset(contract_ids)
            )
            dialog.contract_list.setCurrentRow(
                next(
                    index
                    for index in range(dialog.contract_list.count())
                    if dialog.contract_list.item(index).data(256)
                    == "parameter/rk_stage"
                )
            )
            self.assertIn("parameter/rk_stage", dialog.heading.text())
            self.assertIn(
                "time_integral_rk_stage_weight",
                dialog.documentation_view.toPlainText(),
            )
            self.assertIn(
                "codes/global/src/Ctrl.cpp",
                [dialog.implementation_file_list.item(i).text()
                 for i in range(dialog.implementation_file_list.count())],
            )
            self.assertIn("declared_not_executed", dialog.evidence_view.toPlainText())
            self.assertTrue(dialog.open_related_formula_button.isEnabled())
            with patch(
                "tools.oneflow_gui.verification_curve_dialog.VerificationCurveDialog"
            ) as formula_dialog_type:
                formula_dialog_type.return_value.select_entry.return_value = True
                dialog._open_related_formula()
            formula_dialog_type.return_value.select_entry.assert_called_once_with(
                "time_integral_rk_stage_weight"
            )
            formula_dialog_type.return_value.exec.assert_called_once()
        finally:
            self._close_dialog(dialog)

    def test_dual_time_selector_is_registered_in_parameter_domain(self) -> None:
        dialog = ContractDomainDialog(self.repository_root, "parameter")
        try:
            contract_id = "parameter/dual-time-index"
            row = next(
                index for index in range(dialog.contract_list.count())
                if dialog.contract_list.item(index).data(Qt.ItemDataRole.UserRole)
                == contract_id
            )
            dialog.contract_list.setCurrentRow(row)
            self.assertIn("idualtime", dialog.overview_view.toPlainText())
            consumer_text = dialog.runtime_consumers_view.toPlainText()
            self.assertIn("[optional]", consumer_text)
            self.assertIn('FindDataEntry("idualtime")', consumer_text)
            self.assertIn("CflIterationIndex", consumer_text)
        finally:
            self._close_dialog(dialog)

    def test_time_step_strategy_and_global_dt_have_parameter_entries(self) -> None:
        dialog = ContractDomainDialog(self.repository_root, "parameter")
        try:
            expected = {
                "parameter/time-step-strategy": "timestepModel",
                "parameter/global-time-step": "global_dt",
            }
            contract_ids = {
                dialog.contract_list.item(index).data(Qt.ItemDataRole.UserRole)
                for index in range(dialog.contract_list.count())
            }
            self.assertTrue(set(expected).issubset(contract_ids))
            for contract_id, key in expected.items():
                row = next(
                    index for index in range(dialog.contract_list.count())
                    if dialog.contract_list.item(index).data(Qt.ItemDataRole.UserRole)
                    == contract_id
                )
                dialog.contract_list.setCurrentRow(row)
                self.assertIn(key, dialog.overview_view.toPlainText())
        finally:
            self._close_dialog(dialog)

    def test_mach_parameter_exposes_formula_symbols_aliases_and_latex(self) -> None:
        dialog = ContractDomainDialog(self.repository_root, "parameter")
        try:
            mach_row = next(
                index for index in range(dialog.contract_list.count())
                if dialog.contract_list.item(index).data(Qt.ItemDataRole.UserRole)
                == "parameter/mach_ref"
            )
            dialog.contract_list.setCurrentRow(mach_row)
            self.assertEqual(
                dialog.tabs.tabText(dialog.tabs.indexOf(dialog.parameter_formula_page)),
                "Formula",
            )
            tab_names = [
                dialog.tabs.tabText(index) for index in range(dialog.tabs.count())
            ]
            self.assertEqual(
                tab_names[:8],
                [
                    "Overview", "Principle", "Reference", "Architecture",
                    "Implementation", "Code", "Documentation",
                    "Verification / Evidence",
                ],
            )
            self.assertIn("Formula", tab_names)
            self.assertIn("Examples", tab_names)
            self.assertIn(
                "codes/ns/src/NsCom.cpp",
                [dialog.implementation_file_list.item(i).text()
                 for i in range(dialog.implementation_file_list.count())],
            )
            self.assertNotIn("Implementation\n--------------", dialog.overview_view.toPlainText())
            self.assertNotIn("[implemented]", dialog.contract_list.item(mach_row).text())
            self.assertTrue(dialog.zoom_in_parameter_formula_button.isEnabled())
            self.assertTrue(dialog.zoom_out_parameter_formula_button.isEnabled())
            self.assertGreaterEqual(
                dialog.parameter_formula_scroll.minimumHeight(), 300
            )
            formula_layout = dialog.parameter_formula_page.layout()
            preview_label = dialog.parameter_formula_page.findChild(
                type(dialog.parameter_formula_preview),
                "parameterFormulaPreviewLabel",
            )
            self.assertIsNotNone(preview_label)
            self.assertLess(
                formula_layout.indexOf(dialog.parameter_formula_latex),
                formula_layout.indexOf(preview_label),
            )
            self.assertLess(
                formula_layout.indexOf(preview_label),
                formula_layout.indexOf(dialog.parameter_formula_scroll),
            )
            formula_text = dialog.parameter_formula_text.toPlainText()
            latex_text = dialog.parameter_formula_latex.toPlainText()
            self.assertIn("Local Mach number", formula_text)
            self.assertIn("Free-stream / reference Mach number", formula_text)
            self.assertIn("gama_ref", formula_text)
            self.assertIn("M_{\\infty}", latex_text)
            self.assertIn("const_cp", formula_text)
            self.assertIn(r"\mathrm{const\_cp}", latex_text)
            example_text = dialog.examples_view.toPlainText()
            self.assertIn("Reference-state scaling example", example_text)
            self.assertIn("mach_ref = 0.5", example_text)
            self.assertIn("const_cp = 10", example_text)
            self.assertIn("does not establish downstream physical accuracy", example_text)
            self.assertTrue(dialog.render_parameter_formula_button.isEnabled())
            self.assertTrue(dialog.copy_parameter_formula_button.isEnabled())

            dialog.search_edit.setText("Ma_ref")
            visible_ids = {
                dialog.contract_list.item(index).data(Qt.ItemDataRole.UserRole)
                for index in range(dialog.contract_list.count())
                if dialog.contract_list.item(index).data(Qt.ItemDataRole.UserRole)
            }
            self.assertEqual(visible_ids, {"parameter/mach_ref"})
        finally:
            self._close_dialog(dialog)

    def test_parameter_runtime_consumer_tab_shows_audited_read_and_behavior(self) -> None:
        dialog = ContractDomainDialog(self.repository_root, "parameter")
        try:
            row = next(
                index for index in range(dialog.contract_list.count())
                if dialog.contract_list.item(index).data(Qt.ItemDataRole.UserRole)
                == "parameter/rk_stage"
            )
            dialog.contract_list.setCurrentRow(row)
            tab_names = [
                dialog.tabs.tabText(index) for index in range(dialog.tabs.count())
            ]
            self.assertIn("Runtime Consumers", tab_names)
            consumer_text = dialog.runtime_consumers_view.toPlainText()
            self.assertIn("Audited read sites: 4", consumer_text)
            self.assertIn("Ctrl::Init", consumer_text)
            self.assertIn('GetDataValue<int>("rk_stage")', consumer_text)
            self.assertIn("1 / (stage + 1)", consumer_text)
            self.assertIn("references resolved", consumer_text)
            self.assertIn("does not prove that a run entered the path", consumer_text)
            implementation_paths = {
                dialog.implementation_file_list.item(index).data(Qt.ItemDataRole.UserRole)
                for index in range(dialog.implementation_file_list.count())
            }
            self.assertIn("codes/global/src/Ctrl.cpp", implementation_paths)
            self.assertIn("codes/solver/src/TimeIntegral.cpp", implementation_paths)
        finally:
            self._close_dialog(dialog)

    def test_open_sources_includes_audited_parameter_consumer_paths(self) -> None:
        dialog = ContractDomainDialog(self.repository_root, "parameter")
        try:
            row = next(
                index for index in range(dialog.contract_list.count())
                if dialog.contract_list.item(index).data(Qt.ItemDataRole.UserRole)
                == "parameter/rk_stage"
            )
            dialog.contract_list.setCurrentRow(row)
            self.assertTrue(dialog.open_source_button.isEnabled())
            with patch(
                "tools.oneflow_gui.contract_workbench_dialog.RepositoryFileSelectionDialog"
            ) as selection_type:
                selection = selection_type.return_value
                selection.exec.return_value = 1
                selection.selected_paths = ("codes/solver/src/TimeIntegral.cpp",)
                with patch(
                    "tools.oneflow_gui.contract_workbench_dialog.ApplicationSettings.load",
                    return_value=Mock(source_editor="vscode"),
                ), patch(
                    "tools.oneflow_gui.contract_workbench_dialog.open_source_files"
                ) as open_files:
                    dialog._open_sources()
                available_paths = selection_type.call_args.args[0]
            self.assertIn("codes/global/src/Ctrl.cpp", available_paths)
            self.assertIn("codes/solver/src/TimeIntegral.cpp", available_paths)
            open_files.assert_called_once_with(
                "vscode",
                ((self.repository_root / "codes/solver/src/TimeIntegral.cpp").resolve(),),
                working_directory=self.repository_root,
            )
        finally:
            self._close_dialog(dialog)

    def test_hyphenated_parameter_contract_uses_explicit_runtime_key(self) -> None:
        dialog = ContractDomainDialog(self.repository_root, "parameter")
        try:
            row = next(
                index for index in range(dialog.contract_list.count())
                if dialog.contract_list.item(index).data(Qt.ItemDataRole.UserRole)
                == "parameter/max-steps"
            )
            dialog.contract_list.setCurrentRow(row)
            consumer_text = dialog.runtime_consumers_view.toPlainText()
            self.assertIn("Parameter: maxSteps", consumer_text)
            self.assertIn("Iteration::Init", consumer_text)
            self.assertIn('GetDataValue<int>("maxSteps")', consumer_text)
        finally:
            self._close_dialog(dialog)

    def test_turbulence_parameters_are_registered_in_parameter_contract_workbench(self):
        dialog = ContractDomainDialog(self.repository_root, "parameter")
        try:
            expected = {
                "parameter/turb_cfl_ratio": ("Parameter: turb_cfl_ratio", "UTurbSpectrum::CalcUnsteadySpectrum"),
                "parameter/rprod": ("Parameter: rprod", "SaLimitedDiffusion"),
                "parameter/inflow_intensity": ("Parameter: inflow_intensity", "TurbCom::InitInflow"),
                "parameter/inflow_viscosity": ("Parameter: inflow_viscosity", "TurbCom::InitInflow"),
            }
            for contract_id, expected_text in expected.items():
                with self.subTest(contract=contract_id):
                    row = next(
                        index for index in range(dialog.contract_list.count())
                        if dialog.contract_list.item(index).data(Qt.ItemDataRole.UserRole) == contract_id
                    )
                    dialog.contract_list.setCurrentRow(row)
                    consumer_text = dialog.runtime_consumers_view.toPlainText()
                    self.assertIn(expected_text[0], consumer_text)
                    self.assertIn(expected_text[1], consumer_text)
                    self.assertTrue(dialog.implementation_file_list.count())
                    self.assertTrue(dialog.implementation_view.toPlainText().strip())

            max_vis_row = next(
                index for index in range(dialog.contract_list.count())
                if dialog.contract_list.item(index).data(Qt.ItemDataRole.UserRole) == "parameter/max_vis_ratio"
            )
            dialog.contract_list.setCurrentRow(max_vis_row)
            self.assertIn("Parameter: max_vis_ratio", dialog.runtime_consumers_view.toPlainText())
            self.assertIn("downstream numerical use", dialog.runtime_consumers_view.toPlainText())
        finally:
            self._close_dialog(dialog)

    def test_max_time_parameter_shows_audited_runtime_consumer(self) -> None:
        dialog = ContractDomainDialog(self.repository_root, "parameter")
        try:
            row = next(
                index for index in range(dialog.contract_list.count())
                if dialog.contract_list.item(index).data(Qt.ItemDataRole.UserRole)
                == "parameter/max-time"
            )
            dialog.contract_list.setCurrentRow(row)
            consumer_text = dialog.runtime_consumers_view.toPlainText()
            self.assertIn("Parameter: maxTime", consumer_text)
            self.assertIn("Ctrl::Init", consumer_text)
            self.assertIn('GetDataValue<Real>("maxTime")', consumer_text)
            self.assertIn("SimuIterState::Running", consumer_text)
            self.assertIn("references resolved", consumer_text)
            implementation_paths = {
                dialog.implementation_file_list.item(index).data(Qt.ItemDataRole.UserRole)
                for index in range(dialog.implementation_file_list.count())
            }
            self.assertIn("codes/global/src/Ctrl.cpp", implementation_paths)
            self.assertIn("codes/global/src/Iteration.cpp", implementation_paths)
        finally:
            self._close_dialog(dialog)

    def test_parameter_workbench_initially_previews_first_implementation_file(self) -> None:
        dialog = ContractDomainDialog(self.repository_root, "parameter")
        try:
            first_item = dialog.implementation_file_list.item(0)
            self.assertIsNotNone(first_item)
            first_path = first_item.data(Qt.ItemDataRole.UserRole)
            self.assertEqual(dialog.implementation_file_list.currentRow(), 0)
            self.assertIn(first_path, dialog.implementation_source_label.text())
            self.assertTrue(dialog.implementation_view.toPlainText().strip())
            self.assertNotIn(
                "Select a source file",
                dialog.implementation_view.toPlainText(),
            )
            source_lines = (self.repository_root / first_path).read_text(
                encoding="utf-8"
            ).splitlines()
            preview = dialog.implementation_view.toPlainText()
            self.assertIn(f"{1:>5}  {source_lines[0]}", preview)
            self.assertNotIn(first_path, preview)
        finally:
            self._close_dialog(dialog)

    def test_implementation_file_selection_shows_bounded_source_excerpt(self) -> None:
        dialog = ContractDomainDialog(self.repository_root, "parameter")
        try:
            cfl_row = next(
                index for index in range(dialog.contract_list.count())
                if dialog.contract_list.item(index).data(Qt.ItemDataRole.UserRole)
                == "parameter/cfl-ramp"
            )
            dialog.contract_list.setCurrentRow(cfl_row)
            paths = [
                dialog.implementation_file_list.item(index).data(Qt.ItemDataRole.UserRole)
                for index in range(dialog.implementation_file_list.count())
            ]
            self.assertIn("codes/ns/src/TimeStepPolicy.cpp", paths)
            policy_row = paths.index("codes/ns/src/TimeStepPolicy.cpp")
            dialog.implementation_file_list.setCurrentRow(policy_row)
            preview = dialog.implementation_view.toPlainText()
            self.assertIn("CflAtIteration", preview)
            self.assertIn("Lines 1-", dialog.implementation_source_label.text())
            self.assertLessEqual(len(preview.splitlines()), 80)

            timestep_row = paths.index("codes/ns/src/TimeStep.cpp")
            dialog.implementation_file_list.setCurrentRow(timestep_row)
            self.assertTrue(dialog.next_implementation_chunk_button.isEnabled())
            dialog.next_implementation_chunk_button.click()
            self.assertIn("Lines 81-", dialog.implementation_source_label.text())
            self.assertIn("81  ", dialog.implementation_view.toPlainText())
            dialog.previous_implementation_chunk_button.click()
            self.assertIn("Lines 1-", dialog.implementation_source_label.text())
        finally:
            self._close_dialog(dialog)

    def test_parameter_contracts_are_grouped_and_searchable(self) -> None:
        dialog = ContractDomainDialog(self.repository_root, "parameter")
        try:
            self.assertIsNotNone(dialog.search_edit)
            headers = [
                dialog.contract_list.item(index).text()
                for index in range(dialog.contract_list.count())
                if dialog.contract_list.item(index).data(Qt.ItemDataRole.UserRole) is None
            ]
            self.assertIn("Run Control  (6)", headers)
            self.assertIn("Time stepping  (7)", headers)
            self.assertIn("Time Integration  (2)", headers)
            self.assertIn("Compressible Flow  (1)", headers)
            self.assertIn("Turbulence  (22)", headers)
            self.assertIn("Turbulence Inflow Conditions  (2)", headers)

            dialog.search_edit.setText("turb_cfl_ratio")
            visible_ids = {
                dialog.contract_list.item(index).data(Qt.ItemDataRole.UserRole)
                for index in range(dialog.contract_list.count())
                if dialog.contract_list.item(index).data(Qt.ItemDataRole.UserRole)
            }
            self.assertEqual(visible_ids, {"parameter/turb_cfl_ratio"})
            dialog.search_edit.setText("mach_ref")
            visible_ids = {
                dialog.contract_list.item(index).data(Qt.ItemDataRole.UserRole)
                for index in range(dialog.contract_list.count())
                if dialog.contract_list.item(index).data(Qt.ItemDataRole.UserRole)
            }
            self.assertEqual(visible_ids, {"parameter/mach_ref"})
            dialog.search_edit.setText("Maximum iteration steps")
            visible_ids = {
                dialog.contract_list.item(index).data(Qt.ItemDataRole.UserRole)
                for index in range(dialog.contract_list.count())
                if dialog.contract_list.item(index).data(Qt.ItemDataRole.UserRole)
            }
            self.assertEqual(visible_ids, {"parameter/max-steps"})
            dialog.search_edit.setText("Maximum simulation time")
            visible_ids = {
                dialog.contract_list.item(index).data(Qt.ItemDataRole.UserRole)
                for index in range(dialog.contract_list.count())
                if dialog.contract_list.item(index).data(Qt.ItemDataRole.UserRole)
            }
            self.assertEqual(visible_ids, {"parameter/max-time"})
            dialog.search_edit.setText("idualtime")
            visible_ids = {
                dialog.contract_list.item(index).data(Qt.ItemDataRole.UserRole)
                for index in range(dialog.contract_list.count())
                if dialog.contract_list.item(index).data(Qt.ItemDataRole.UserRole)
            }
            self.assertEqual(
                visible_ids, {"parameter/cfl-ramp", "parameter/dual-time-index"}
            )
            dialog.search_edit.setText("timestepModel")
            visible_ids = {
                dialog.contract_list.item(index).data(Qt.ItemDataRole.UserRole)
                for index in range(dialog.contract_list.count())
                if dialog.contract_list.item(index).data(Qt.ItemDataRole.UserRole)
            }
            self.assertEqual(
                visible_ids, {"parameter/cfl-ramp", "parameter/time-step-strategy", "parameter/turb_cfl_ratio"}
            )
            dialog.search_edit.setText("global_dt")
            visible_ids = {
                dialog.contract_list.item(index).data(Qt.ItemDataRole.UserRole)
                for index in range(dialog.contract_list.count())
                if dialog.contract_list.item(index).data(Qt.ItemDataRole.UserRole)
            }
            self.assertEqual(
                visible_ids, {"parameter/cfl-ramp", "parameter/global-time-step"}
            )
            dialog.search_edit.setText("maxTime")
            visible_ids = {
                dialog.contract_list.item(index).data(Qt.ItemDataRole.UserRole)
                for index in range(dialog.contract_list.count())
                if dialog.contract_list.item(index).data(Qt.ItemDataRole.UserRole)
            }
            self.assertEqual(
                visible_ids, {"parameter/max-steps", "parameter/max-time"}
            )
            dialog.search_edit.setText("NsCom.cpp")
            visible_ids = {
                dialog.contract_list.item(index).data(Qt.ItemDataRole.UserRole)
                for index in range(dialog.contract_list.count())
                if dialog.contract_list.item(index).data(Qt.ItemDataRole.UserRole)
            }
            self.assertEqual(
                visible_ids, {"parameter/mach_ref", "parameter/cfl-ramp", "parameter/time-step-strategy"}
            )
            dialog.search_edit.clear()
            visible_ids = {
                dialog.contract_list.item(index).data(Qt.ItemDataRole.UserRole)
                for index in range(dialog.contract_list.count())
                if dialog.contract_list.item(index).data(Qt.ItemDataRole.UserRole)
            }
            expected_ids = {summary.id for summary in dialog._summaries}
            self.assertEqual(visible_ids, expected_ids)
            self.assertIn("parameter/gama-ref", visible_ids)
        finally:
            self._close_dialog(dialog)

    def test_case_domain_displays_typed_case_setup_tab(self) -> None:
        dialog = ContractDomainDialog(self.repository_root, "case")
        try:
            self.assertGreaterEqual(dialog.contract_list.count(), 1)
            self.assertEqual(dialog.tabs.tabText(dialog.tabs.count() - 1), "Case Setup")
            self.assertIn("SLAU2", dialog.case_view.toPlainText())
            self.assertIn("Output absolute tolerance: 1e-08", dialog.case_view.toPlainText())
            self.assertIn("Residual relative tolerance: 0", dialog.case_view.toPlainText())
            self.assertIn("Residual NaN policy: reject", dialog.case_view.toPlainText())
            self.assertIn("Blasius", dialog.case_view.toPlainText())
            case_text = dialog.case_view.toPlainText()
            self.assertIn(
                "Blasius analytical reference - skin-friction coefficient (cf)",
                case_text,
            )
            self.assertIn(
                "Blasius analytical reference - streamwise velocity profile (u)",
                case_text,
            )
            self.assertIn(
                "Blasius analytical reference - wall-normal velocity profile (v)",
                case_text,
            )
            self.assertIsNotNone(dialog.open_case_directory_button)
            self.assertIsNotNone(dialog.open_case_references_button)
            desktop_services = Mock()
            with patch(
                "tools.oneflow_gui.contract_workbench_dialog.QDesktopServices",
                desktop_services,
            ):
                dialog._open_case_directory()
            expected_directory = (
                self.repository_root / "test/cfd/plateuns2dslau2"
            ).resolve()
            desktop_services.openUrl.assert_called_once()
            self.assertEqual(
                Path(
                    desktop_services.openUrl.call_args.args[0].toLocalFile()
                ).resolve(),
                expected_directory,
            )
            selected_references = (
                "test/suites/cpu-serial.txt",
                "test/baselines/residual-baseline.json",
                "test/cfd/plateuns2dslau2/results/cf.blasius",
                "test/cfd/plateuns2dslau2/results/u.blasius",
                "test/cfd/plateuns2dslau2/results/v.blasius",
            )
            with patch(
                "tools.oneflow_gui.contract_workbench_dialog.RepositoryFileSelectionDialog"
            ) as selection_type:
                selection = selection_type.return_value
                selection.exec.return_value = 1
                selection.selected_paths = selected_references
                with patch(
                    "tools.oneflow_gui.contract_workbench_dialog.ApplicationSettings.load",
                    return_value=Mock(source_editor="vscode"),
                ), patch(
                    "tools.oneflow_gui.contract_workbench_dialog.open_source_files"
                ) as open_files:
                    dialog._open_case_references()
            open_files.assert_called_once_with(
                "vscode",
                tuple((self.repository_root / item).resolve() for item in selected_references),
                working_directory=self.repository_root,
            )
        finally:
            self._close_dialog(dialog)

    def test_workflow_domain_displays_typed_graph_and_definition_navigation(self) -> None:
        dialog = ContractDomainDialog(self.repository_root, "workflow")
        try:
            contract_index = next(
                index
                for index, summary in enumerate(dialog._summaries)
                if summary.id == "workflow/rae2822-grid-to-solver"
            )
            dialog.contract_list.setCurrentRow(contract_index)
            self.assertEqual(
                dialog.tabs.tabText(dialog.tabs.count() - 1), "Workflow Graph"
            )
            graph_text = dialog.workflow_view.toPlainText()
            self.assertIn("rae2822-grid-to-solver", graph_text)
            self.assertIn(
                "Produces: rae2822_grid -> results/rae2822_2d.ofl", graph_text
            )
            self.assertIn(
                "Consumes: rae2822_grid -> gridFileName in script/cfd.txt",
                graph_text,
            )
            self.assertIn("Depends on: rae2822grid", graph_text)
            self.assertIsNotNone(dialog.open_workflow_definition_button)
            self.assertTrue(dialog.open_workflow_definition_button.isEnabled())
            self.assertIsNotNone(dialog.open_workflow_runner_button)
            self.assertTrue(dialog.open_workflow_runner_button.isEnabled())
            self.assertTrue(dialog.open_tests_button.isEnabled())

            definition_path = "tools/oneflow_gui/examples/rae2822_multicase.json"
            with patch(
                "tools.oneflow_gui.contract_workbench_dialog.RepositoryFileSelectionDialog"
            ) as selection_type:
                selection = selection_type.return_value
                selection.exec.return_value = 1
                selection.selected_paths = (definition_path,)
                with patch(
                    "tools.oneflow_gui.contract_workbench_dialog.ApplicationSettings.load",
                    return_value=Mock(source_editor="vscode"),
                ), patch(
                    "tools.oneflow_gui.contract_workbench_dialog.open_source_files"
                ) as open_files:
                    dialog._open_workflow_definition()
            open_files.assert_called_once_with(
                "vscode",
                ((self.repository_root / definition_path).resolve(),),
                working_directory=self.repository_root,
            )
        finally:
            self._close_dialog(dialog)

    def test_workflow_runner_receives_explicit_contract_link(self) -> None:
        dialog = ContractDomainDialog(self.repository_root, "workflow")
        try:
            contract_index = next(
                index for index, summary in enumerate(dialog._summaries)
                if summary.id == "workflow/rae2822-grid-to-solver"
            )
            dialog.contract_list.setCurrentRow(contract_index)
            with patch("tools.oneflow_gui.workflow_dialog.WorkflowDialog") as runner_type:
                runner_type.return_value.exec.return_value = 0
                dialog._run_workflow()
            runner_type.assert_called_once()
            args, kwargs = runner_type.call_args
            self.assertEqual(args[0], self.repository_root)
            self.assertEqual(kwargs["contract_ids"], ("workflow/rae2822-grid-to-solver",))
            self.assertEqual(kwargs["initial_workflow"].workflow_id, "rae2822-grid-to-solver")
            self.assertEqual(kwargs["initial_workflow"].steps[0]["type"], "case_graph")
        finally:
            self._close_dialog(dialog)

    def test_case_domain_exposes_case_runner_action(self) -> None:
        dialog = ContractDomainDialog(self.repository_root, "case")
        try:
            contract_index = next(
                index
                for index, summary in enumerate(dialog._summaries)
                if summary.id == "case/laminar-flat-plate-slau2"
            )
            dialog.contract_list.setCurrentRow(contract_index)
            self.assertIsNotNone(dialog.open_case_runner_button)
            self.assertTrue(dialog.open_case_runner_button.isEnabled())
        finally:
            self._close_dialog(dialog)

    def test_case_runner_receives_explicit_contract_link(self) -> None:
        dialog = ContractDomainDialog(self.repository_root, "case")
        try:
            contract_index = next(
                index
                for index, summary in enumerate(dialog._summaries)
                if summary.id == "case/laminar-flat-plate-slau2"
            )
            dialog.contract_list.setCurrentRow(contract_index)
            with patch(
                "tools.oneflow_gui.case_contract_run_dialog.CaseContractRunDialog"
            ) as runner_type:
                runner_type.return_value.exec.return_value = 0
                dialog._run_case()
            runner_type.assert_called_once()
            _args, kwargs = runner_type.call_args
            self.assertEqual(kwargs["contract_ids"], ("case/laminar-flat-plate-slau2",))
            self.assertEqual(kwargs["contract_id"], "case/laminar-flat-plate-slau2")
            self.assertEqual(kwargs["case_path"], "test/cfd/plateuns2dslau2")
            self.assertIn("cpu-serial", kwargs["suite"])
        finally:
            self._close_dialog(dialog)

    def test_runtime_verification_shows_resolution_separately_from_declaration(self) -> None:
        dialog = ContractDomainDialog(self.repository_root, "runtime")
        try:
            contract_index = next(
                index
                for index, summary in enumerate(dialog._summaries)
                if summary.id == "runtime/process-lifecycle"
            )
            dialog.contract_list.setCurrentRow(contract_index)
            evidence_text = dialog.evidence_view.toPlainText()
            self.assertIn("[RESOLVED] google_test:", evidence_text)
            self.assertIn("Declaration: linked_not_executed", evidence_text)
            self.assertIn("Resolved file:", evidence_text)
            self.assertIn(
                "Build target: simu_imp_case_lifecycle_integration_test",
                evidence_text,
            )
            self.assertIn("CMake source mapping: target_resolved", evidence_text)
            self.assertIn("CTest discovery declaration: declared", evidence_text)
            self.assertIn("CTest discovery mode: PRE_TEST", evidence_text)
        finally:
            self._close_dialog(dialog)

    def test_gui_process_contract_displays_python_test_declarations(self) -> None:
        dialog = ContractDomainDialog(self.repository_root, "runtime")
        try:
            contract_index = next(
                index
                for index, summary in enumerate(dialog._summaries)
                if summary.id == "runtime/gui-process-execution"
            )
            dialog.contract_list.setCurrentRow(contract_index)
            evidence_text = dialog.evidence_view.toPlainText()
            self.assertIn("[RESOLVED] python_test:", evidence_text)
            self.assertIn(
                "test-id:runtime/gui-process-execution/process-control-wait",
                evidence_text,
            )
            self.assertIn("Declaration: linked_not_executed", evidence_text)
            self.assertIn("Resolved file:", evidence_text)
        finally:
            self._close_dialog(dialog)

    def test_gui_process_contract_exposes_implementation_sources(self) -> None:
        dialog = ContractDomainDialog(self.repository_root, "runtime")
        try:
            contract_index = next(
                index
                for index, summary in enumerate(dialog._summaries)
                if summary.id == "runtime/gui-process-execution"
            )
            dialog.contract_list.setCurrentRow(contract_index)
            implementation_paths = [
                dialog.implementation_file_list.item(index).text()
                for index in range(dialog.implementation_file_list.count())
            ]
            self.assertIn("tools/oneflow_gui/process_control.py", implementation_paths)
            self.assertIn("tools/oneflow_gui/process_execution.py", implementation_paths)
            self.assertIn("tools/oneflow_gui/background_task_host.py", implementation_paths)
            self.assertIn("tools/oneflow_gui/test_process_execution.py", implementation_paths)
            self.assertFalse(dialog.open_source_button.isHidden())
            self.assertEqual(
                dialog.open_actions_layout.indexOf(dialog.open_source_button), 0
            )
            self.assertLess(
                dialog.open_actions_layout.indexOf(dialog.open_source_button),
                dialog.open_actions_layout.indexOf(dialog.open_docs_button),
            )
            self.assertLess(
                dialog.open_actions_layout.indexOf(dialog.open_docs_button),
                dialog.open_actions_layout.indexOf(dialog.open_tests_button),
            )
            self.assertEqual(dialog.open_source_button.text(), "Open source files...")
            self.assertTrue(dialog.open_source_button.isEnabled())
        finally:
            self._close_dialog(dialog)

    def test_file_selection_supports_single_multiple_and_select_all(self) -> None:
        from tools.oneflow_gui.contract_workbench_dialog import (
            RepositoryFileSelectionDialog,
        )

        dialog = RepositoryFileSelectionDialog(
            ("src/one.cpp", "src/two.cpp", "src/three.cpp")
        )
        try:
            dialog.file_list.item(1).setSelected(True)
            self.assertEqual(
                [item.text() for item in dialog.file_list.selectedItems()],
                ["src/two.cpp"],
            )
            dialog.file_list.item(2).setSelected(True)
            self.assertEqual(
                {item.text() for item in dialog.file_list.selectedItems()},
                {"src/two.cpp", "src/three.cpp"},
            )
            dialog.file_list.clearSelection()
            select_all = next(
                button
                for button in dialog.findChildren(type(dialog.open_button))
                if button.text() == "Select all"
            )
            select_all.click()
            selected = {
                item.text() for item in dialog.file_list.selectedItems()
            }
            self.assertEqual(selected, {"src/one.cpp", "src/two.cpp", "src/three.cpp"})
            dialog._accept_selection()
            self.assertEqual(
                set(dialog.selected_paths),
                {"src/one.cpp", "src/two.cpp", "src/three.cpp"},
            )
        finally:
            self._close_dialog(dialog)

    def test_open_sources_opens_only_selected_files(self) -> None:
        dialog = ContractDomainDialog(self.repository_root, "runtime")
        try:
            contract_index = next(
                index
                for index, summary in enumerate(dialog._summaries)
                if summary.id == "runtime/gui-process-execution"
            )
            dialog.contract_list.setCurrentRow(contract_index)
            with patch(
                "tools.oneflow_gui.contract_workbench_dialog.RepositoryFileSelectionDialog"
            ) as selection_type:
                selection = selection_type.return_value
                selection.exec.return_value = 1
                selection.selected_paths = ("tools/oneflow_gui/process_control.py",)
                with patch("tools.oneflow_gui.contract_workbench_dialog.ApplicationSettings.load",
                           return_value=Mock(source_editor="vscode")), patch(
                    "tools.oneflow_gui.contract_workbench_dialog.open_source_files"
                ) as open_files:
                    dialog._open_sources()
            open_files.assert_called_once_with("vscode",
                ((self.repository_root / "tools/oneflow_gui/process_control.py").resolve(),),
                working_directory=self.repository_root)
        finally:
            self._close_dialog(dialog)

    def test_open_paths_reports_editor_launch_failures(self) -> None:
        dialog = ContractDomainDialog(self.repository_root, "runtime")
        try:
            with patch(
                "tools.oneflow_gui.contract_workbench_dialog.RepositoryFileSelectionDialog"
            ) as selection_type:
                selection = selection_type.return_value
                selection.exec.return_value = 1
                selection.selected_paths = ("tools/oneflow_gui/process_control.py",)
                with patch("tools.oneflow_gui.contract_workbench_dialog.ApplicationSettings.load",
                           return_value=Mock(source_editor="vscode")), patch(
                    "tools.oneflow_gui.contract_workbench_dialog.open_source_files",
                    side_effect=OSError("VS Code executable was not found."),
                ), patch(
                    "tools.oneflow_gui.contract_workbench_dialog.QMessageBox.warning"
                ) as warning:
                    dialog._open_paths(
                        ("tools/oneflow_gui/process_control.py",), "Implementation"
                    )
            warning.assert_called_once()
            self.assertIn("VS Code executable was not found", warning.call_args.args[2])
        finally:
            self._close_dialog(dialog)

    def test_open_declared_python_test_sources_from_verification(self) -> None:
        dialog = ContractDomainDialog(self.repository_root, "runtime")
        try:
            contract_index = next(
                index
                for index, summary in enumerate(dialog._summaries)
                if summary.id == "runtime/gui-process-execution"
            )
            dialog.contract_list.setCurrentRow(contract_index)
            self.assertTrue(dialog.open_tests_button.isEnabled())
            expected_paths = (
                "tools/oneflow_gui/test_process_control.py",
                "tools/oneflow_gui/test_runner_process.py",
                "tools/oneflow_gui/test_workflow_process.py",
            )
            with patch(
                "tools.oneflow_gui.contract_workbench_dialog.RepositoryFileSelectionDialog"
            ) as selection_type:
                selection = selection_type.return_value
                selection.exec.return_value = 1
                selection.selected_paths = expected_paths
                with patch(
                    "tools.oneflow_gui.contract_workbench_dialog.ApplicationSettings.load",
                    return_value=Mock(source_editor="vs2026"),
                ), patch(
                    "tools.oneflow_gui.contract_workbench_dialog.open_source_files"
                ) as open_files:
                    dialog.open_tests_button.click()
            open_files.assert_called_once_with(
                "vs2026",
                tuple((self.repository_root / item).resolve() for item in expected_paths),
                working_directory=self.repository_root,
            )
        finally:
            self._close_dialog(dialog)

    def test_execution_history_separates_explicit_links_from_unlinked_runs(self) -> None:
        with tempfile.TemporaryDirectory() as temporary:
            store_path = Path(temporary) / "execution-records.jsonl"
            store = ExecutionRecordStore(store_path)
            common = {
                "test_id": "unittest:sample",
                "framework": "unittest",
                "test_name": "SampleTest.test_contract",
                "source_path": "tools/sample_test.py",
                "command": ("python", "-m", "unittest", "tools.sample_test"),
                "outcome": "passed",
                "started_at": "2026-11-02T01:00:00+08:00",
                "finished_at": "2026-11-02T01:00:01+08:00",
                "exit_code": 0,
                "branch": "hexin",
            }
            store.append(
                ExecutionRecord(
                    **common,
                    commit="current-sha",
                    contract_ids=("runtime/gui-process-execution",),
                    artifacts=(ExecutionArtifact("log", ".oneflow/logs/run.log"),),
                )
            )
            store.append(
                ExecutionRecord(
                    **{
                        **common,
                        "test_id": "unittest:unlinked",
                        "test_name": "SampleTest.test_unlinked",
                    },
                    commit="old-sha",
                    contract_ids=(),
                )
            )
            dialog = ContractDomainDialog(
                self.repository_root,
                "runtime",
                execution_records_path=store_path,
                current_commit="current-sha",
            )
            try:
                index = next(
                    index
                    for index, summary in enumerate(dialog._summaries)
                    if summary.id == "runtime/gui-process-execution"
                )
                dialog.contract_list.setCurrentRow(index)
                text = dialog.evidence_view.toPlainText()
                linked_section = text.split("Linked executions", 1)[1].split(
                    "Recent unlinked executions", 1
                )[0]
                unlinked_section = text.split(
                    "Recent unlinked executions", 1
                )[1]
                self.assertIn("SampleTest.test_contract", linked_section)
                self.assertIn("CURRENT", linked_section)
                self.assertIn(".oneflow/logs/run.log", linked_section)
                self.assertIn("Contract Verification Status", text)
                self.assertIn("Declared status:", text)
                self.assertIn("Execution status:", text)
                self.assertNotIn("unlinked", linked_section)
                self.assertIn("SampleTest.test_unlinked", unlinked_section)
                self.assertIn("STALE", unlinked_section)
                self.assertIn("not attributed to this contract", text)
            finally:
                self._close_dialog(dialog)

    def test_execution_history_groups_workflow_steps_by_invocation(self) -> None:
        with tempfile.TemporaryDirectory() as temporary:
            store = ExecutionRecordStore(Path(temporary) / "execution-records.jsonl")
            common = {
                "framework": "workflow",
                "source_path": "tools/oneflow_gui/workflow_dialog.py",
                "command": ("python", "-m", "tools.oneflow_gui"),
                "outcome": "passed",
                "started_at": "2026-11-02T01:00:00+08:00",
                "finished_at": "2026-11-02T01:00:01+08:00",
                "exit_code": 0,
                "commit": "current-sha",
                "branch": "hexin",
                "contract_ids": ("workflow/rae2822-grid-to-solver",),
                "invocation_id": "workflow-run-42",
            }
            store.append(ExecutionRecord(
                **common, test_id="workflow:grid", test_name="Grid.run"
            ))
            store.append(ExecutionRecord(
                **common, test_id="workflow:solver", test_name="Solver.run"
            ))
            dialog = ContractDomainDialog(
                self.repository_root, "workflow",
                execution_records_path=store.path,
                current_commit="current-sha",
            )
            try:
                index = next(
                    index for index, summary in enumerate(dialog._summaries)
                    if summary.id == "workflow/rae2822-grid-to-solver"
                )
                dialog.contract_list.setCurrentRow(index)
                evidence = dialog.evidence_view.toPlainText()
                self.assertIn(
                    "Invocation group: workflow-run-42 (2 steps; PASSED)", evidence
                )
                self.assertLess(evidence.index("Grid.run"), evidence.index("Solver.run"))
            finally:
                self._close_dialog(dialog)

    def test_runtime_domain_uses_shared_contract_navigation(self) -> None:
        dialog = ContractDomainDialog(self.repository_root, "runtime")
        try:
            self.assertGreaterEqual(dialog.contract_list.count(), 1)
            tab_names = [
                dialog.tabs.tabText(index)
                for index in range(dialog.tabs.count())
            ]
            self.assertIn("Overview", tab_names)
            self.assertIn("Principle", tab_names)
            self.assertIn("Architecture", tab_names)
            self.assertIn("Implementation", tab_names)
            self.assertIn("Code", tab_names)
            self.assertIn("Verification / Evidence", tab_names)
            self.assertNotIn("Case Setup", tab_names)
            self.assertIsNone(dialog.open_case_directory_button)
            self.assertIsNone(dialog.open_case_references_button)
        finally:
            self._close_dialog(dialog)



    def test_formula_workbench_has_separate_implementation_and_examples_tabs(self) -> None:
        dialog = VerificationCurveDialog(self.repository_root)
        try:
            names = [
                dialog.tabs.tabText(index)
                for index in range(dialog.tabs.count())
            ]
            self.assertIn("Implementation", names)
            self.assertIn("Examples", names)
            self.assertIn("Code sketch", names)
            self.assertNotEqual(
                dialog.tabs.indexOf(dialog.implementation),
                dialog.tabs.indexOf(dialog.sketch_page),
            )
            self.assertTrue(dialog.select_entry("time_integral_rk_stage_weight"))
            self.assertIn(
                "codes/solver/src/TimeIntegral.cpp",
                dialog.implementation.toPlainText(),
            )
            self.assertIn("rk_stage = 4", dialog.examples.toPlainText())
            self.assertIn("not a complete Butcher tableau", dialog.examples.toPlainText())
        finally:
            self._close_dialog(dialog)

if __name__ == "__main__":
    unittest.main()
