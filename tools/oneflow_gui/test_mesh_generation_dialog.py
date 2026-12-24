"""Tests for the Mesh Generation Workbench navigation and STL command builder."""

from __future__ import annotations

import gc
import hashlib
import json
import os
import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch

os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")

from PySide6.QtCore import QEvent
from PySide6.QtWidgets import QApplication, QPushButton, QScrollArea


_QT_APPLICATION = QApplication.instance() or QApplication([])
from tools.oneflow_gui.application_settings import ApplicationSettings
from tools.oneflow_gui.user_data_paths import UserDataPaths
from grid.stl_to_gmsh.generate_volume_mesh import (
    DEFAULT_MESH_SIZE,
    DEFAULT_SPHERE_STL,
    default_output_path,
    discover_gmsh,
)

from tools.oneflow_gui import mesh_validation_dialog
from tools.oneflow_gui.mesh_generation_dialog import (
    MeshGenerationDialog,
    PipeTeeMeshDialog,
    RectangularDuctMeshDialog,
    RectangularStraightDiffuserMeshDialog,
    StlGeometryDialog,
    StlToGmshDialog,
)
from tools.oneflow_gui.generic_surface_cut_dialog import GenericSurfaceCutDialog
from tools.oneflow_gui.case_repository import select_cases_for_selection_dialog
from tools.oneflow_gui.mesh_project import (
    create_mesh_project_from_stl,
    create_mesh_project_from_template,
    load_mesh_project,
)


class MeshGenerationDialogTest(unittest.TestCase):
    def test_registered_s_bend_entry_and_incremental_stage_contract(self) -> None:
        from tools.oneflow_gui.mesh_stage_registry import (
            build_stage_generator_command, discover_mesh_stage_cases
        )
        from tools.oneflow_gui.mesh_generation_dialog import RegisteredMeshCaseDialog

        cases = discover_mesh_stage_cases(self.repository_root)
        definition = next(item for item in cases if item["id"] == "pipe_bend_s_bend_constant_diameter")
        self.assertEqual(definition["naming"]["geometry"], "pipe_bend/s_bend")
        script, arguments, output = build_stage_generator_command(
            definition, self.repository_root, Path("generated")
        )
        self.assertTrue(script.is_file())
        self.assertEqual(output, Path("generated") / definition["id"] / "s_bend.stl")
        self.assertIn("--centerline-radius", arguments)
        self.assertAlmostEqual(
            float(arguments[arguments.index("--centerline-radius") + 1]),
            5.0,
        )
        self.assertEqual(
            [stage["status"] for stage in definition["stages"]],
            ["READY", "READY", "READY", "READY", "READY"],
        )
        dialog = MeshGenerationDialog(self.repository_root)
        try:
            button = next(
                item for item in dialog.findChildren(QPushButton)
                if item.objectName() == "meshStageCase_pipe_bend_s_bend_constant_diameter"
            )
            self.assertEqual(button.text(), "S-bend Pipe (Constant Diameter)...")
            labels = [item.text() for item in dialog.findChildren(QPushButton)]
            self.assertLess(
                labels.index(button.text()), labels.index("Geometry Library...")
            )
            with patch(
                "tools.oneflow_gui.mesh_generation_dialog.RegisteredMeshCaseDialog"
            ) as case_dialog_type:
                button.click()
            case_dialog_type.assert_called_once_with(
                self.repository_root, definition, dialog
            )
            case_dialog_type.return_value.exec.assert_called_once()
            stage_dialog = RegisteredMeshCaseDialog(self.repository_root, definition, dialog)
            try:
                self.assertTrue(stage_dialog.generate_button.isEnabled())
                stage_text = stage_dialog.stage_view.toPlainText()
                self.assertIn("Gmsh volume mesh: READY", stage_text)
                self.assertIn("four comparison routes remain independently tracked", stage_text)
            finally:
                stage_dialog.close()
        finally:
            dialog.close()

    def test_rectangular_straight_diffuser_is_registered_as_config_driven_mesh_stage(self) -> None:
        from tools.oneflow_gui.mesh_stage_registry import (
            build_stage_generator_command, discover_mesh_stage_cases
        )
        from tools.oneflow_gui.mesh_generation_dialog import RegisteredMeshCaseDialog

        definition = next(
            item for item in discover_mesh_stage_cases(self.repository_root)
            if item["id"] == "variable_section_duct_rectangular_straight_diffuser"
        )
        script, arguments, output = build_stage_generator_command(
            definition, self.repository_root, Path("generated")
        )
        self.assertTrue(script.is_file())
        self.assertEqual(script.name, "rectangular_diffuser.py")
        self.assertIn("--config", arguments)
        self.assertEqual(
            Path(arguments[arguments.index("--config") + 1]).name,
            "generic.json",
        )
        self.assertNotIn("--units", arguments)
        self.assertEqual(
            output,
            Path("generated") / definition["id"] / "generic/rectangular_straight_diffuser.stl",
        )
        self.assertEqual(
            [stage["status"] for stage in definition["stages"]],
            ["READY", "IN_PROGRESS", "NOT_IMPLEMENTED", "NOT_IMPLEMENTED", "NOT_IMPLEMENTED"],
        )
        dialog = MeshGenerationDialog(self.repository_root)
        try:
            button = next(
                item for item in dialog.findChildren(QPushButton)
                if item.objectName() == "meshStageCase_variable_section_duct_rectangular_straight_diffuser"
            )
            stage_dialog = RegisteredMeshCaseDialog(self.repository_root, definition, dialog)
            try:
                self.assertTrue(stage_dialog.generate_button.isEnabled())
                self.assertIn("Four independent Gmsh volume-mesh routes: IN_PROGRESS",
                              stage_dialog.stage_view.toPlainText())
            finally:
                stage_dialog.close()
        finally:
            dialog.close()

    def test_straight_rectangular_duct_is_available_as_mesh_generation_preset(self) -> None:
        from tools.oneflow_gui.mesh_stage_registry import discover_mesh_stage_cases

        cases = discover_mesh_stage_cases(self.repository_root)
        definition = next(
            item for item in cases if item["id"] == "straight_duct_rectangular_duct"
        )
        self.assertEqual(definition["generator"]["output"], "straight_rectangular_duct.stl")
        dialog = MeshGenerationDialog(self.repository_root)
        try:
            stage_button = next(
                item for item in dialog.findChildren(QPushButton)
                if item.objectName() == "meshStageCase_straight_duct_rectangular_duct"
            )
            self.assertIn("Straight Rectangular Duct", stage_button.text())
            stl_dialog = StlToGmshDialog(self.repository_root, dialog)
            try:
                self.assertGreaterEqual(
                    stl_dialog.geometry_preset.findData("straight_duct_rectangular_duct"), 0
                )
            finally:
                stl_dialog.close()
        finally:
            dialog.close()

    def test_rectangular_duct_workbench_exposes_four_route_commands(self) -> None:
        dialog = MeshGenerationDialog(self.repository_root)
        try:
            labels = [item.text() for item in dialog.findChildren(QPushButton)]
            self.assertIn("Straight Rectangular Duct (Four Routes)...", labels)
        finally:
            dialog.close()
        with tempfile.TemporaryDirectory() as temp:
            route_dialog = RectangularDuctMeshDialog(self.repository_root)
            try:
                route_dialog.gmsh_path.setText("gmsh")
                route_dialog.case_directory.setText(temp)
                route_dialog.mesh_size.setText("0.3")
                self.assertIn("--mesh-size 0.3", route_dialog.command_view.toPlainText())
                expected = {
                    "occ_native", "occ_to_stl", "manual_stl", "generic_planar_cut"
                }
                self.assertEqual(
                    {route_dialog.route.itemData(i) for i in range(route_dialog.route.count())},
                    expected,
                )
                for route in expected:
                    route_dialog.route.setCurrentIndex(
                        route_dialog.route.findData(route)
                    )
                    arguments = route_dialog._arguments()
                    self.assertIn(
                        f"straight_duct/rectangular_duct/{route}/automatic_tetrahedra/run_case.py",
                        Path(arguments[0]).as_posix(),
                    )
                    self.assertEqual(route_dialog._case_id(),
                                     f"stl_to_gmsh_rectangular_duct_{route}")
            finally:
                route_dialog.close()

    def test_rectangular_straight_diffuser_workbench_exposes_four_configured_routes(self) -> None:
        dialog = MeshGenerationDialog(self.repository_root)
        try:
            labels = [item.text() for item in dialog.findChildren(QPushButton)]
            self.assertIn("Rectangular Straight Diffuser (Four Routes)...", labels)
        finally:
            dialog.close()
        with tempfile.TemporaryDirectory() as temp:
            route_dialog = RectangularStraightDiffuserMeshDialog(self.repository_root)
            try:
                route_dialog.gmsh_path.setText("gmsh")
                route_dialog.case_directory.setText(temp)
                route_dialog.mesh_size.setText("0.01")
                self.assertIn("--mesh-size 0.01", route_dialog.command_view.toPlainText())
                self.assertIn("--config", route_dialog._arguments())
                expected = {"occ_native", "occ_to_stl", "manual_stl", "generic_planar_cut"}
                self.assertEqual(
                    {route_dialog.route.itemData(i) for i in range(route_dialog.route.count())},
                    expected,
                )
                for route in expected:
                    route_dialog.route.setCurrentIndex(route_dialog.route.findData(route))
                    arguments = route_dialog._arguments()
                    self.assertIn(
                        f"rectangular_straight_diffuser/{route}/automatic_tetrahedra/run_case.py",
                        Path(arguments[0]).as_posix(),
                    )
                    self.assertEqual(
                        route_dialog._case_id(),
                        f"stl_to_gmsh_rectangular_straight_diffuser_{route}",
                    )
                    self.assertEqual(Path(arguments[arguments.index("--config") + 1]).name,
                                     "generic.json")
                route_dialog.config.setCurrentIndex(1)
                self.assertEqual(Path(route_dialog._arguments()[
                    route_dialog._arguments().index("--config") + 1
                ]).name, "cherry_2008_diffuser_1.json")
            finally:
                route_dialog.close()

    def test_mesh_generation_exposes_pipe_tee_routes_and_three_port_modes(self) -> None:
        dialog = MeshGenerationDialog(self.repository_root)
        try:
            buttons = [item.text() for item in dialog.findChildren(QPushButton)]
            self.assertIn("T-Junction (3-Port Internal Flow)...", buttons)
            tee = PipeTeeMeshDialog(self.repository_root, dialog)
            try:
                tee.gmsh_path.setText("gmsh")
                self.assertEqual(tee.operating_mode.currentData(), "main_left_branch_inlets")
                self.assertIn("--operating-mode main_left_branch_inlets", tee.command_view.toPlainText())
                self.assertEqual(tee.geometry_variant.text(), "Circular duct")
                self.assertEqual(tee._case_id(), "stl_to_gmsh_pipe_tee_circular_duct_occ_native")
                self.assertEqual(tee.mesh_size.text(), "0.75")
                self.assertIn("occ_native", tee.mode_description.text())
                self.assertIn("Main left port: INLET", tee.mode_description.text())
                self.assertIn("Main right port: OUTLET", tee.mode_description.text())
                self.assertIn("Vertical branch: INLET", tee.mode_description.text())
                tee.operating_mode.setCurrentIndex(tee.operating_mode.findData("main_inlets"))
                self.assertIn("Main left port: INLET", tee.mode_description.text())
                self.assertIn("Main right port: INLET", tee.mode_description.text())
                self.assertIn("Vertical branch: OUTLET", tee.mode_description.text())
                tee.operating_mode.setCurrentIndex(tee.operating_mode.findData("branch_inlet"))
                self.assertIn("--operating-mode branch_inlet", tee.command_view.toPlainText())
                self.assertIn("Main left port: OUTLET", tee.mode_description.text())
                self.assertIn("Main right port: OUTLET", tee.mode_description.text())
                self.assertIn("Vertical branch: INLET", tee.mode_description.text())
                self.assertEqual(Path(tee.case_directory.text()).name, "branch_inlet")
                tee.geometry_source.setCurrentIndex(tee.geometry_source.findData("manual_stl"))
                self.assertEqual(
                    tee._case_id(), "stl_to_gmsh_pipe_tee_circular_duct_manual_stl"
                )
                self.assertIn("/manual_stl/run_case.py", tee.command_view.toPlainText().replace("\\", "/"))
                self.assertIn("Temporary alias of OCC to STL", tee.mode_description.text())
                tee.geometry_source.setCurrentIndex(tee.geometry_source.findData("generic_planar_cut"))
                self.assertEqual(tee._case_id(), "stl_to_gmsh_pipe_tee_circular_duct_generic_planar_cut")
                self.assertIn("/generic_planar_cut/run_case.py", tee.command_view.toPlainText().replace("\\", "/"))
                self.assertIn("blind input", tee.mode_description.text())
                self.assertEqual(tee._generated_mesh_path().name, "circular_tee.msh")
                tee.geometry_source.setCurrentIndex(tee.geometry_source.findData("occ_to_stl"))
                self.assertEqual(tee.geometry_variant.text(), "Circular duct")
                self.assertIn("occ_to_stl", tee.mode_description.text())
                tee.geometry_variant_selector.setCurrentIndex(
                    tee.geometry_variant_selector.findData("square_duct")
                )
                tee.geometry_source.setCurrentIndex(
                    tee.geometry_source.findData("occ_native")
                )
                self.assertEqual(tee.geometry_variant.text(), "Square duct")
                self.assertIn("occ_native", tee.mode_description.text())
                self.assertEqual(
                    tee._case_id(), "stl_to_gmsh_pipe_tee_square_duct_occ_native"
                )
                self.assertIn("--meshing-route direct_occ", tee.command_view.toPlainText())
                tee.geometry_source.setCurrentIndex(tee.geometry_source.findData("occ_to_stl"))
                self.assertEqual(
                    tee._case_id(), "stl_to_gmsh_pipe_tee_square_duct_occ_to_stl"
                )
                self.assertIn("run_square_tee_occ_to_stl_case.py", tee.command_view.toPlainText())
                tee.geometry_source.setCurrentIndex(tee.geometry_source.findData("manual_stl"))
                self.assertIn("manual_stl", tee.mode_description.text())
                self.assertEqual(tee._case_id(), "stl_to_gmsh_pipe_tee_square_duct")
                self.assertFalse(tee.validate_button.isEnabled())
                self.assertEqual(tee.mesh_size.text(), "0.75")
                with tempfile.TemporaryDirectory() as temp:
                    tee.case_directory.setText(temp)
                    mesh = tee._generated_mesh_path()
                    mesh.parent.mkdir(parents=True, exist_ok=True)
                    mesh.write_text("test mesh", encoding="ascii")
                    tee._refresh_validation_button()
                    self.assertTrue(tee.validate_button.isEnabled())
                    with patch("tools.oneflow_gui.mesh_validation_dialog.MeshValidationDialog") as validation_type:
                        tee._validate_generated_mesh()
                    validation_type.assert_called_once()
                    kwargs = validation_type.call_args.kwargs
                    self.assertEqual(kwargs["mesh_case_id"], "stl_to_gmsh_pipe_tee_square_duct")
                    self.assertEqual(kwargs["operating_mode"], "branch_inlet")
                    self.assertEqual(
                        kwargs["stage_root"].parts[-4:],
                        ("square_duct", "manual_stl", "automatic_tetrahedra", "branch_inlet"),
                    )
                    validation_type.return_value.exec.assert_called_once()
            finally:
                tee.close()
        finally:
            dialog.close()

    def test_pipe_tee_operating_mode_assigns_symmetric_physical_groups(self) -> None:
        import runpy

        runner = self.repository_root / "grid" / "stl_to_gmsh" / "3d" / "pipe_tee" / "oecd_nea_vattenfall" / "automatic_tetrahedra" / "run_pipe_tee_case.py"
        configure = runpy.run_path(str(runner))["configure_operating_mode"]
        with tempfile.TemporaryDirectory() as directory:
            geo = Path(directory) / "pipe_tee.geo"
            geo.write_text(
                'Physical Surface("wall", 1) = {wall[]};\n'
                'Physical Surface("main_inflow", 2) = {inlet[]};\n'
                'Physical Surface("branch_inflow", 3) = {branch_inlet[]};\n'
                'Physical Surface("outflow", 4) = {outlet[]};\n',
                encoding="ascii",
            )
            configure(geo, "main_inlets")
            main_mode = geo.read_text(encoding="ascii")
            self.assertIn('Physical Surface("main_left_inflow", 2) = {inlet[]};', main_mode)
            self.assertIn('Physical Surface("main_right_inflow", 4) = {outlet[]};', main_mode)
            self.assertIn('Physical Surface("branch_outflow", 5) = {branch_inlet[]};', main_mode)
            self.assertNotIn('Physical Surface("branch_inflow"', main_mode)

            geo.write_text(
                'Physical Surface("wall", 1) = {wall[]};\n'
                'Physical Surface("main_inflow", 2) = {inlet[]};\n'
                'Physical Surface("branch_inflow", 3) = {branch_inlet[]};\n'
                'Physical Surface("outflow", 4) = {outlet[]};\n',
                encoding="ascii",
            )
            configure(geo, "branch_inlet")
            branch_mode = geo.read_text(encoding="ascii")
            self.assertIn('Physical Surface("main_left_outflow", 2) = {inlet[]};', branch_mode)
            self.assertIn('Physical Surface("main_right_outflow", 4) = {outlet[]};', branch_mode)
            self.assertIn('Physical Surface("branch_inflow", 3) = {branch_inlet[]};', branch_mode)
            self.assertNotIn('Physical Surface("main_inflow"', branch_mode)

            # Native C++ geometry already emits the selected stable port names.
            # The Hybrid compatibility helper must accept and preserve them.
            native_mode_groups = {
                "main_left_branch_inlets": (
                    'Physical Surface("main_left_inflow", 2) = {inlet[]};',
                    'Physical Surface("branch_inflow", 3) = {branch_inlet[]};',
                    'Physical Surface("main_right_outflow", 4) = {outlet[]};',
                ),
                "main_inlets": (
                    'Physical Surface("main_left_inflow", 2) = {inlet[]};',
                    'Physical Surface("branch_outflow", 3) = {branch_inlet[]};',
                    'Physical Surface("main_right_inflow", 4) = {outlet[]};',
                ),
                "branch_inlet": (
                    'Physical Surface("main_left_outflow", 2) = {inlet[]};',
                    'Physical Surface("branch_inflow", 3) = {branch_inlet[]};',
                    'Physical Surface("main_right_outflow", 4) = {outlet[]};',
                ),
            }
            for mode, groups in native_mode_groups.items():
                native_geo = Path(directory) / f"native_{mode}.geo"
                original = (
                    'Physical Surface("wall", 1) = {wall[]};\n'
                    + "\n".join(groups) + "\n"
                    + 'Physical Volume("fluid_domain", 1) = {fluid[]};\n'
                )
                native_geo.write_text(original, encoding="ascii")
                configure(native_geo, mode)
                self.assertEqual(native_geo.read_text(encoding="ascii"), original)


    def test_region_surface_topology_is_exposed_for_manifest_backed_stl(self) -> None:
        dialog = StlToGmshDialog(self.repository_root)
        try:
            with tempfile.TemporaryDirectory() as temporary:
                source = Path(temporary) / "cut_surface.stl"
                source.write_text("solid test\\nendsolid test\\n", encoding="ascii")
                manifest = source.parent / "region_manifest.json"
                manifest.write_text("{}", encoding="utf-8")
                dialog.stl_path.setText(str(source))
                self.assertTrue(dialog.region_surface_topology.isEnabled())
                dialog.region_surface_topology.setCurrentIndex(dialog.region_surface_topology.findData("preserve"))
                arguments = dialog._arguments()
                option = arguments.index("--region-surface-topology")
                self.assertEqual(arguments[option + 1], "preserve")
                self.assertIn("region-aware closed STL", dialog.reconstruction_info.text())
                self.assertIn("Gmsh surface reconstruction", dialog.reconstruction_info.text())
                manifest.unlink()
                dialog._refresh_command()
                self.assertFalse(dialog.region_surface_topology.isEnabled())
                arguments = dialog._arguments()
                option = arguments.index("--region-surface-topology")
                self.assertEqual(arguments[option + 1], "preserve")
                output_mesh = Path(temporary) / "result.msh"
                dialog.output_path.setText(str(output_mesh))
                report_path = output_mesh.with_suffix(".report.json")
                report_path.write_text(json.dumps({
                    "region_surface_topology": "preserve",
                    "geometry_validation": {
                        "region_triangle_counts": {"wall": 12, "inflow": 4, "outflow": 4},
                        "gmsh_import_patch_count": 3,
                    },
                    "mesh_summary": {"physical_groups": [
                        {"dimension": 2, "name": "wall", "element_count": 120},
                        {"dimension": 2, "name": "inflow", "element_count": 20},
                        {"dimension": 2, "name": "outflow", "element_count": 20},
                    ]},
                }, indent=2), encoding="utf-8")
                dialog._refresh_mesh_report_summary()
                summary = dialog.mesh_report_view.toPlainText()
                self.assertIn("Source region triangles: inflow=4, outflow=4, wall=12", summary)
                self.assertIn("Gmsh imported region patches: 3", summary)
                self.assertIn("Region surface topology: preserve", summary)
                self.assertIn("inflow: 20 elements", summary)
        finally:
            dialog.close()

    @classmethod
    def setUpClass(cls) -> None:
        cls.application = _QT_APPLICATION
        cls.repository_root = Path(__file__).resolve().parents[2]

    def tearDown(self) -> None:
        # Close and destroy every top-level widget created by this test before
        # the next test starts. Closing alone leaves Qt-owned child objects and
        # deferred-delete events queued until interpreter shutdown on Linux.
        for widget in QApplication.topLevelWidgets():
            widget.close()
            widget.deleteLater()
        self.application.sendPostedEvents(None, QEvent.Type.DeferredDelete)
        self.application.processEvents()
        gc.collect()
        self.application.sendPostedEvents(None, QEvent.Type.DeferredDelete)
        self.application.processEvents()

    def test_geometry_library_is_available_from_mesh_generation(self) -> None:
        from tools.oneflow_gui.geometry_library_dialog import GeometryLibraryDialog

        dialog = MeshGenerationDialog(self.repository_root)
        try:
            button = next(
                item for item in dialog.findChildren(QPushButton)
                if item.text() == "Geometry Library..."
            )
            self.assertIsNotNone(button)
            edited_assets = []
            library = GeometryLibraryDialog(
                self.repository_root, dialog, on_edit_asset=edited_assets.append
            )
            try:
                self.assertGreaterEqual(library.asset_list.count(), 3)
                self.assertTrue(library.import_button.isEnabled())
                self.assertTrue(library.edit_button.isEnabled())
                self.assertIn("geometry.sphere.unit", library.details.toPlainText())
                library._edit_selected_asset()
                self.assertEqual(edited_assets[0]["id"], "geometry.sphere.unit")
                self.assertIn("\nDefinition\n", library.details.toPlainText())
                self.assertNotIn("\\nDefinition", library.details.toPlainText())
                displayed = library.details.toPlainText()
                self.assertIn("\nProvenance\n", displayed)
                self.assertIn("\nRepresentations\n", displayed)
                self.assertIn("\n  Kind: ", displayed)
                self.assertIn("\n\nDefinition\n", displayed)
                self.assertNotIn("\\n", displayed)
                self.assertIn("analytic-equation", library.details.toPlainText())
                library.asset_list.setCurrentRow(1)
                self.assertEqual(edited_assets[0]["id"], "geometry.sphere.unit")
                library._edit_selected_asset()
                self.assertEqual(edited_assets[1]["id"], "geometry.spheroid.prolate_6_to_1")
                self.assertIn("geometry.spheroid.prolate_6_to_1", library.details.toPlainText())
                self.assertIn("generate_stl_geometry.py", library.details.toPlainText())
            finally:
                library.close()
            with patch(
                "tools.oneflow_gui.mesh_generation_dialog.GeometryLibraryDialog"
            ) as library_type:
                dialog._open_geometry_library()
            library_type.assert_called_once()
            self.assertEqual(
                library_type.call_args.args,
                (self.repository_root.resolve(), dialog),
            )
            self.assertTrue(callable(library_type.call_args.kwargs["on_edit_asset"]))
            library_type.return_value.exec.assert_called_once()
        finally:
            dialog.close()

    def test_home_window_exposes_mesh_generation_as_single_entry(self) -> None:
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
            buttons = window.findChildren(QPushButton)
            mesh_buttons = [
                button.text() for button in buttons
                if "Mesh" in button.text()
            ]
            self.assertIn("Mesh Generation...", mesh_buttons)
            self.assertIn("Mesh-to-CFD Validation...", mesh_buttons)
            self.assertNotIn("Mesh Layout Editor...", mesh_buttons)
            with patch(
                "tools.oneflow_gui.home_window.MeshGenerationDialog"
            ) as dialog_type:
                window._open_mesh_generation()
            dialog_type.assert_called_once_with(
                self.repository_root.resolve(), window
            )
            dialog_type.return_value.exec.assert_called_once()
            with patch(
                "tools.oneflow_gui.home_window.MeshValidationDialog"
            ) as validation_type:
                window._open_mesh_validation()
            validation_type.assert_called_once_with(
                self.repository_root.resolve(), parent=window
            )
            validation_type.return_value.exec.assert_called_once()
        finally:
            window.close()

    def test_mesh_generation_hub_exposes_layout_and_stl_tools(self) -> None:
        dialog = MeshGenerationDialog(self.repository_root)
        try:
            buttons = dialog.findChildren(QPushButton)
            labels = {button.text() for button in buttons}
            self.assertIn("Mesh Layout Editor", labels)
            self.assertIn("STL to Gmsh", labels)
            self.assertIn("Mesh-to-CFD Validation...", labels)
            self.assertIn("Geometry Library...", labels)
            self.assertNotIn("Generate STL Geometry", labels)
            self.assertIn("Mesh Knowledge", labels)
            self.assertIn("New from Template", labels)
            self.assertIn("Open Existing Project...", labels)
            self.assertIn("Import STL / Grid Database...", labels)
            self.assertIn(
                "stl_to_gmsh_python_prolate_spheroid_automatic_tetrahedra",
                {dialog.project_template.itemData(i) for i in range(dialog.project_template.count())},
            )
            with patch(
                "tools.oneflow_gui.mesh_generation_dialog.MeshLayoutDialog"
            ) as layout_type:
                dialog._open_mesh_layout()
            layout_type.assert_called_once_with(self.repository_root.resolve(), dialog)
            layout_type.return_value.exec.assert_called_once()
            with patch(
                "tools.oneflow_gui.mesh_generation_dialog.StlToGmshDialog"
            ) as stl_type:
                dialog._open_stl_to_gmsh()
            stl_type.assert_called_once_with(self.repository_root.resolve(), dialog)
            stl_type.return_value.exec.assert_called_once()
            with patch(
                "tools.oneflow_gui.mesh_generation_dialog.ContractDomainDialog"
            ) as knowledge_type:
                dialog._open_mesh_knowledge()
            knowledge_type.assert_called_once_with(
                self.repository_root.resolve(), "mesh", dialog
            )
            knowledge_type.return_value.exec.assert_called_once()
            with patch(
                "tools.oneflow_gui.mesh_generation_dialog.MeshValidationDialog"
            ) as validation_type:
                dialog._open_mesh_validation()
            validation_type.assert_called_once_with(
                self.repository_root.resolve(), parent=dialog
            )
            validation_type.return_value.exec.assert_called_once()
        finally:
            dialog.close()


    def test_geometry_library_asset_opens_matching_parameter_editor(self) -> None:
        dialog = StlGeometryDialog(
            self.repository_root, asset_id="geometry.cylinder.internal_flow"
        )
        try:
            self.assertEqual(dialog.geometry.currentData(), "cylinder_internal_flow")
            self.assertFalse(dialog.cylinder_group.isHidden())
            self.assertTrue(dialog.sphere_group.isHidden())
        finally:
            dialog.close()

    def test_generate_stl_geometry_dialog_creates_cylinder_and_manifest(self) -> None:
        from types import SimpleNamespace

        with tempfile.TemporaryDirectory() as directory:
            workspace = Path(directory) / "mesh-generation"
            with patch(
                "tools.oneflow_gui.mesh_generation_dialog.UserDataPaths.discover",
                return_value=SimpleNamespace(mesh_generation=workspace),
            ):
                dialog = StlGeometryDialog(self.repository_root)
                try:
                    self.assertEqual(dialog.geometry.currentData(), "sphere")
                    dialog.geometry.setCurrentIndex(
                        dialog.geometry.findData("cylinder_internal_flow")
                    )
                    self.assertTrue(dialog.sphere_group.isHidden())
                    self.assertTrue(dialog.spheroid_group.isHidden())
                    self.assertFalse(dialog.cylinder_group.isHidden())
                    self.assertEqual(dialog.cylinder_radius.text(), "1.0")
                    self.assertIn("not solid walls", dialog.patch_note.text())
                    output = Path(directory) / "cylinder.stl"
                    dialog.output.setText(str(output))
                    dialog._generate()
                    self.assertTrue(output.is_file())
                    manifest = output.with_suffix(".geometry.json")
                    self.assertTrue(manifest.is_file())
                    self.assertEqual(dialog.generated_stl, output.resolve())
                    self.assertIn("inflow", dialog.result_view.toPlainText())
                    self.assertIn("outflow", dialog.result_view.toPlainText())
                    self.assertIn("Manifest:", dialog.result_view.toPlainText())
                    self.assertIn("Patch triangles:", dialog.result_view.toPlainText())
                    geometry_manifest = json.loads(manifest.read_text(encoding="utf-8"))
                    self.assertEqual(
                        set(geometry_manifest["patch_triangle_indices"]),
                        {"wall", "inflow", "outflow"},
                    )
                    project = create_mesh_project_from_stl(
                        self.repository_root, output, "cylinder-ui"
                    )
                    project_geometry_manifest = (
                        project["stl_path"].with_suffix(".geometry.json")
                    )
                    self.assertTrue(project_geometry_manifest.is_file())
                    project_geometry = json.loads(
                        project_geometry_manifest.read_text(encoding="utf-8")
                    )
                    self.assertEqual(
                        project_geometry["asset_id"], "geometry.cylinder.internal_flow"
                    )
                    self.assertEqual(
                        project["geometry_lineage"]["provenance"]["kind"], "generated"
                    )
                    self.assertIsNone(project["boundary_regions"])
                    gmsh_dialog = StlToGmshDialog(
                        self.repository_root, project=project
                    )
                    try:
                        self.assertEqual(
                            gmsh_dialog.geometry_preset.currentData(),
                            "cylinder_internal_flow",
                        )
                        self.assertTrue(gmsh_dialog.geometry_preset.isEnabled())
                        self.assertFalse(gmsh_dialog.boundary_name.isEnabled())
                        self.assertFalse(gmsh_dialog.volume_name.isEnabled())
                        self.assertEqual(gmsh_dialog.stl_path.text(), str(project["stl_path"]))
                        self.assertEqual(
                            gmsh_dialog._mesh_case_id,
                            "stl_to_gmsh_existing_mesh_3d_cylinder_internal_flow",
                        )
                        self.assertEqual(
                            gmsh_dialog.validate_button.text(),
                            "Mesh-to-CFD Validation...",
                        )
                        lineage_text = gmsh_dialog.geometry_lineage_view.toPlainText()
                        self.assertIn(
                            "Boundary patches: inflow, outflow, wall",
                            lineage_text.splitlines(),
                        )
                        self.assertIn("\nGeometry asset:", lineage_text)
                        self.assertNotIn("\\n", lineage_text)
                    finally:
                        gmsh_dialog.close()
                finally:
                    dialog.close()

    def test_generated_cylinder_can_open_region_aware_stl_to_gmsh(self) -> None:
        from types import SimpleNamespace

        with tempfile.TemporaryDirectory() as directory:
            workspace = Path(directory) / "mesh-generation"
            with patch(
                "tools.oneflow_gui.mesh_generation_dialog.UserDataPaths.discover",
                return_value=SimpleNamespace(mesh_generation=workspace),
            ):
                dialog = StlGeometryDialog(self.repository_root)
                try:
                    dialog.geometry.setCurrentIndex(
                        dialog.geometry.findData("cylinder_internal_flow")
                    )
                    output = Path(directory) / "cylinder.stl"
                    dialog.output.setText(str(output))
                    dialog._generate()
                    self.assertTrue(dialog.open_gmsh_button.isEnabled())
                    with patch(
                        "tools.oneflow_gui.mesh_generation_dialog.create_mesh_project_from_stl",
                        return_value={
                            "directory": workspace / "cylinder",
                            "name": "cylinder",
                            "geometry": "cylinder_internal_flow",
                        },
                    ) as create_project, patch(
                        "tools.oneflow_gui.mesh_generation_dialog.StlToGmshDialog"
                    ) as stl_dialog:
                        dialog._open_in_gmsh()
                    create_project.assert_called_once_with(
                        self.repository_root.resolve(), output.resolve()
                    )
                    stl_dialog.assert_called_once()
                    self.assertEqual(
                        stl_dialog.call_args.kwargs["project"]["geometry"],
                        "cylinder_internal_flow",
                    )
                    stl_dialog.return_value.exec.assert_called_once()
                finally:
                    dialog.close()

    def test_geometry_dialog_settings_are_scrollable_on_short_screens(self) -> None:
        dialog = StlGeometryDialog(self.repository_root)
        try:
            self.assertEqual(dialog.minimumHeight(), 480)
            scroll = dialog.findChild(QScrollArea, "geometrySettingsScrollArea")
            self.assertIsNotNone(scroll)
            self.assertTrue(scroll.widgetResizable())
            self.assertIs(scroll.widget().layout().parentWidget(), scroll.widget())
            self.assertIs(dialog.sphere_group.parentWidget(), scroll.widget())
            self.assertIs(dialog.spheroid_group.parentWidget(), scroll.widget())
            self.assertIs(dialog.cylinder_group.parentWidget(), scroll.widget())
        finally:
            dialog.close()

    def test_geometry_parameter_panels_are_independent_and_retain_values(self) -> None:
        dialog = StlGeometryDialog(self.repository_root)
        try:
            self.assertFalse(dialog.sphere_group.isHidden())
            self.assertTrue(dialog.spheroid_group.isHidden())
            self.assertTrue(dialog.cylinder_group.isHidden())

            dialog.radius.setText("2.5")
            dialog.subdivisions.setText("4")
            dialog.geometry.setCurrentIndex(
                dialog.geometry.findData("cylinder_internal_flow")
            )
            self.assertTrue(dialog.sphere_group.isHidden())
            self.assertFalse(dialog.cylinder_group.isHidden())
            dialog.cylinder_radius.setText("0.75")
            dialog.length.setText("6.0")
            dialog.circumferential.setText("64")
            dialog.axial.setText("20")

            dialog.geometry.setCurrentIndex(
                dialog.geometry.findData("prolate_spheroid")
            )
            self.assertFalse(dialog.spheroid_group.isHidden())
            self.assertTrue(dialog.cylinder_group.isHidden())
            dialog.semi_axis_a.setText("4.0")
            dialog.semi_axis_b.setText("0.8")
            dialog.semi_axis_c.setText("0.6")
            dialog.spheroid_subdivisions.setText("5")

            dialog.geometry.setCurrentIndex(dialog.geometry.findData("sphere"))
            self.assertEqual(dialog.radius.text(), "2.5")
            self.assertEqual(dialog.subdivisions.text(), "4")
            self.assertEqual(dialog.cylinder_radius.text(), "0.75")
            self.assertEqual(dialog.length.text(), "6.0")
            self.assertEqual(dialog.circumferential.text(), "64")
            self.assertEqual(dialog.axial.text(), "20")
            self.assertEqual(dialog.semi_axis_a.text(), "4.0")
            self.assertEqual(dialog.semi_axis_b.text(), "0.8")
            self.assertEqual(dialog.semi_axis_c.text(), "0.6")
            self.assertEqual(dialog.spheroid_subdivisions.text(), "5")
        finally:
            dialog.close()

    def test_stl_dialog_displays_reconstruction_method_and_mesh_report(self) -> None:
        dialog = StlToGmshDialog(self.repository_root)
        try:
            self.assertIn("generic closed STL shell", dialog.reconstruction_info.text())
            # This is a UI/report unit test. Do not invoke the external Gmsh
            # generator when switching presets: CI may not have Gmsh installed,
            # and the production error path opens a modal QMessageBox.
            with (
                patch(
                    "tools.oneflow_gui.mesh_generation_dialog.discover_gmsh",
                    return_value="gmsh",
                ),
                patch(
                    "tools.oneflow_gui.mesh_generation_dialog.generate_pipe_tee_stl"
                ) as generate_stl,
            ):
                dialog.geometry_preset.setCurrentIndex(
                    dialog.geometry_preset.findData("pipe_tee_oecd_nea_vattenfall")
                )
            generate_stl.assert_called_once()
            self.assertIn("wall, inflow and outflow STL patches", dialog.reconstruction_info.text())
            self.assertIn("does not use pipe radii or axes", dialog.reconstruction_info.text())
            with tempfile.TemporaryDirectory() as directory:
                mesh = Path(directory) / "tee.msh"
                report = mesh.with_suffix(".report.json")
                report.write_text(json.dumps({
                    "stages": {"geometry": {"status": "PASS", "message": "partition checked"}},
                    "mesh_summary": {"physical_groups": [
                        {"dimension": 2, "name": "wall", "element_count": 123},
                        {"dimension": 2, "name": "inflow", "element_count": 20},
                        {"dimension": 2, "name": "outflow", "element_count": 10},
                    ]},
                    "metrics": {"nodes": 50, "tetrahedra": 200, "surface_triangles": 153},
                }), encoding="utf-8")
                dialog.output_path.setText(str(mesh))
                dialog._refresh_mesh_report_summary()
                displayed = dialog.mesh_report_view.toPlainText()
                self.assertIn("geometry: PASS", displayed)
                self.assertIn("wall: 123 elements", displayed)
                self.assertIn("tetrahedra=200", displayed)
        finally:
            dialog.close()

    def test_stl_dialog_starts_with_repository_unit_sphere_fixture(self) -> None:
        dialog = StlToGmshDialog(self.repository_root)
        try:
            self.assertEqual(
                Path(dialog.stl_path.text()),
                self.repository_root / "grid" / "stl_to_gmsh" / "3d" / "fixtures" / "sphere"
                / "automatic_tetrahedra" / "python" / "input" / "model.stl",
            )
            self.assertTrue(Path(dialog.stl_path.text()).is_file())
            self.assertEqual(dialog.geometry_preset.currentData(), "sphere")
            self.assertEqual(
                Path(dialog.output_path.text()),
                UserDataPaths.discover().mesh_generation / "sphere" / "sphere.msh",
            )
            self.assertTrue(dialog.advanced_settings.isHidden())
            self.assertEqual(dialog.gmsh_path.text(), discover_gmsh() or "")
            self.assertEqual(dialog.mesh_size.text(), "0.20")
            self.assertTrue(dialog.run_button.isEnabled())
            self.assertEqual(dialog.validate_button.isEnabled(),
                             Path(dialog.output_path.text()).is_file())
        finally:
            dialog.close()

    def test_geometry_preset_switches_stl_output_and_validation_case(self) -> None:
        dialog = StlToGmshDialog(self.repository_root)
        try:
            spheroid_stl = (
                self.repository_root / "grid" / "stl_to_gmsh" / "3d" / "fixtures"
                / "prolate_spheroid" / "automatic_tetrahedra" / "python"
                / "input" / "model.stl"
            )
            dialog.geometry_preset.setCurrentIndex(
                dialog.geometry_preset.findData("prolate_spheroid")
            )
            self.assertEqual(Path(dialog.stl_path.text()), spheroid_stl)
            self.assertTrue(spheroid_stl.is_file())
            self.assertEqual(
                Path(dialog.output_path.text()),
                UserDataPaths.discover().mesh_generation
                / "prolate_spheroid" / "prolate_spheroid.msh",
            )
            self.assertEqual(
                dialog._mesh_case_id,
                "stl_to_gmsh_prolate_spheroid_automatic_tetrahedra",
            )
            self.assertIn(str(spheroid_stl), dialog._command_text())

            dialog.geometry_preset.setCurrentIndex(
                dialog.geometry_preset.findData("sphere")
            )
            self.assertEqual(Path(dialog.stl_path.text()), DEFAULT_SPHERE_STL)
            self.assertEqual(
                Path(dialog.output_path.text()),
                UserDataPaths.discover().mesh_generation / "sphere" / "sphere.msh",
            )
            self.assertEqual(
                dialog._mesh_case_id,
                "stl_to_gmsh_sphere_automatic_tetrahedra",
            )
        finally:
            dialog.close()

    def test_invalid_cylinder_asset_rolls_back_preset_and_keeps_input_consistent(self) -> None:
        dialog = StlToGmshDialog(self.repository_root)
        try:
            original_stl = Path(dialog.stl_path.text())
            with patch(
                "tools.oneflow_gui.mesh_generation_dialog.hashlib.sha256"
            ) as sha256:
                sha256.return_value.hexdigest.return_value = "invalid-checksum"
                with patch(
                    "tools.oneflow_gui.mesh_generation_dialog.QMessageBox.warning"
                ):
                    dialog.geometry_preset.setCurrentIndex(
                        dialog.geometry_preset.findData("cylinder_internal_flow")
                    )
            self.assertEqual(dialog.geometry_preset.currentData(), "sphere")
            self.assertEqual(Path(dialog.stl_path.text()), original_stl)
            self.assertEqual(
                dialog._mesh_case_id,
                "stl_to_gmsh_sphere_automatic_tetrahedra",
            )
        finally:
            dialog.close()

    def test_cylinder_geometry_preset_uses_bundled_standard_grid_asset(self) -> None:
        import hashlib
        import json

        dialog = StlToGmshDialog(self.repository_root)
        try:
            expected_stl = (
                self.repository_root / "grid" / "stl_to_gmsh" / "3d" / "fixtures"
                / "cylinder_internal_flow" / "automatic_tetrahedra"
                / "cpp" / "input" / "model.stl"
            )
            dialog.geometry_preset.setCurrentIndex(
                dialog.geometry_preset.findData("cylinder_internal_flow")
            )
            self.assertEqual(Path(dialog.stl_path.text()), expected_stl)
            self.assertTrue(expected_stl.is_file())
            self.assertNotIn(".oneflow", str(expected_stl).lower())

            manifest_path = expected_stl.with_suffix(".geometry.json")
            self.assertTrue(manifest_path.is_file())
            manifest = json.loads(manifest_path.read_text(encoding="utf-8"))
            self.assertEqual(manifest["asset_id"], "geometry.cylinder.internal_flow")
            self.assertEqual(manifest["geometry"], "cylinder_internal_flow")
            self.assertEqual(
                manifest["stl_sha256"],
                hashlib.sha256(expected_stl.read_bytes()).hexdigest(),
            )
            self.assertTrue(manifest["surface"]["watertight"])
            self.assertEqual(
                set(manifest["patch_triangle_indices"]),
                {"wall", "inflow", "outflow"},
            )
            self.assertEqual(
                manifest["parameters"],
                {
                    "radius": 1,
                    "length": 4,
                    "circumferential_divisions": 48,
                    "axial_divisions": 16,
                },
            )
            self.assertEqual(
                dialog._mesh_case_id,
                "stl_to_gmsh_cylinder_internal_flow_automatic_tetrahedra",
            )
            self.assertEqual(
                Path(dialog.output_path.text()),
                UserDataPaths.discover().mesh_generation
                / "cylinder_internal_flow" / "cylinder_internal_flow.msh",
            )
            self.assertIn(str(expected_stl), dialog._command_text())
        finally:
            dialog.close()

    def test_mesh_validation_case_tree_uses_language_groups_and_one_selection_column(self) -> None:
        from PySide6.QtCore import Qt
        from tools.oneflow_gui.mesh_validation_dialog import MeshValidationDialog

        dialog = MeshValidationDialog(self.repository_root)
        try:
            self.assertEqual(dialog.case_tree.columnCount(), 1)
            self.assertEqual(
                dialog.case_tree.headerItem().text(0),
                "Mesh Case / Geometry Producer",
            )
            self.assertTrue(dialog._case_items)
            self.assertIn(
                "stl_to_gmsh_pipe_bend_90_degree",
                dialog._case_items,
            )
            pipe_bend_items = dialog._case_items["stl_to_gmsh_pipe_bend_90_degree"]
            self.assertGreaterEqual(len(pipe_bend_items), 2)
            self.assertEqual(
                {item.parent().text(0) for item in pipe_bend_items},
                {"C++", "Hybrid", "Python"},
            )

            # Parent check states aggregate the producer leaves beneath each
            # language/category branch, rather than representing a second
            # independent implementation checkbox column.
            category_item = next(
                category
                for dimension_index in range(dialog.case_tree.topLevelItemCount())
                for dimension in [dialog.case_tree.topLevelItem(dimension_index)]
                for category_index in range(dimension.childCount())
                for category in [dimension.child(category_index)]
                if sum(
                    1
                    for language_index in range(category.childCount())
                    for language_leaf_index in range(category.child(language_index).childCount())
                    if category.child(language_index).child(language_leaf_index).flags()
                    & Qt.ItemFlag.ItemIsUserCheckable
                ) > 1
            )
            category_item.setCheckState(0, Qt.CheckState.Checked)
            first_leaf = next(
                category_item.child(language_index).child(0)
                for language_index in range(category_item.childCount())
                if category_item.child(language_index).childCount()
            )
            first_leaf.setCheckState(0, Qt.CheckState.Unchecked)
            self.assertEqual(
                category_item.checkState(0), Qt.CheckState.PartiallyChecked
            )
            self.assertEqual(
                category_item.parent().checkState(0), Qt.CheckState.PartiallyChecked
            )

            category_item.setCheckState(0, Qt.CheckState.Checked)
            for language_index in range(category_item.childCount()):
                language_item = category_item.child(language_index)
                for leaf_index in range(language_item.childCount()):
                    self.assertEqual(
                        language_item.child(leaf_index).checkState(0),
                        Qt.CheckState.Checked,
                    )
        finally:
            dialog.close()

    def test_mesh_validation_multi_language_producers_are_opt_in_by_default(self) -> None:
        from PySide6.QtCore import Qt
        from tools.oneflow_gui.mesh_validation_dialog import MeshValidationDialog

        dialog = MeshValidationDialog(self.repository_root)
        try:
            case_id = "stl_to_gmsh_pipe_bend_90_degree"
            items = dialog._case_items[case_id]
            self.assertGreaterEqual(len(items), 2)
            self.assertEqual(
                {item.parent().text(0) for item in items},
                {"C++", "Hybrid", "Python"},
            )
            self.assertEqual(
                {item.text(0) for item in items},
                {
                    "90-Degree Pipe Bend Generated STL with Automatic TETRA_4 Volume Mesh (C++)",
                    "90-Degree Pipe Bend Generated STL with Automatic TETRA_4 Volume Mesh (Hybrid)",
                    "90-Degree Pipe Bend Generated STL with Automatic TETRA_4 Volume Mesh (Python)",
                },
            )
            from tools.oneflow_gui.mesh_validation import mesh_case_choices
            choices = dict(mesh_case_choices(self.repository_root))
            expected_titles = {
                "stl_to_gmsh_pipe_bend_90_degree_occ_native":
                    "90-Degree Pipe Bend OCC Native with Automatic TETRA_4 Volume Mesh",
                "stl_to_gmsh_pipe_bend_90_degree_occ_to_stl":
                    "90-Degree Pipe Bend OCC → STL with Automatic TETRA_4 Volume Mesh",
                "stl_to_gmsh_pipe_bend_90_degree_manual_stl":
                    "90-Degree Pipe Bend Manual STL with Automatic TETRA_4 Volume Mesh",
                "stl_to_gmsh_pipe_bend_90_degree_generic_planar_cut":
                    "90-Degree Pipe Bend Generic Planar Cut with Automatic TETRA_4 Volume Mesh",
            }
            for route_id, expected_title in expected_titles.items():
                self.assertEqual(choices[route_id], expected_title)
            self.assertTrue(
                all(item.checkState(0) == Qt.CheckState.Unchecked for item in items)
            )

            # Other single-implementation Cases are checked by default.
            # Clear every producer so this test exercises the empty-selection
            # branch without launching a real MeshValidationWorker.
            for case_items in dialog._case_items.values():
                for item in case_items:
                    item.setCheckState(0, Qt.CheckState.Unchecked)

            with patch(
                "tools.oneflow_gui.mesh_validation_dialog.QMessageBox.information"
            ) as information:
                dialog._start()

            information.assert_called_once()
            self.assertIn("Select at least one mesh Case", information.call_args.args[2])
            self.assertIsNone(dialog._worker)
        finally:
            dialog.close()
            dialog.deleteLater()
            self.application.sendPostedEvents(None, QEvent.Type.DeferredDelete)
            self.application.processEvents()

    def test_mesh_validation_language_shortcuts_select_producer_leaves(self) -> None:
        from PySide6.QtCore import Qt
        from tools.oneflow_gui.mesh_validation_dialog import MeshValidationDialog

        dialog = MeshValidationDialog(self.repository_root)
        try:
            items = dialog._case_items["stl_to_gmsh_pipe_bend_90_degree"]
            cpp_items = [item for item in items if item.parent().text(0) == "C++"]
            python_items = [item for item in items if item.parent().text(0) == "Python"]
            self.assertTrue(cpp_items)
            self.assertTrue(python_items)

            dialog._set_language_selection("C++", True)
            self.assertTrue(
                all(item.checkState(0) == Qt.CheckState.Checked for item in cpp_items)
            )
            self.assertTrue(
                all(item.checkState(0) == Qt.CheckState.Unchecked for item in python_items)
            )

            dialog._set_language_selection("Python", True)
            self.assertTrue(
                all(item.checkState(0) == Qt.CheckState.Checked for item in python_items)
            )
            self.assertTrue(
                all(item.checkState(0) == Qt.CheckState.Unchecked for item in cpp_items)
            )

            dialog._set_language_selection(None, True)
            self.assertTrue(
                all(item.checkState(0) == Qt.CheckState.Checked for item in items)
            )
        finally:
            dialog.close()

    def test_mesh_validation_dialog_reconstructs_report_views(self) -> None:
        from tools.oneflow_gui.mesh_validation_dialog import MeshValidationDialog

        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            console_path = root / "mesh-validation-console.log"
            console_path.write_text("restored console output\n", encoding="utf-8")
            report_path = root / "mesh-validation-report.json"
            report = {
                "schema": "oneflow.run-report",
                "version": 1,
                "workflow": "Mesh-to-CFD Validation",
                "status": "success",
                "exit_code": 0,
                "mesh_case_id": "test_mesh_case",
                "stages": {"gmsh_to_cgns": {"status": "PASS", "message": "Converted"}},
                "metrics": {"nodes": 12},
                "artifacts": {
                    "report": str(report_path),
                    "console_log": str(console_path),
                    "mesh": str(root / "mesh.msh"),
                },
                "execution": {"console_log": str(console_path)},
                "geometry_lineage": {},
                "error": None,
            }
            report_path.write_text(json.dumps(report), encoding="utf-8")
            dialog = MeshValidationDialog(self.repository_root)
            try:
                with patch(
                    "tools.oneflow_gui.mesh_validation_dialog.QFileDialog.getOpenFileName",
                    return_value=(str(report_path), "JSON files (*.json)"),
                ):
                    dialog._open_run_report()
                self.assertEqual(dialog.result_tabs.count(), 7)
                self.assertEqual(dialog.result_tabs.tabText(0), "Execution")
                self.assertEqual(dialog.result_tabs.tabText(1), "Results")
                self.assertEqual(dialog.result_tabs.tabText(2), "Artifacts")
                self.assertEqual(dialog.result_tabs.tabText(3), "Console")
                self.assertEqual(dialog.result_tabs.tabText(4), "Raw Report")
                self.assertEqual(dialog.result_tabs.tabText(5), "Run History")
                self.assertEqual(dialog.result_tabs.tabText(6), "Implementation Detection")
                self.assertGreaterEqual(dialog.result_tree.topLevelItemCount(), 1)
                self.assertGreaterEqual(dialog.artifact_tree.topLevelItemCount(), 1)
                self.assertIn("restored console output", dialog.log_view.toPlainText())
                self.assertIn("test_mesh_case", dialog.raw_report_view.toPlainText())
            finally:
                dialog.close()
                dialog.deleteLater()
                self.application.sendPostedEvents(None, QEvent.Type.DeferredDelete)
                self.application.processEvents()

    def test_mesh_validation_dialog_recovers_run_directory_without_report(self) -> None:
        from tools.oneflow_gui.mesh_validation_dialog import MeshValidationDialog

        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            stage_log = root / "stl_to_gmsh/results/mesh-validation.log"
            stage_log.parent.mkdir(parents=True)
            stage_log.write_text(
                '$ ["gmsh", "model.geo"]\n'
                "[stl_to_gmsh] succeeded: Recovered from stage log.\n",
                encoding="utf-8",
            )
            (root / "mesh-validation-console.log").write_text(
                "recovered console text\n", encoding="utf-8"
            )
            (root / "mesh-validation-run.json").write_text(
                json.dumps({
                    "schema": "oneflow.mesh-validation-run",
                    "version": 1,
                    "mesh_case_id": "stl_to_gmsh_test_case",
                    "mesh_implementation": "python",
                    "mesh_input_mode": "generated_mesh",
                }),
                encoding="utf-8",
            )
            dialog = MeshValidationDialog(self.repository_root)
            try:
                self.assertTrue(dialog.recover_run_button.isEnabled())
                with patch(
                    "tools.oneflow_gui.mesh_validation_dialog.QFileDialog.getExistingDirectory",
                    return_value=str(root),
                ):
                    dialog._open_run_directory()

                self.assertEqual(
                    dialog.result_tree.topLevelItem(0).text(1), "RECOVERED"
                )
                self.assertIn("stl_to_gmsh_test_case", dialog.raw_report_view.toPlainText())
                self.assertIn("recovered console text", dialog.log_view.toPlainText())
                self.assertGreaterEqual(dialog.artifact_tree.topLevelItemCount(), 1)
            finally:
                dialog.close()
                dialog.deleteLater()
                self.application.sendPostedEvents(None, QEvent.Type.DeferredDelete)
                self.application.processEvents()

    def test_mesh_validation_worker_persists_console_log_and_links_report(self) -> None:
        from tools.oneflow_gui.mesh_validation_dialog import MeshValidationWorker

        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            report_path = root / "run" / "mesh-validation-report.json"
            report_path.parent.mkdir(parents=True)
            report_path.write_text(
                json.dumps({
                    "schema": "oneflow.run-report",
                    "version": 1,
                    "workflow": "Mesh-to-CFD Validation",
                    "status": "success",
                    "exit_code": 0,
                    "stages": {"gmsh_to_cgns": {"status": "PASS"}},
                    "metrics": {},
                    "artifacts": {"report": str(report_path)},
                    "error": None,
                }),
                encoding="utf-8",
            )

            class FakeProcess:
                stdout = iter([f"report: {report_path}\n", "conversion complete\n"])

                def __enter__(self):
                    return self

                def __exit__(self, *_args):
                    return False

                def wait(self):
                    return 0

            worker = MeshValidationWorker(
                [("Test Case", ("python", "-m", "fake_case"), root)],
                root / "session-logs",
            )
            with patch(
                "tools.oneflow_gui.mesh_validation_dialog.subprocess.Popen",
                return_value=FakeProcess(),
            ):
                worker.run()

            report = json.loads(report_path.read_text(encoding="utf-8"))
            console_reference = report["execution"]["console_log"]
            self.assertEqual(report["artifacts"]["console_log"], console_reference)
            console_log = Path(console_reference)
            self.assertFalse(console_log.is_absolute())
            console_log = report_path.parent / console_log
            self.assertTrue(console_log.is_file())
            log_text = console_log.read_text(encoding="utf-8")
            self.assertIn("Working directory:", log_text)
            self.assertIn("Command:", log_text)
            self.assertIn("conversion complete", log_text)
            self.assertIn("PASSED: Test Case", log_text)
            console_record = next(
                item for item in report["artifacts"]["files"]
                if item["path"] == "mesh-validation-console.log"
            )
            self.assertEqual(console_record["size_bytes"], console_log.stat().st_size)
            self.assertEqual(
                console_record["sha256"],
                hashlib.sha256(console_log.read_bytes()).hexdigest(),
            )

    def test_validate_current_mesh_opens_single_mesh_validation_mode(self) -> None:
        with tempfile.TemporaryDirectory() as directory:
            mesh = Path(directory) / "sphere.msh"
            mesh.write_text("mesh", encoding="ascii")
            dialog = StlToGmshDialog(self.repository_root)
            try:
                dialog.output_path.setText(str(mesh))
                with patch(
                    "tools.oneflow_gui.mesh_validation_dialog.MeshValidationDialog"
                ) as dialog_type:
                    dialog._validate_current_mesh()
                dialog_type.assert_called_once_with(
                    self.repository_root.resolve(),
                    mesh_file=mesh.resolve(),
                    project_directory=mesh.parent.resolve(),
                    mesh_case_id="stl_to_gmsh_sphere_automatic_tetrahedra",
                    operating_mode=None,
                    parent=dialog,
                )
                dialog_type.return_value.exec.assert_called_once()
            finally:
                dialog.close()

    def test_generic_cut_region_artifacts_are_copied_into_mesh_project(self) -> None:
        import hashlib
        import json
        from types import SimpleNamespace
        from tools.oneflow_gui.mesh_project import create_mesh_project_from_stl

        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            source = root / "cut"
            source.mkdir()
            closed = source / "closed_surface.stl"
            closed.write_text("solid closed\nendsolid closed\n", encoding="ascii")
            regions = {}
            for key, filename in (
                ("wall", "wall.stl"),
                ("inflow", "inlet.stl"),
                ("outflow", "outlet.stl"),
            ):
                path = source / filename
                path.write_text(f"solid {key}\nendsolid {key}\n", encoding="ascii")
                regions[key] = {
                    "file": filename,
                    "triangle_count": 1,
                    "sha256": hashlib.sha256(path.read_bytes()).hexdigest(),
                }
            (source / "region_manifest.json").write_text(
                json.dumps({
                    "schema": "oneflow.stl-surface-regions",
                    "version": 1,
                    "closed_surface_file": "closed_surface.stl",
                    "closed_surface_sha256": hashlib.sha256(closed.read_bytes()).hexdigest(),
                    "regions": regions,
                }),
                encoding="utf-8",
            )
            workspace = root / "workspace"
            with patch(
                "tools.oneflow_gui.mesh_project.UserDataPaths.discover",
                return_value=SimpleNamespace(mesh_generation=workspace),
            ):
                project = create_mesh_project_from_stl(
                    self.repository_root, closed, "region_project"
                )
            project_input = project["directory"] / "input"
            self.assertTrue((project_input / "region_manifest.json").is_file())
            self.assertTrue((project_input / "wall.stl").is_file())
            self.assertTrue((project_input / "inlet.stl").is_file())
            self.assertTrue((project_input / "outlet.stl").is_file())
            self.assertEqual(
                project["boundary_regions"], ["inflow", "outflow", "wall"]
            )
            self.assertIsNone(project["template_case_id"])
            self.assertEqual(
                project["mesh_case_id"], "stl_to_gmsh_generic_3d_mesh_handoff"
            )

    def test_open_mesh_project_displays_geometry_lineage(self) -> None:
        from types import SimpleNamespace

        with tempfile.TemporaryDirectory() as directory:
            workspace = Path(directory) / "mesh-generation"
            with patch(
                "tools.oneflow_gui.mesh_generation_dialog.UserDataPaths.discover",
                return_value=SimpleNamespace(mesh_generation=workspace),
            ):
                project = create_mesh_project_from_template(
                    self.repository_root,
                    "stl_to_gmsh_python_sphere_automatic_tetrahedra",
                    "lineage_display",
                )
            dialog = StlToGmshDialog(self.repository_root, project=project)
            try:
                displayed = dialog.geometry_lineage_view.toPlainText()
                self.assertIn("Provenance: UNKNOWN", displayed)
                self.assertIn("Source STL:", displayed)
            finally:
                dialog.close()

    def test_closed_shell_preset_resets_project_validation_to_generic_handoff(self) -> None:
        from types import SimpleNamespace

        with tempfile.TemporaryDirectory() as directory:
            workspace = Path(directory) / "mesh-generation"
            with patch(
                "tools.oneflow_gui.mesh_project.UserDataPaths.discover",
                return_value=SimpleNamespace(mesh_generation=workspace),
            ):
                project = create_mesh_project_from_template(
                    self.repository_root,
                    "stl_to_gmsh_python_prolate_spheroid_automatic_tetrahedra",
                    "switch_to_closed_shell",
                )
            dialog = StlToGmshDialog(self.repository_root, project=project)
            try:
                dialog.geometry_preset.setCurrentIndex(
                    dialog.geometry_preset.findData("closed_shell")
                )
                expected = "stl_to_gmsh_generic_3d_mesh_handoff"
                self.assertEqual(dialog._mesh_case_id, expected)
                saved = json.loads(
                    (project["directory"] / "project.json").read_text(encoding="utf-8")
                )
                self.assertIsNone(saved["template_case_id"])
                self.assertEqual(saved["mesh_case_id"], expected)
            finally:
                dialog.close()

    def test_project_settings_can_be_edited_and_saved_without_running_gmsh(self) -> None:
        from types import SimpleNamespace

        with tempfile.TemporaryDirectory() as directory:
            workspace = Path(directory) / "mesh-generation"
            with patch(
                "tools.oneflow_gui.mesh_project.UserDataPaths.discover",
                return_value=SimpleNamespace(mesh_generation=workspace),
            ):
                project = create_mesh_project_from_template(
                    self.repository_root,
                    "stl_to_gmsh_python_prolate_spheroid_automatic_tetrahedra",
                    "editable_spheroid",
                )
            dialog = StlToGmshDialog(self.repository_root, project=project)
            try:
                self.assertFalse(dialog.save_project_button.isHidden())
                self.assertEqual(dialog.geometry_preset.currentData(), "prolate_spheroid")
                dialog.minimum_size.setText("0.08")
                dialog.maximum_size.setText("0.16")
                dialog.boundary_name.setText("body_wall")
                dialog.volume_name.setText("spheroid_fluid")
                dialog.output_path.setText(
                    str(project["directory"] / "results" / "edited.msh")
                )
                with patch("tools.oneflow_gui.mesh_generation_dialog.QMessageBox.information"):
                    self.assertTrue(dialog._save_project_settings())
                saved = load_mesh_project(project["directory"])
                self.assertEqual(saved["mesh_size_min"], 0.08)
                self.assertEqual(saved["mesh_size_max"], 0.16)
                self.assertEqual(saved["boundary_name"], "body_wall")
                self.assertEqual(saved["volume_name"], "spheroid_fluid")
                self.assertEqual(saved["output_path"].name, "edited.msh")
            finally:
                dialog.close()

    def test_stl_dialog_builds_coarse_medium_and_fine_commands(self) -> None:
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            stl = root / "unit_sphere.stl"
            stl.write_text("solid sphere\nendsolid sphere\n", encoding="ascii")
            output = root / "sphere.msh"
            dialog = StlToGmshDialog(self.repository_root)
            try:
                dialog.stl_path.setText(str(stl))
                dialog.output_path.setText(str(output))
                expected = {
                    "coarse": "0.40",
                    "medium": "0.20",
                    "fine": "0.10",
                }
                for preset, size in expected.items():
                    dialog.density.setCurrentIndex(
                        dialog.density.findData(preset)
                    )
                    command = dialog._command_text()
                    self.assertIn("--mesh-size", command)
                    self.assertIn(size, command)
                    self.assertIn("generate_volume_mesh.py", command)
                    self.assertIn(str(stl), command)
                    self.assertIn(str(output), command)
            finally:
                dialog.close()

    def test_stl_dialog_builds_custom_size_range_and_external_gmsh_command(self) -> None:
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            stl = root / "surface.stl"
            stl.write_text("solid surface\nendsolid surface\n", encoding="ascii")
            dialog = StlToGmshDialog(self.repository_root)
            try:
                dialog.stl_path.setText(str(stl))
                dialog.output_path.setText(str(root / "surface.msh"))
                dialog.density.setCurrentIndex(dialog.density.findData("custom"))
                self.assertEqual(dialog.minimum_size.text(), "0.10")
                self.assertEqual(dialog.maximum_size.text(), "0.20")
                dialog.minimum_size.setText("0.05")
                dialog.maximum_size.setText("0.15")
                dialog.gmsh_path.setText(str(root / "gmsh"))
                command = dialog._command_text()
                self.assertIn("--mesh-size-min", command)
                self.assertIn("0.05", command)
                self.assertIn("--mesh-size-max", command)
                self.assertIn("0.15", command)
                self.assertIn("--gmsh", command)
                self.assertIn("fluid_domain", command)
                self.assertIn("wall", command)
            finally:
                dialog.close()

    def test_stl_dialog_rejects_invalid_custom_size_bounds(self) -> None:
        dialog = StlToGmshDialog(self.repository_root)
        try:
            dialog.stl_path.setText("surface.stl")
            dialog.density.setCurrentIndex(dialog.density.findData("custom"))
            dialog.minimum_size.setText("0.20")
            dialog.maximum_size.setText("0.10")
            with self.assertRaisesRegex(ValueError, "minimum must not exceed maximum"):
                dialog._arguments()
        finally:
            dialog.close()

    def test_generic_surface_cut_dialog_exposes_plane_controls_and_cli(self) -> None:
        with tempfile.TemporaryDirectory() as directory:
            output = Path(directory) / "generic-cut"
            dialog = GenericSurfaceCutDialog(self.repository_root)
            try:
                expected_cylinder = (
                    self.repository_root / "grid" / "stl_to_gmsh" / "3d" / "fixtures"
                    / "cylinder_internal_flow" / "automatic_tetrahedra" / "python"
                    / "input" / "model.stl"
                )
                self.assertEqual(Path(dialog.input_stl.text()), expected_cylinder)
                self.assertTrue(expected_cylinder.is_file())
                dialog.output_directory.setText(str(output))
                command = dialog._command()
                self.assertIn("grid.stl_import.cut_surface_cli", command)
                self.assertIn("--inlet-point", command)
                self.assertIn("--inlet-normal", command)
                self.assertIn("--outlet-point", command)
                self.assertIn("--outlet-normal", command)
                self.assertIn("--tolerance", command)
                self.assertTrue(dialog.generate_caps.isChecked())
                self.assertNotIn("--no-generate-caps", command)
                dialog.generate_caps.setChecked(False)
                self.assertIn("--no-generate-caps", dialog._command())
                self.assertNotIn("generate_cylinder_volume_mesh.py", command)
            finally:
                dialog.close()

    def test_volume_mesh_cli_has_beginner_friendly_defaults(self) -> None:
        self.assertTrue(DEFAULT_SPHERE_STL.is_file())
        self.assertEqual(DEFAULT_MESH_SIZE, 0.20)
        with tempfile.TemporaryDirectory() as directory:
            user_data_root = Path(directory) / "oneflow-data"
            with patch.dict(os.environ, {"ONEFLOW_HOME": str(user_data_root)}):
                self.assertEqual(
                    default_output_path(),
                    user_data_root.resolve() / "mesh-generation" / "sphere" / "sphere.msh",
                )

    def test_gmsh_can_be_discovered_from_environment_without_cli_argument(self) -> None:
        with tempfile.TemporaryDirectory() as directory:
            executable = Path(directory) / "gmsh.exe"
            executable.write_text("", encoding="ascii")
            with patch.dict(os.environ, {"GMSH_EXECUTABLE": str(executable)}):
                self.assertEqual(discover_gmsh(), str(executable.resolve()))


    def test_geometry_library_exposes_pipe_bend_parameter_editor(self) -> None:
        from tools.oneflow_gui.geometry_library_dialog import GeometryLibraryDialog

        dialog = MeshGenerationDialog(self.repository_root)
        edited_assets = []
        library = GeometryLibraryDialog(
            self.repository_root, dialog, on_edit_asset=edited_assets.append
        )
        try:
            row = next(
                index for index, asset in enumerate(library._assets)
                if asset["id"] == "geometry.pipe_bend.90_degree"
            )
            library.asset_list.setCurrentRow(row)
            self.assertTrue(library.edit_button.isEnabled())
            self.assertIn("90-Degree Circular Pipe Bend", library.details.toPlainText())
            library._edit_selected_asset()
            self.assertEqual(edited_assets[0]["id"], "geometry.pipe_bend.90_degree")
        finally:
            library.close()
            dialog.close()

    def test_stl_to_gmsh_geometry_presets_include_generated_pipe_bend(self) -> None:
        dialog = StlToGmshDialog(self.repository_root)
        try:
            index = dialog.geometry_preset.findData("pipe_bend_90_degree")
            self.assertGreaterEqual(index, 0)
            self.assertEqual(dialog.geometry_preset.itemText(index), "90-Degree Pipe Bend STL")
        finally:
            dialog.close()

    def test_stl_to_gmsh_pipe_tee_preset_generates_mode_aware_user_workspace_input(self) -> None:
        from types import SimpleNamespace

        with tempfile.TemporaryDirectory() as directory:
            workspace = Path(directory) / "mesh-generation"
            calls = []

            def fake_generate(stl, gmsh, operating_mode="main_left_branch_inlets"):
                stl = Path(stl)
                stl.parent.mkdir(parents=True, exist_ok=True)
                stl.write_bytes(b"generated tee surface")
                calls.append((gmsh, operating_mode))
                return {"stl": stl}

            with (
                patch(
                    "tools.oneflow_gui.mesh_generation_dialog.UserDataPaths.discover",
                    return_value=SimpleNamespace(mesh_generation=workspace),
                ),
                patch("tools.oneflow_gui.mesh_generation_dialog.discover_gmsh", return_value="gmsh"),
                patch("tools.oneflow_gui.mesh_generation_dialog.generate_pipe_tee_stl", side_effect=fake_generate),
            ):
                dialog = StlToGmshDialog(self.repository_root)
                try:
                    index = dialog.geometry_preset.findData("pipe_tee_oecd_nea_vattenfall")
                    self.assertGreaterEqual(index, 0)
                    dialog.geometry_preset.setCurrentIndex(index)
                    stl = Path(dialog.stl_path.text())
                    self.assertTrue(stl.is_file())
                    self.assertEqual(calls[-1], ("gmsh", "main_left_branch_inlets"))
                    self.assertEqual(
                        [dialog.pipe_tee_mode.itemData(i) for i in range(dialog.pipe_tee_mode.count())],
                        ["main_left_branch_inlets", "main_inlets", "branch_inlet"],
                    )
                    self.assertFalse(dialog.pipe_tee_mode.isHidden())
                    self.assertEqual(
                        dialog._mesh_case_id,
                        "stl_to_gmsh_pipe_tee_oecd_nea_vattenfall_occ_to_stl",
                    )
                    from tools.oneflow_gui.mesh_validation import (
                        mesh_case_requires_oneflow_executable,
                    )
                    self.assertTrue(
                        mesh_case_requires_oneflow_executable(
                            self.repository_root, dialog._mesh_case_id
                        )
                    )
                    self.assertEqual(
                        dialog.output_path.text(),
                        str(workspace / "pipe_tee_oecd_nea_vattenfall" / "pipe_tee_oecd_nea_vattenfall.msh"),
                    )
                    dialog.pipe_tee_mode.setCurrentIndex(
                        dialog.pipe_tee_mode.findData("branch_inlet")
                    )
                    self.assertEqual(calls[-1], ("gmsh", "branch_inlet"))
                    self.assertIn(str(stl), dialog.command_view.toPlainText())
                    self.assertIn("generate_volume_mesh.py", dialog.command_view.toPlainText())
                    self.assertNotIn(str(self.repository_root), str(stl))
                finally:
                    dialog.close()

    def test_progressive_mesh_cases_are_visible_in_a_group_before_geometry_library(self) -> None:
        from PySide6.QtWidgets import QGroupBox

        dialog = MeshGenerationDialog(self.repository_root)
        try:
            group = next(
                item for item in dialog.findChildren(QGroupBox)
                if item.objectName() == "progressiveMeshCasesGroup"
            )
            self.assertEqual(group.title(), "Progressive Mesh Cases")
            self.assertFalse(group.isHidden())
            case_button = group.findChild(
                QPushButton,
                "meshStageCase_pipe_bend_s_bend_constant_diameter",
            )
            self.assertIsNotNone(case_button)
            buttons = [item.text() for item in dialog.findChildren(QPushButton)]
            self.assertLess(
                buttons.index(case_button.text()),
                buttons.index("Geometry Library..."),
            )
        finally:
            dialog.close()

    def test_stl_to_gmsh_exposes_registered_s_bend_and_uses_stage_json_generator(self) -> None:
        from types import SimpleNamespace
        from tools.oneflow_gui.mesh_stage_registry import discover_mesh_stage_cases

        with tempfile.TemporaryDirectory() as directory:
            workspace = Path(directory) / "mesh-generation"
            generated = []
            definition = next(
                item for item in discover_mesh_stage_cases(self.repository_root)
                if item["id"] == "pipe_bend_s_bend_constant_diameter"
            )

            def fake_run(command, **kwargs):
                generated.append((command, kwargs))
                stl = Path(command[command.index("--output") + 1])
                stl.parent.mkdir(parents=True, exist_ok=True)
                stl.write_bytes(b"generated S-bend STL")
                stl.with_suffix(".geometry.json").write_text(
                    json.dumps({"geometry": "pipe_bend_s_bend_constant_diameter"}),
                    encoding="utf-8",
                )
                (stl.parent / "region_manifest.json").write_text(
                    json.dumps({"regions": {"wall": {}, "inflow": {}, "outflow": {}}}),
                    encoding="utf-8",
                )
                return SimpleNamespace(returncode=0, stdout="", stderr="")

            with (
                patch(
                    "tools.oneflow_gui.mesh_generation_dialog.UserDataPaths.discover",
                    return_value=SimpleNamespace(mesh_generation=workspace),
                ),
                patch(
                    "tools.oneflow_gui.mesh_generation_dialog.subprocess.run",
                    side_effect=fake_run,
                ),
            ):
                dialog = StlToGmshDialog(self.repository_root)
                try:
                    index = dialog.geometry_preset.findData(definition["id"])
                    self.assertGreaterEqual(index, 0)
                    self.assertEqual(
                        dialog.geometry_preset.itemText(index),
                        "S-bend Pipe (Constant Diameter) STL",
                    )
                    dialog.geometry_preset.setCurrentIndex(index)
                    stl = Path(dialog.stl_path.text())
                    self.assertTrue(stl.is_file())
                    self.assertEqual(
                        stl,
                        workspace / "generated_stl" / definition["id"] / "s_bend.stl",
                    )
                    self.assertEqual(len(generated), 1)
                    command, kwargs = generated[0]
                    generator_script = str(
                        self.repository_root / definition["generator"]["script"]
                    )
                    self.assertEqual(command.count(generator_script), 1)
                    self.assertEqual(command[1], generator_script)
                    self.assertIn("--centerline-radius", command)
                    self.assertAlmostEqual(
                        float(command[command.index("--centerline-radius") + 1]),
                        5.0,
                    )
                    self.assertEqual(kwargs["cwd"], self.repository_root)
                    self.assertTrue(kwargs["check"])
                    self.assertEqual(
                        dialog.output_path.text(),
                        str(workspace / definition["id"] / f"{definition['id']}.msh"),
                    )
                    self.assertEqual(
                        dialog._mesh_case_id,
                        "stl_to_gmsh_generic_3d_mesh_handoff",
                    )
                    self.assertFalse(dialog.boundary_name.isEnabled())
                    self.assertFalse(dialog.volume_name.isEnabled())
                    self.assertIn("region-aware closed STL; Gmsh surface reconstruction", dialog.reconstruction_info.text())
                    self.assertTrue(dialog.region_surface_topology.isEnabled())
                    self.assertEqual(dialog.region_surface_topology.currentData(), "reparametrize")
                    self.assertIn("--region-surface-topology reparametrize", dialog.command_view.toPlainText())
                    self.assertIn("generate_volume_mesh.py", dialog.command_view.toPlainText())
                    self.assertIn(str(stl), dialog.command_view.toPlainText())
                    self.assertTrue(stl.with_suffix(".geometry.json").is_file())
                    self.assertTrue((stl.parent / "region_manifest.json").is_file())
                finally:
                    dialog.close()

    def test_stl_to_gmsh_pipe_bend_preset_generates_user_workspace_input(self) -> None:
        from types import SimpleNamespace

        with tempfile.TemporaryDirectory() as directory:
            workspace = Path(directory) / "mesh-generation"
            with patch(
                "tools.oneflow_gui.mesh_generation_dialog.UserDataPaths.discover",
                return_value=SimpleNamespace(mesh_generation=workspace),
            ):
                dialog = StlToGmshDialog(self.repository_root)
                try:
                    index = dialog.geometry_preset.findData("pipe_bend_90_degree")
                    self.assertGreaterEqual(index, 0)
                    dialog.geometry_preset.setCurrentIndex(index)
                    stl = Path(dialog.stl_path.text())
                    self.assertTrue(stl.is_file())
                    self.assertTrue(stl.with_suffix(".geometry.json").is_file())
                    self.assertTrue((stl.parent / "region_manifest.json").is_file())
                    self.assertEqual(
                        dialog._mesh_case_id, "stl_to_gmsh_pipe_bend_90_degree"
                    )
                    self.assertEqual(
                        dialog.output_path.text(),
                        str(workspace / "pipe_bend_90_degree" / "pipe_bend_90_degree.msh"),
                    )
                    self.assertFalse(dialog.boundary_name.isEnabled())
                    self.assertFalse(dialog.volume_name.isEnabled())
                    self.assertIn(str(stl), dialog.command_view.toPlainText())
                    self.assertNotIn(str(self.repository_root), str(stl))
                finally:
                    dialog.close()

    def test_development_case_selector_offers_pipe_bend_python_reference(self) -> None:
        from tools.oneflow_gui.test_dialog import TestRunnerDialog

        dialog = TestRunnerDialog(self.repository_root)
        try:
            self.assertFalse(dialog.python_development_check.isChecked())
            dialog.python_development_check.setChecked(True)
            self.assertIn("Mesh producers (", dialog.case_database_button.text())
            self.assertIn(
                "stl_to_gmsh_pipe_bend_90_degree",
                {case.case_id for case in dialog._available_database_cases_by_kind["python"]},
            )
            available = select_cases_for_selection_dialog(
                dialog._all_database_cases,
                run_native=False,
                run_python=True,
            )
            self.assertIn(
                "stl_to_gmsh_pipe_bend_90_degree",
                {case.case_id for case in available},
            )
        finally:
            dialog.close()

    def test_pipe_bend_asset_opens_matching_parameter_editor(self) -> None:
        dialog = StlGeometryDialog(
            self.repository_root, asset_id="geometry.pipe_bend.90_degree"
        )
        try:
            self.assertEqual(dialog.geometry.currentData(), "pipe_bend_90_degree")
            self.assertFalse(dialog.pipe_bend_group.isHidden())
            self.assertTrue(dialog.cylinder_group.isHidden())
            self.assertEqual(dialog.pipe_bend_radius.text(), "0.5")
            self.assertEqual(dialog.pipe_bend_bend_radius.text(), "1.0")
            self.assertEqual(dialog.pipe_bend_angle.text(), "90")
        finally:
            dialog.close()

    def test_generate_pipe_bend_stl_and_manifest_from_geometry_workbench(self) -> None:
        from types import SimpleNamespace

        with tempfile.TemporaryDirectory() as directory:
            workspace = Path(directory) / "mesh-generation"
            with patch(
                "tools.oneflow_gui.mesh_generation_dialog.UserDataPaths.discover",
                return_value=SimpleNamespace(mesh_generation=workspace),
            ):
                dialog = StlGeometryDialog(self.repository_root)
                try:
                    dialog.geometry.setCurrentIndex(
                        dialog.geometry.findData("pipe_bend_90_degree")
                    )
                    self.assertFalse(dialog.pipe_bend_group.isHidden())
                    self.assertIn("not solid walls", dialog.patch_note.text())
                    output = Path(directory) / "pipe_bend_90_degree.stl"
                    dialog.output.setText(str(output))
                    dialog._generate()
                    self.assertTrue(output.is_file())
                    manifest_path = output.with_suffix(".geometry.json")
                    self.assertTrue(manifest_path.is_file())
                    manifest = json.loads(manifest_path.read_text(encoding="utf-8"))
                    self.assertEqual(manifest["asset_id"], "geometry.pipe_bend.90_degree")
                    self.assertTrue(manifest["surface"]["watertight"])
                    self.assertLess(manifest["surface"]["relative_volume_error"], 0.01)
                    region_manifest = json.loads(
                        (output.parent / "region_manifest.json").read_text(encoding="utf-8")
                    )
                    self.assertEqual(
                        set(region_manifest["regions"]), {"wall", "inflow", "outflow"}
                    )
                    self.assertEqual(
                        region_manifest["closed_surface_sha256"],
                        manifest["stl_sha256"],
                    )
                    self.assertEqual(len(manifest["patch_triangle_indices"]["inflow"]), 48)
                    self.assertEqual(len(manifest["patch_triangle_indices"]["outflow"]), 48)
                    self.assertEqual(dialog.generated_geometry, "pipe_bend_90_degree")
                    self.assertEqual(dialog.generated_stl, output.resolve())
                    self.assertTrue(dialog.open_gmsh_button.isEnabled())
                    self.assertIn("inflow", dialog.result_view.toPlainText())
                    self.assertIn("outflow", dialog.result_view.toPlainText())
                    self.assertIn("Region manifest:", dialog.result_view.toPlainText())
                    self.assertIn("wall:", dialog.result_view.toPlainText())
                    project = create_mesh_project_from_stl(
                        self.repository_root, output, "pipe-bend-ui"
                    )
                    self.assertTrue(
                        (project["stl_path"].parent / "region_manifest.json").is_file()
                    )
                    gmsh_dialog = StlToGmshDialog(
                        self.repository_root, project=project
                    )
                    try:
                        self.assertEqual(
                            gmsh_dialog.geometry_preset.currentData(),
                            "pipe_bend_90_degree",
                        )
                        self.assertFalse(gmsh_dialog.geometry_preset.isEnabled())
                        self.assertFalse(gmsh_dialog.boundary_name.isEnabled())
                        self.assertFalse(gmsh_dialog.volume_name.isEnabled())
                        self.assertEqual(gmsh_dialog.stl_path.text(), str(project["stl_path"]))
                        self.assertEqual(
                            gmsh_dialog._mesh_case_id,
                            "stl_to_gmsh_pipe_bend_90_degree",
                        )
                        self.assertEqual(
                            gmsh_dialog.validate_button.text(),
                            "Mesh-to-CFD Validation...",
                        )
                    finally:
                        gmsh_dialog.close()
                finally:
                    dialog.close()

    def test_variable_diameter_pipe_is_registered_in_stl_to_gmsh_gui(self) -> None:
        from types import SimpleNamespace
        from tools.oneflow_gui.mesh_stage_registry import discover_mesh_stage_cases

        definition = next(
            item for item in discover_mesh_stage_cases(self.repository_root)
            if item["id"] == "pipe_straight_variable_diameter"
        )
        with tempfile.TemporaryDirectory() as directory:
            workspace = Path(directory) / "mesh-generation"

            def fake_run(command, **kwargs):
                output = Path(command[command.index("--output") + 1])
                output.parent.mkdir(parents=True, exist_ok=True)
                output.write_bytes(b"test variable-diameter STL")
                return SimpleNamespace(returncode=0, stdout="", stderr="")

            with (
                patch(
                    "tools.oneflow_gui.mesh_generation_dialog.UserDataPaths.discover",
                    return_value=SimpleNamespace(mesh_generation=workspace),
                ),
                patch(
                    "tools.oneflow_gui.mesh_generation_dialog.subprocess.run",
                    side_effect=fake_run,
                ) as run,
            ):
                dialog = StlToGmshDialog(self.repository_root)
                try:
                    index = dialog.geometry_preset.findData(definition["id"])
                    self.assertGreaterEqual(index, 0)
                    self.assertEqual(
                        dialog.geometry_preset.itemText(index),
                        "Straight Pipe (Variable Diameter) STL",
                    )
                    dialog.geometry_preset.setCurrentIndex(index)
                    stl = Path(dialog.stl_path.text())
                    self.assertEqual(
                        stl,
                        workspace / "generated_stl" / definition["id"]
                        / "variable_diameter_pipe.stl",
                    )
                    self.assertTrue(stl.is_file())
                    self.assertEqual(run.call_count, 1)
                    self.assertIn("--profile", run.call_args.args[0])
                    self.assertEqual(
                        dialog._mesh_case_id,
                        "stl_to_gmsh_generic_3d_mesh_handoff",
                    )
                    self.assertEqual(
                        dialog.output_path.text(),
                        str(workspace / definition["id"] / f"{definition['id']}.msh"),
                    )
                    self.assertFalse(dialog.boundary_name.isEnabled())
                    self.assertFalse(dialog.volume_name.isEnabled())
                    self.assertEqual(dialog.density.currentData(), "coarse")
                    self.assertEqual(dialog.mesh_size.text(), "0.4")
                    self.assertIn("--mesh-size 0.4", dialog.command_view.toPlainText())
                    self.assertIn(str(stl), dialog.command_view.toPlainText())
                finally:
                    dialog.close()


class RectangularCBendStlToGmshPresetTest(unittest.TestCase):
    def test_rectangular_c_bend_is_available_in_stl_to_gmsh_presets(self):
        from tools.oneflow_gui.mesh_stage_registry import discover_mesh_stage_cases

        root = Path(__file__).resolve().parents[2]
        cases = discover_mesh_stage_cases(root)
        definition = next(
            item for item in cases
            if item["id"] == "variable_section_duct_rectangular_c_bend_diffuser"
        )
        self.assertTrue(any(
            stage["id"] == "stl" and stage["status"] == "READY"
            for stage in definition["stages"]
        ))
        dialog = StlToGmshDialog(root)
        try:
            index = dialog.geometry_preset.findData(
                "variable_section_duct_rectangular_c_bend_diffuser"
            )
            self.assertGreaterEqual(index, 0)
            self.assertIn("Rectangular C-Bend Diffuser", dialog.geometry_preset.itemText(index))
        finally:
            dialog.close()



def load_tests(
    loader: unittest.TestLoader,
    standard_tests: unittest.TestSuite,
    pattern: str | None,
) -> unittest.TestSuite:
    """Run this module's GUI tests in isolated, ordered functional groups."""
    from tools.oneflow_gui.mesh_generation_dialog_test_groups import build_grouped_test_suite

    return build_grouped_test_suite()


if __name__ == "__main__":
    unittest.main()

