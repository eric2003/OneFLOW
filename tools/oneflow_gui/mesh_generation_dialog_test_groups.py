"""Ordered, isolated test groups for the Mesh Generation Workbench GUI suite.

Each group runs in its own Python process. A group must pass before the next
one starts; failures and timeouts stop the sequence immediately.
"""

from __future__ import annotations

import subprocess
import sys
import unittest
from pathlib import Path

TEST_MODULE = "tools.oneflow_gui.test_mesh_generation_dialog"
REPOSITORY_ROOT = Path(__file__).resolve().parents[2]
GROUP_TIMEOUT_SECONDS = 120

# Keep functional areas together. Every test method in the source module must
# appear exactly once; the membership check below makes drift explicit.
TEST_GROUPS: tuple[tuple[str, tuple[tuple[str, str], ...]], ...] = (
    (
        "registration and workbench navigation",
        (
            ("MeshGenerationDialogTest", "test_registered_s_bend_entry_and_incremental_stage_contract"),
            ("MeshGenerationDialogTest", "test_rectangular_straight_diffuser_is_registered_as_config_driven_mesh_stage"),
            ("MeshGenerationDialogTest", "test_straight_rectangular_duct_is_available_as_mesh_generation_preset"),
            ("MeshGenerationDialogTest", "test_rectangular_duct_workbench_exposes_four_route_commands"),
            ("MeshGenerationDialogTest", "test_rectangular_straight_diffuser_workbench_exposes_four_configured_routes"),
            ("MeshGenerationDialogTest", "test_mesh_generation_exposes_pipe_tee_routes_and_three_port_modes"),
            ("MeshGenerationDialogTest", "test_home_window_exposes_mesh_generation_as_single_entry"),
            ("MeshGenerationDialogTest", "test_mesh_generation_hub_exposes_layout_and_stl_tools"),
            ("MeshGenerationDialogTest", "test_progressive_mesh_cases_are_visible_in_a_group_before_geometry_library"),
            ("MeshGenerationDialogTest", "test_stl_to_gmsh_exposes_registered_s_bend_and_uses_stage_json_generator"),
            ("MeshGenerationDialogTest", "test_stl_to_gmsh_geometry_presets_include_generated_pipe_bend"),
            ("MeshGenerationDialogTest", "test_development_case_selector_offers_pipe_bend_python_reference"),
            ("MeshGenerationDialogTest", "test_variable_diameter_pipe_is_registered_in_stl_to_gmsh_gui"),
            ("RectangularCBendStlToGmshPresetTest", "test_rectangular_c_bend_is_available_in_stl_to_gmsh_presets"),
        ),
    ),
    (
        "geometry library and asset generation",
        (
            ("MeshGenerationDialogTest", "test_geometry_library_is_available_from_mesh_generation"),
            ("MeshGenerationDialogTest", "test_geometry_library_asset_opens_matching_parameter_editor"),
            ("MeshGenerationDialogTest", "test_geometry_library_exposes_pipe_bend_parameter_editor"),
            ("MeshGenerationDialogTest", "test_generate_stl_geometry_dialog_creates_cylinder_and_manifest"),
            ("MeshGenerationDialogTest", "test_generate_pipe_bend_stl_and_manifest_from_geometry_workbench"),
            ("MeshGenerationDialogTest", "test_geometry_dialog_settings_are_scrollable_on_short_screens"),
            ("MeshGenerationDialogTest", "test_geometry_parameter_panels_are_independent_and_retain_values"),
            ("MeshGenerationDialogTest", "test_pipe_bend_asset_opens_matching_parameter_editor"),
            ("MeshGenerationDialogTest", "test_region_surface_topology_is_exposed_for_manifest_backed_stl"),
            ("MeshGenerationDialogTest", "test_stl_dialog_displays_reconstruction_method_and_mesh_report"),
            ("MeshGenerationDialogTest", "test_stl_dialog_starts_with_repository_unit_sphere_fixture"),
        ),
    ),
    (
        "geometry preset switching and route integration",
        (
            ("MeshGenerationDialogTest", "test_closed_shell_preset_resets_project_validation_to_generic_handoff"),
            ("MeshGenerationDialogTest", "test_cylinder_geometry_preset_uses_bundled_standard_grid_asset"),
            ("MeshGenerationDialogTest", "test_generated_cylinder_can_open_region_aware_stl_to_gmsh"),
            ("MeshGenerationDialogTest", "test_geometry_preset_switches_stl_output_and_validation_case"),
            ("MeshGenerationDialogTest", "test_invalid_cylinder_asset_rolls_back_preset_and_keeps_input_consistent"),
            ("MeshGenerationDialogTest", "test_pipe_tee_operating_mode_assigns_symmetric_physical_groups"),
            ("MeshGenerationDialogTest", "test_stl_to_gmsh_pipe_bend_preset_generates_user_workspace_input"),
            ("MeshGenerationDialogTest", "test_stl_to_gmsh_pipe_tee_preset_generates_mode_aware_user_workspace_input"),
        ),
    ),
    (
        "mesh validation workbench",
        (
            ("MeshGenerationDialogTest", "test_mesh_validation_case_tree_uses_language_groups_and_one_selection_column"),
            ("MeshGenerationDialogTest", "test_mesh_validation_dialog_reconstructs_report_views"),
            ("MeshGenerationDialogTest", "test_mesh_validation_dialog_recovers_run_directory_without_report"),
            ("MeshGenerationDialogTest", "test_mesh_validation_language_shortcuts_select_producer_leaves"),
            ("MeshGenerationDialogTest", "test_mesh_validation_multi_language_producers_are_opt_in_by_default"),
            ("MeshGenerationDialogTest", "test_mesh_validation_worker_persists_console_log_and_links_report"),
            ("MeshGenerationDialogTest", "test_validate_current_mesh_opens_single_mesh_validation_mode"),
        ),
    ),
    (
        "mesh project and artifact lifecycle",
        (
            ("MeshGenerationDialogTest", "test_generic_cut_region_artifacts_are_copied_into_mesh_project"),
            ("MeshGenerationDialogTest", "test_open_mesh_project_displays_geometry_lineage"),
            ("MeshGenerationDialogTest", "test_project_settings_can_be_edited_and_saved_without_running_gmsh"),
        ),
    ),
    (
        "STL commands, surface tools, and CLI defaults",
        (
            ("MeshGenerationDialogTest", "test_generic_surface_cut_dialog_exposes_plane_controls_and_cli"),
            ("MeshGenerationDialogTest", "test_gmsh_can_be_discovered_from_environment_without_cli_argument"),
            ("MeshGenerationDialogTest", "test_stl_dialog_builds_coarse_medium_and_fine_commands"),
            ("MeshGenerationDialogTest", "test_stl_dialog_builds_custom_size_range_and_external_gmsh_command"),
            ("MeshGenerationDialogTest", "test_stl_dialog_rejects_invalid_custom_size_bounds"),
            ("MeshGenerationDialogTest", "test_volume_mesh_cli_has_beginner_friendly_defaults"),
        ),
    ),
)


def _validate_group_membership() -> None:
    from tools.oneflow_gui import test_mesh_generation_dialog as tests

    declared = [
        (class_name, method_name)
        for _group_name, members in TEST_GROUPS
        for class_name, method_name in members
    ]
    if len(declared) != len(set(declared)):
        raise RuntimeError("Mesh Generation Workbench test groups contain duplicate test methods.")

    actual = []
    for class_name in ("MeshGenerationDialogTest", "RectangularCBendStlToGmshPresetTest"):
        test_class = getattr(tests, class_name)
        actual.extend(
            (class_name, name)
            for name in dir(test_class)
            if name.startswith("test_") and callable(getattr(test_class, name))
        )
    missing = sorted(set(actual) - set(declared))
    unknown = sorted(set(declared) - set(actual))
    if missing or unknown:
        raise RuntimeError(
            "Mesh Generation Workbench test-group membership is out of sync: "
            f"missing={missing}; unknown={unknown}"
        )


class _MeshGenerationDialogGroupRunner(unittest.TestCase):
    def test_functional_groups_in_order(self) -> None:
        _validate_group_membership()
        for index, (group_name, members) in enumerate(TEST_GROUPS, start=1):
            test_names = [
                f"{TEST_MODULE}.{class_name}.{method_name}"
                for class_name, method_name in members
            ]
            command = [sys.executable, "-m", "unittest", "-v", *test_names]
            print(
                f"\\n=== Mesh Generation Workbench group {index}/{len(TEST_GROUPS)}: "
                f"{group_name} ({len(test_names)} tests) ===",
                flush=True,
            )
            try:
                completed = subprocess.run(
                    command,
                    cwd=REPOSITORY_ROOT,
                    text=True,
                    stdout=subprocess.PIPE,
                    stderr=subprocess.STDOUT,
                    timeout=GROUP_TIMEOUT_SECONDS,
                    check=False,
                )
            except subprocess.TimeoutExpired as error:
                output = error.stdout or ""
                if isinstance(output, bytes):
                    output = output.decode("utf-8", errors="replace")
                print(output, end="" if output.endswith("\\n") else "\\n", flush=True)
                self.fail(
                    f"Group {index} ({group_name}) exceeded "
                    f"{GROUP_TIMEOUT_SECONDS}s; later groups were not started."
                )

            print(completed.stdout, end="" if completed.stdout.endswith("\\n") else "\\n", flush=True)
            if completed.returncode != 0:
                self.fail(
                    f"Group {index} ({group_name}) failed with exit code "
                    f"{completed.returncode}; later groups were not started."
                )


def build_grouped_test_suite() -> unittest.TestSuite:
    """Return one parent test that executes each functional group sequentially."""
    return unittest.TestSuite([_MeshGenerationDialogGroupRunner("test_functional_groups_in_order")])
