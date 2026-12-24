"""Run the shared, deterministic GUI and runtime contract suite on every OS."""

from __future__ import annotations

import unittest


CONTRACT_MODULES = (
    "tools.oneflow_gui.test_application_settings",
    "tools.oneflow_gui.test_background_project_runner",
    "tools.oneflow_gui.test_background_task_host",
    "tools.oneflow_gui.test_process_identity",
    "tools.oneflow_gui.test_background_task_manager",
    "tools.oneflow_gui.test_background_task_registry",
    "tools.oneflow_gui.test_file_lock",
    "tools.oneflow_gui.test_executable_discovery",
    "tools.oneflow_gui.test_gmsh_runtime",
    "tools.oneflow_gui.test_launcher",
    "tools.oneflow_gui.test_python_runtime",
    "tools.oneflow_gui.test_workbench_startup",
    "tools.oneflow_gui.test_mesh_project",
    "tools.oneflow_gui.test_mesh_validation",
    "tools.oneflow_gui.test_path_utils",
    "tools.oneflow_gui.test_process_control",
    "tools.oneflow_gui.test_run_environment_evidence",
    "tools.oneflow_gui.test_runtime_environment",
    "tools.oneflow_gui.test_runtime_capabilities",
    "tools.oneflow_gui.test_runner_process",
    "tools.oneflow_gui.test_user_data_paths",
    "tools.oneflow_gui.test_workflow_process",
    "tools.oneflow_gui.test_platform_boundary",
    "tools.oneflow_gui.test_desktop_integration",
    "tools.oneflow_gui.test_source_editor",
    "tools.oneflow_gui.test_test_runner",
    "tools.oneflow_gui.test_case_repository",
    "tools.oneflow_gui.test_mesh_layout_projects",
    "tools.oneflow_gui.test_parameter_document",
    "tools.oneflow_gui.test_parameter_model",
    "tools.oneflow_gui.test_parameter_resolution",
    "tools.oneflow_gui.test_project_templates",
    "tools.oneflow_gui.test_workflow_case_runtime",
    "tools.oneflow_gui.test_workflow_execution",
    "tools.oneflow_gui.test_workflow_graph_runner",
    "tools.oneflow_gui.test_workflow_plan",
)


def main() -> int:
    loader = unittest.TestLoader()
    suite = unittest.TestSuite(
        loader.loadTestsFromName(module_name) for module_name in CONTRACT_MODULES
    )
    result = unittest.TextTestRunner(verbosity=2).run(suite)
    return 0 if result.wasSuccessful() else 1


if __name__ == "__main__":
    raise SystemExit(main())
