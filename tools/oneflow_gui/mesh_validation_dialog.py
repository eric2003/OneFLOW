"""Dedicated Qt workbench for end-to-end Mesh-to-CFD validation."""

from __future__ import annotations

import hashlib
import json
import os
import re
import shutil
import subprocess
import sys
import threading
import uuid
from datetime import datetime, timezone
from pathlib import Path

from PySide6.QtCore import QThread, Signal, Qt, QUrl
from PySide6.QtGui import QDesktopServices
from PySide6.QtWidgets import (
    QComboBox, QDialog, QFormLayout, QHBoxLayout, QHeaderView, QLabel,
    QFileDialog, QMessageBox, QPlainTextEdit, QProgressBar, QPushButton,
    QSpinBox, QSplitter, QTabWidget, QTreeWidget, QTreeWidgetItem,
    QVBoxLayout, QWidget,
)

from .command_line import format_command_arguments
from .execution_progress import parse_progress_event
from tools.verification.implementation_detection import scan_implementation_logs

from grid.stl_to_gmsh.run_report import write_run_report

from .executable_discovery import executable_candidates
from .mesh_validation import (
    cfd_template_choices, existing_mesh_case_paths, mesh_case_group_categories,
    mesh_case_implementation_language, mesh_case_implementation_options,
    mesh_case_runtime_arguments, mesh_case_lifecycle_summary,
    mesh_case_requires_oneflow_executable, progressive_mesh_case_summaries,
    run_report_stage_rows, native_mesh_validation_rows,
    geometry_lineage_rows, mesh_validation_workspace,
    _collect_run_artifacts, _artifact_file_state,
    recover_mesh_validation_run, list_mesh_validation_runs,
)
from .process_control import process_group_options, terminate_process_tree
from .user_data_paths import UserDataPaths


class MeshValidationWorker(QThread):
    """Run all selected validation Cases, continuing after individual failures."""

    output_line = Signal(str)
    progress_event = Signal(dict)
    completed = Signal(bool, str)
    report_ready = Signal(str, object)

    def __init__(
        self, commands: list[tuple[str, tuple[str, ...], Path]],
        log_directory: Path, directory_log_path: Path | None = None,
    ) -> None:
        super().__init__()
        self._commands = commands
        self._log_directory = Path(log_directory)
        self._directory_log_path = (
            Path(directory_log_path) if directory_log_path is not None
            else self._log_directory.parent / "_validation-output-directories.log"
        )
        self._recorded_stage_directories: set[str] = set()
        self._cancel = threading.Event()
        self._process: subprocess.Popen[str] | None = None
        self._lock = threading.Lock()

    def request_stop(self) -> None:
        self._cancel.set()
        with self._lock:
            process = self._process
        if process is not None:
            terminate_process_tree(process)

    def run(self) -> None:
        passed: list[str] = []
        failed: list[str] = []
        self._log_directory.mkdir(parents=True, exist_ok=True)
        self._directory_log_path.parent.mkdir(parents=True, exist_ok=True)
        self._directory_log_path.write_text("", encoding="utf-8", newline="\n")
        for label, arguments, working_directory in self._commands:
            if self._cancel.is_set():
                break
            safe_label = re.sub(r"[^A-Za-z0-9_.-]+", "_", label).strip("._") or "case"
            log_path = self._log_directory / f"{safe_label}-{uuid.uuid4().hex[:12]}.log"
            case_output: list[str] = []
            progress_events: list[dict] = []
            with log_path.open("w", encoding="utf-8", newline="\n") as log_stream:
                def record(line: str) -> None:
                    log_stream.write(line + "\n")
                    log_stream.flush()
                    self.output_line.emit(line)

                record(f"=== {label} ===")
                record("Started (UTC): " + datetime.now(timezone.utc).isoformat())
                record("Working directory: " + str(working_directory))
                command_text = format_command_arguments(arguments)
                record("Command: " + command_text)
                try:
                    with subprocess.Popen(
                        list(arguments), cwd=working_directory,
                        stdout=subprocess.PIPE, stderr=subprocess.STDOUT,
                        text=True, encoding="utf-8", errors="replace", bufsize=1,
                        **process_group_options(),
                    ) as process:
                        with self._lock:
                            self._process = process
                        try:
                            if process.stdout is not None:
                                for line in process.stdout:
                                    rendered_line = line.rstrip("\r\n")
                                    case_output.append(rendered_line)
                                    event = parse_progress_event(rendered_line)
                                    if event is not None:
                                        progress_events.append(event)
                                        stage_directory = event.get("stage_directory")
                                        if isinstance(stage_directory, str) and stage_directory.strip():
                                            directory = str(Path(stage_directory).expanduser())
                                            if directory not in self._recorded_stage_directories:
                                                self._recorded_stage_directories.add(directory)
                                                with self._directory_log_path.open(
                                                    "a", encoding="utf-8", newline="\n"
                                                ) as directory_log:
                                                    directory_log.write(directory + os.sep + "\n")
                                        log_stream.write(rendered_line + "\n")
                                        log_stream.flush()
                                        self.progress_event.emit(event)
                                    else:
                                        record(rendered_line)
                                    if self._cancel.is_set():
                                        terminate_process_tree(process)
                                        break
                            return_code = process.wait()
                        finally:
                            with self._lock:
                                if self._process is process:
                                    self._process = None
                except OSError as error:
                    record(f"ERROR: {error}")
                    self.output_line.emit(f"Full execution log: {log_path}")
                    failed.append(label)
                    continue
                if self._cancel.is_set():
                    record("Run cancelled before report finalization.")
                    break
                report_path = next(
                    (
                        Path(line.strip().split(": ", 1)[1]).expanduser()
                        for line in reversed(case_output)
                        if line.strip().startswith("report: ")
                    ),
                    None,
                )
                report = None
                if report_path is not None and report_path.is_file():
                    try:
                        report = json.loads(report_path.read_text(encoding="utf-8"))
                    except (OSError, json.JSONDecodeError) as error:
                        record(f"WARNING: cannot read run report: {error}")
                outcome = "PASSED" if return_code == 0 else f"FAILED (exit {return_code})"
                record(f"{outcome}: {label}")
                record("Finished (UTC): " + datetime.now(timezone.utc).isoformat())
            if isinstance(report, dict) and report.get("schema") == "oneflow.run-report":
                durable_log = log_path
                if report_path is not None:
                    durable_log = report_path.parent / "mesh-validation-console.log"
                    try:
                        durable_log.parent.mkdir(parents=True, exist_ok=True)
                        shutil.copy2(log_path, durable_log)
                        log_path.unlink(missing_ok=True)
                    except OSError:
                        durable_log = log_path
                console_reference = str(durable_log)
                if report_path is not None:
                    try:
                        console_reference = durable_log.relative_to(report_path.parent).as_posix()
                    except ValueError:
                        pass
                execution = report.setdefault("execution", {})
                execution.update({
                    "command": list(arguments),
                    "working_directory": str(working_directory),
                    "console_log": console_reference,
                    "return_code": return_code,
                    "progress_events": progress_events,
                })
                report.setdefault("artifacts", {})["console_log"] = console_reference
                if report_path is not None:
                    report["artifacts"]["files"] = _collect_run_artifacts(
                        report_path.parent, report_path
                    )
                if report_path is not None:
                    try:
                        write_run_report(report_path, report)
                    except OSError as error:
                        self.output_line.emit(f"WARNING: cannot update report with console log: {error}")
                self.report_ready.emit(label, report)
            else:
                self.output_line.emit(
                    f"WARNING: no structured run report was found; full log: {log_path}"
                )
            if return_code == 0:
                passed.append(label)
            else:
                failed.append(label)
        cancelled = self._cancel.is_set()
        summary = [
            "Mesh-to-CFD Validation summary:",
            f"  Selected: {len(self._commands)}",
            f"  Passed: {len(passed)}",
            f"  Failed: {len(failed)}",
            f"  Not run: {len(self._commands) - len(passed) - len(failed)}",
        ]
        if failed:
            summary.append("  Failed Cases: " + ", ".join(failed))
        if cancelled:
            summary.append("  Run cancelled.")
        self.completed.emit(not failed and not cancelled, "\n".join(summary))

class MeshValidationDialog(QDialog):
    """Select mesh Cases and run their declared validation milestone."""

    def __init__(
        self, repository_root: Path, *, executable: str = "",
        mesh_file: Path | None = None, project_directory: Path | None = None,
        mesh_case_id: str = "stl_to_gmsh_sphere_automatic_tetrahedra",
        operating_mode: str | None = None,
        stage_root: Path | None = None,
        parent=None,
    ) -> None:
        super().__init__(parent)
        self._repository_root = Path(repository_root).resolve()
        self._worker: MeshValidationWorker | None = None
        self._mesh_file = Path(mesh_file).expanduser().resolve() if mesh_file else None
        self._project_directory = (
            Path(project_directory).expanduser().resolve()
            if project_directory else (self._mesh_file.parent if self._mesh_file else None)
        )
        self._mesh_case_id = mesh_case_id
        self._stage_root = Path(stage_root).expanduser().resolve() if stage_root else None
        self.setWindowTitle("Mesh-to-CFD Validation")
        self.resize(1180, 760)
        self.setMinimumSize(900, 620)

        layout = QVBoxLayout(self)
        introduction = QLabel(
            "Validate the current MSH file without regenerating it. The mesh is "
            "copied into an isolated run directory, then passed through CGNS "
            "conversion and OneFLOW ingestion. The CFD stage is a short runtime "
            "smoke test, not a numerical-accuracy claim."
            if self._mesh_file is not None else
            "Select geometry producers from separate Python, Hybrid, and C++ branches. "
            "Each branch lists only the routes it actually implements; selecting "
            "multiple branches runs independent Cases. "
            "Existing Gmsh mesh "
            "produced in the Mesh Generation workbench can also be selected. Cases with an "
            "incremental lifecycle contract show their current verification "
            "milestone beside the name; hover for implemented and planned stages. "
            "Only stages in the declared milestone are executed. Cases without a "
            "lifecycle contract retain the complete legacy workflow. Existing "
            "meshes are listed separately under Existing Gmsh Mesh; for 3D meshes, "
            "the consumer dimension is adjusted. A CFD smoke test is not a claim "
            "of numerical accuracy. Re-running a Case clears only its previous "
            "validation directory."
        )
        introduction.setWordWrap(True)
        layout.addWidget(introduction)
        catalog_path = self._repository_root / "grid" / "case_catalog.json"
        catalog_bytes = catalog_path.read_bytes()
        catalog_data = json.loads(catalog_bytes.decode("utf-8"))
        target_case_id = "stl_to_gmsh_pipe_tee_square_duct_generic_planar_cut"
        target_entry = next(
            (entry for entry in catalog_data.get("cases", [])
             if entry.get("id") == target_case_id),
            None,
        )
        grouped_ids = {
            case_id
            for _, categories in mesh_case_group_categories(self._repository_root)
            for _, choices in categories
            for case_id, _ in choices
        }
        catalog_status = (
            "Square Generic Planar Cut: FOUND in catalog; "
            + ("INCLUDED in GUI grouping" if target_case_id in grouped_ids
               else "MISSING from GUI grouping")
            if target_entry is not None
            else "Square Generic Planar Cut: MISSING from this catalog"
        )
        catalog_summary = (
            f"Catalog SHA-256: {hashlib.sha256(catalog_bytes).hexdigest()[:16]} | "
            f"{catalog_status}"
        )
        self.repository_catalog_label = QLabel(
            "Catalog: " + str(catalog_path) + "\\n" + catalog_summary
        )
        self.repository_catalog_label.setObjectName("repository_catalog_label")
        self.repository_catalog_label.setWordWrap(True)
        self.repository_catalog_label.setTextInteractionFlags(
            Qt.TextInteractionFlag.TextSelectableByMouse
        )
        self.repository_catalog_label.setToolTip(
            "Shows the exact catalog file fingerprint and whether the Square Duct Generic Planar Cut entry reaches the GUI grouping."
        )
        layout.addWidget(self.repository_catalog_label)

        self.current_mesh_label = QLabel(
            "Current mesh: " + str(self._mesh_file) if self._mesh_file is not None else ""
        )
        self.current_mesh_label.setWordWrap(True)
        if self._mesh_file is not None:
            layout.addWidget(self.current_mesh_label)

        self.case_tree = QTreeWidget()
        # Language is a first-class branch: every leaf is one independently
        # registered Case/producer pair, never a shared row with two checkboxes.
        self.case_tree.setColumnCount(1)
        self.case_tree.setHeaderLabels(["Mesh Case / Geometry Producer"])
        self.case_tree.setRootIsDecorated(True)
        self.case_tree.setAlternatingRowColors(True)
        self.case_tree.header().setSectionResizeMode(0, QHeaderView.ResizeMode.Stretch)
        self._case_items: dict[str, list[QTreeWidgetItem]] = {}
        try:
            dimension_groups = mesh_case_group_categories(self._repository_root)
            for dimension_label, categories in dimension_groups:
                dimension_item = QTreeWidgetItem(self.case_tree, [dimension_label])
                dimension_item.setFlags(
                    dimension_item.flags() | Qt.ItemFlag.ItemIsUserCheckable
                )
                for category_label, choices in categories:
                    category_item = QTreeWidgetItem(dimension_item, [category_label])
                    category_item.setFlags(
                        category_item.flags() | Qt.ItemFlag.ItemIsUserCheckable
                    )
                    language_items: dict[str, QTreeWidgetItem] = {}
                    for case_id, title in choices:
                        options = mesh_case_implementation_options(
                            self._repository_root, case_id
                        )
                        if options:
                            producers = []
                            for implementation_id, implementation_label, _ in options:
                                descriptor = (implementation_id + " " + implementation_label).lower()
                                if implementation_id == "hybrid" or "hybrid" in descriptor:
                                    language = "Hybrid"
                                elif implementation_id == "cpp" or implementation_label.strip().lower() == "c++":
                                    language = "C++"
                                elif "python" in descriptor:
                                    language = "Python"
                                elif "cpp" in descriptor or "native" in descriptor:
                                    language = "C++"
                                else:
                                    raise ValueError(
                                        f"Unsupported geometry implementation label for "
                                        f"{case_id!r}: {implementation_label!r}"
                                    )
                                producers.append((language, implementation_id, implementation_label))
                        else:
                            entry_kind = (
                                "existing_mesh"
                                if category_label == "Existing Gmsh Mesh"
                                else None
                            )
                            if entry_kind:
                                producers = [("Existing Mesh", None, "")]
                            else:
                                # Older catalog entries predate explicit implementation
                                # metadata. Preserve their declared language/title.
                                language = mesh_case_implementation_language(
                                    self._repository_root, case_id
                                )
                                producers = [(language, None, "")]

                        for language, implementation_id, implementation_label in producers:
                            language_item = language_items.get(language)
                            if language_item is None:
                                language_item = QTreeWidgetItem(category_item, [language])
                                language_item.setFlags(
                                    language_item.flags() | Qt.ItemFlag.ItemIsUserCheckable
                                )
                                language_items[language] = language_item
                            item_title = title
                            for redundant in (
                                " (Python Reference)",
                                " (Native C++)",
                                " (Python / C++)",
                            ):
                                item_title = item_title.replace(redundant, "")
                            if implementation_id is not None:
                                item_title = f"{item_title} ({language})"
                            item = QTreeWidgetItem(language_item, [item_title])
                            unavailable = any(
                                f"({status.lower()})" in implementation_label.lower()
                                for status in ("Not Implemented", "Blocked", "Not Applicable")
                            )
                            if unavailable:
                                item.setDisabled(True)
                            else:
                                item.setFlags(item.flags() | Qt.ItemFlag.ItemIsUserCheckable)
                            item.setData(0, Qt.ItemDataRole.UserRole, case_id)
                            item.setData(0, Qt.ItemDataRole.UserRole + 1, implementation_id)
                            item.setData(0, Qt.ItemDataRole.UserRole + 2, not unavailable)
                            item.setCheckState(
                                0,
                                Qt.CheckState.Unchecked
                                if unavailable or sum(
                                    "(not implemented)" not in option[1].lower()
                                    and "(blocked)" not in option[1].lower()
                                    and "(not applicable)" not in option[1].lower()
                                    for option in options
                                ) > 1
                                else Qt.CheckState.Checked,
                            )
                            lifecycle = mesh_case_lifecycle_summary(
                                self._repository_root, case_id
                            )
                            tooltip = title
                            if unavailable:
                                tooltip += (
                                    "\nThis implementation is declared for catalog completeness "
                                    "but its current status does not permit execution."
                                )
                            if lifecycle:
                                tooltip += "\n" + str(lifecycle)
                            item.setToolTip(0, tooltip)
                            self._case_items.setdefault(case_id, []).append(item)
                    for language_item in language_items.values():
                        self._refresh_ancestor_states(language_item)
                if dimension_label == "3D":
                    progressive_cases = progressive_mesh_case_summaries(
                        self._repository_root
                    )
                    if progressive_cases:
                        progressive_category = QTreeWidgetItem(dimension_item, ["Progressive Mesh Cases"])
                        progressive_category.setToolTip(
                            0, "Registered geometry cases whose STL stage is ready "
                            "but which are not yet executable MSH validation Cases."
                        )
                        for progressive_case in progressive_cases:
                            stage_summary = ", ".join(
                                f"{label}: {status}"
                                for label, status in progressive_case["stages"]
                            )
                            item = QTreeWidgetItem(
                                progressive_category,
                                [f'{progressive_case["title"]} [STL ready; Gmsh/CFD stages pending]'],
                            )
                            item.setToolTip(
                                0, progressive_case["description"]
                                + "\n\nStage status: " + stage_summary
                                + "\nThis entry is informational and cannot be run "
                                "as a Mesh-to-CFD validation Case yet."
                            )
                            item.setFlags(
                                item.flags() & ~Qt.ItemFlag.ItemIsEnabled
                                & ~Qt.ItemFlag.ItemIsUserCheckable
                            )
                        progressive_category.setExpanded(True)
            self.case_tree.itemChanged.connect(self._update_group_state)
            self.case_tree.expandToDepth(2)
        except (OSError, ValueError, KeyError) as error:
            self.case_tree.setEnabled(False)
            layout.addWidget(QLabel(f"Mesh Case catalog unavailable: {error}"))
        self.case_tree.setMinimumHeight(180)
        details_panel = QWidget(self)
        content_layout = QVBoxLayout(details_panel)
        content_layout.setContentsMargins(0, 0, 0, 0)
        splitter = QSplitter(Qt.Orientation.Vertical, self)
        splitter.setChildrenCollapsible(False)
        splitter.setHandleWidth(7)
        splitter.addWidget(self.case_tree)
        splitter.addWidget(details_panel)
        splitter.setStretchFactor(0, 3)
        splitter.setStretchFactor(1, 2)
        splitter.setSizes([330, 370])
        layout.addWidget(splitter, 1)
        self.case_tree.setVisible(self._mesh_file is None)

        selection_actions = QHBoxLayout()
        select_all = QPushButton("Select all Cases")
        select_all.clicked.connect(lambda: self._set_all(True))
        select_none = QPushButton("Select no Cases")
        select_none.clicked.connect(lambda: self._set_all(False))
        cpp_only = QPushButton("C++ only")
        cpp_only.clicked.connect(lambda: self._set_language_selection("C++", True))
        hybrid_only = QPushButton("Hybrid only")
        hybrid_only.clicked.connect(lambda: self._set_language_selection("Hybrid", True))
        python_only = QPushButton("Python only")
        python_only.clicked.connect(lambda: self._set_language_selection("Python", True))
        both_implementations = QPushButton("All implementations")
        both_implementations.clicked.connect(lambda: self._set_language_selection(None, True))
        for selection_button in (
            select_all, select_none, cpp_only, hybrid_only,
            python_only, both_implementations
        ):
            selection_button.setFixedHeight(26)
            selection_button.setStyleSheet("padding: 2px 8px;")
        selection_actions.addWidget(select_all)
        selection_actions.addWidget(select_none)
        selection_actions.addSpacing(12)
        selection_actions.addWidget(cpp_only)
        selection_actions.addWidget(hybrid_only)
        selection_actions.addWidget(python_only)
        selection_actions.addWidget(both_implementations)
        selection_actions.addStretch(1)
        content_layout.addLayout(selection_actions)
        for selection_button in (
            select_all, select_none, cpp_only, hybrid_only,
            python_only, both_implementations
        ):
            selection_button.setVisible(self._mesh_file is None)

        form = QFormLayout()
        form.setFieldGrowthPolicy(QFormLayout.FieldGrowthPolicy.ExpandingFieldsGrow)
        self.executable_combo = QComboBox()
        self.executable_combo.setEditable(True)
        self.executable_combo.setSizeAdjustPolicy(
            QComboBox.SizeAdjustPolicy.AdjustToMinimumContentsLengthWithIcon
        )
        self.executable_combo.setMinimumContentsLength(28)
        self.executable_combo.setToolTip(
            "Path to the OneFLOW executable. The field can be resized with the dialog."
        )
        self.executable_combo.addItems(
            [str(path) for path in executable_candidates(self._repository_root)]
        )
        if executable:
            self.executable_combo.setEditText(executable)
        elif self.executable_combo.count():
            self.executable_combo.setCurrentIndex(0)
        self.template_combo = QComboBox()
        for template_id, title in cfd_template_choices():
            self.template_combo.addItem(title, template_id)
        self.operating_mode_combo = QComboBox()
        self.operating_mode_combo.addItem(
            "Main-left + branch inlets -> main-right outlet",
            "main_left_branch_inlets",
        )
        self.operating_mode_combo.addItem(
            "Two main-pipe inlets -> branch outlet", "main_inlets"
        )
        self.operating_mode_combo.addItem(
            "Branch inlet -> two main-pipe outlets", "branch_inlet"
        )
        self.operating_mode_combo.setToolTip(
            "Optional geometry runtime setting. A Case receives this value "
            "only when its catalog contract declares the corresponding argument."
        )
        selected_mode_index = self.operating_mode_combo.findData(operating_mode)
        if selected_mode_index >= 0:
            self.operating_mode_combo.setCurrentIndex(selected_mode_index)
        # Implementation choices are stored on each Case tree row; no
        # focus-dependent selector is used.
        self.steps_spin = QSpinBox()
        self.steps_spin.setRange(1, 100000)
        self.steps_spin.setValue(2)
        self.steps_spin.setToolTip("Short CFD solver smoke-test iteration count.")
        self.executable_combo.setPlaceholderText(
            "Required only when selected milestones include OneFLOW stages"
        )
        self.executable_combo.setToolTip(
            "A Python geometry/Gmsh-only milestone does not need OneFLOW. "
            "Select an executable when a selected Case includes conversion, "
            "ingestion, or CFD execution."
        )
        form.addRow("OneFLOW executable (if needed)", self.executable_combo)
        template_label = QLabel("CFD consumer template")
        template_label.setToolTip(
            "For 3D meshes, the runtime dimension is overridden from mesh metadata."
        )
        form.addRow(template_label, self.template_combo)
        form.addRow("Geometry operating mode", self.operating_mode_combo)
        form.addRow("CFD smoke-test steps", self.steps_spin)
        content_layout.addLayout(form)

        workspace = (
            self._stage_root
            if self._stage_root is not None
            else (
                self._project_directory / "validation"
                if self._mesh_file is not None and self._project_directory is not None
                else UserDataPaths.discover().mesh_validation
            )
        )
        self.workspace_label = QLabel("Validation output: waiting for an active Stage.")
        self.workspace_label.setWordWrap(True)
        self.workspace_label.setTextInteractionFlags(Qt.TextInteractionFlag.TextSelectableByMouse)
        workspace_row = QHBoxLayout()
        workspace_row.addWidget(self.workspace_label, 1)
        self.view_directories_button = QPushButton("View directories")
        self.view_directories_button.setToolTip(
            "Open the plain-text list of Stage working directories from the latest run."
        )
        self.view_directories_button.clicked.connect(self._open_directory_log)
        workspace_row.addWidget(self.view_directories_button)
        content_layout.addLayout(workspace_row)
        self.case_tree.itemChanged.connect(
            lambda _item, _column: self._refresh_workspace_label()
        )
        self.operating_mode_combo.currentIndexChanged.connect(
            lambda _index: self._refresh_workspace_label()
        )
        self._refresh_workspace_label()

        self.result_tabs = QTabWidget()
        execution_page = QWidget(self)
        execution_layout = QVBoxLayout(execution_page)
        execution_layout.setContentsMargins(8, 8, 8, 8)
        self.execution_summary = QLabel("No execution is running.")
        self.execution_summary.setWordWrap(True)
        execution_layout.addWidget(self.execution_summary)
        self.execution_progress = QProgressBar()
        self.execution_progress.setRange(0, 100)
        self.execution_progress.setValue(0)
        self.execution_progress.setFormat("Completed workflow stages: %p%")
        execution_layout.addWidget(self.execution_progress)
        self.execution_substage_label = QLabel("No backend substage details yet.")
        self.execution_substage_label.setWordWrap(True)
        execution_layout.addWidget(self.execution_substage_label)
        self.execution_substage_progress = QProgressBar()
        self.execution_substage_progress.setRange(0, 100)
        self.execution_substage_progress.setValue(0)
        self.execution_substage_progress.setFormat("Current backend stage milestones: %p%")
        self.execution_substage_progress.setVisible(False)
        self.execution_substage_label.setVisible(False)
        execution_layout.addWidget(self.execution_substage_progress)
        self.execution_current_stage = QLabel("Waiting for execution events.")
        self.execution_current_stage.setWordWrap(True)
        execution_layout.addWidget(self.execution_current_stage)
        self.execution_stage_tree = QTreeWidget()
        self.execution_stage_tree.setColumnCount(3)
        self.execution_stage_tree.setHeaderLabels(["Case / stage", "Status", "Message"])
        self.execution_stage_tree.setAlternatingRowColors(True)
        self.execution_stage_tree.header().setSectionResizeMode(0, QHeaderView.ResizeMode.Interactive)
        self.execution_stage_tree.header().setSectionResizeMode(1, QHeaderView.ResizeMode.ResizeToContents)
        self.execution_stage_tree.header().setSectionResizeMode(2, QHeaderView.ResizeMode.Stretch)
        execution_layout.addWidget(self.execution_stage_tree, 1)
        self.result_tabs.addTab(execution_page, "Execution")

        summary_page = QWidget(self)
        summary_layout = QVBoxLayout(summary_page)
        summary_layout.setContentsMargins(4, 4, 4, 4)
        self.result_summary = QLabel("No validation results yet.")
        self.result_summary.setWordWrap(True)
        summary_layout.addWidget(self.result_summary)
        self.result_tree = QTreeWidget()
        self.result_tree.setColumnCount(3)
        self.result_tree.setHeaderLabels(["Case / stage", "Status", "Details"])
        self.result_tree.setRootIsDecorated(True)
        self.result_tree.setAlternatingRowColors(True)
        result_header = self.result_tree.header()
        result_header.setSectionResizeMode(0, QHeaderView.ResizeMode.Interactive)
        result_header.setSectionResizeMode(1, QHeaderView.ResizeMode.Interactive)
        result_header.setSectionResizeMode(2, QHeaderView.ResizeMode.Stretch)
        result_header.setStretchLastSection(False)
        result_header.resizeSection(0, 220)
        result_header.resizeSection(1, 100)
        summary_layout.addWidget(self.result_tree, 1)
        self.result_tabs.addTab(summary_page, "Results")

        self.artifact_tree = QTreeWidget()
        self.artifact_tree.setColumnCount(3)
        self.artifact_tree.setHeaderLabels(["Artifact", "Availability", "Path / Details"])
        self.artifact_tree.setAlternatingRowColors(True)
        self.artifact_tree.header().setSectionResizeMode(0, QHeaderView.ResizeMode.Interactive)
        self.artifact_tree.header().setSectionResizeMode(1, QHeaderView.ResizeMode.ResizeToContents)
        self.artifact_tree.header().setSectionResizeMode(2, QHeaderView.ResizeMode.Stretch)
        self.result_tabs.addTab(self.artifact_tree, "Artifacts")
        self._reported_outcomes: list[str] = []

        self.log_view = QPlainTextEdit()
        self.log_view.setReadOnly(True)
        self.log_view.setMaximumBlockCount(20000)
        self.log_view.setPlaceholderText("Validation output will appear here.")
        self.result_tabs.addTab(self.log_view, "Console")

        self.raw_report_view = QPlainTextEdit()
        self.raw_report_view.setReadOnly(True)
        self.raw_report_view.setPlaceholderText("Open a validation report to inspect all recorded fields.")
        self.result_tabs.addTab(self.raw_report_view, "Raw Report")

        history_page = QWidget(self)
        history_layout = QVBoxLayout(history_page)
        history_actions = QHBoxLayout()
        history_actions.addWidget(QLabel("Previous validation runs"))
        history_actions.addStretch(1)
        self.refresh_history_button = QPushButton("Refresh")
        self.refresh_history_button.clicked.connect(self._refresh_run_history)
        history_actions.addWidget(self.refresh_history_button)
        history_layout.addLayout(history_actions)
        self.history_tree = QTreeWidget()
        self.history_tree.setColumnCount(4)
        self.history_tree.setHeaderLabels(["Mesh Case", "Status", "Started (UTC)", "Run directory"])
        self.history_tree.setAlternatingRowColors(True)
        self.history_tree.setRootIsDecorated(False)
        self.history_tree.header().setSectionResizeMode(0, QHeaderView.ResizeMode.Interactive)
        self.history_tree.header().setSectionResizeMode(1, QHeaderView.ResizeMode.ResizeToContents)
        self.history_tree.header().setSectionResizeMode(2, QHeaderView.ResizeMode.ResizeToContents)
        self.history_tree.header().setSectionResizeMode(3, QHeaderView.ResizeMode.Stretch)
        self.history_tree.itemDoubleClicked.connect(self._open_selected_history_run)
        history_layout.addWidget(self.history_tree, 1)
        self.result_tabs.addTab(history_page, "Run History")

        detection_page = QWidget(self)
        detection_layout = QVBoxLayout(detection_page)
        detection_actions = QHBoxLayout()
        detection_actions.addWidget(QLabel("Runtime implementation evidence"))
        detection_actions.addStretch(1)
        self.refresh_implementation_detection_button = QPushButton("Scan")
        self.refresh_implementation_detection_button.clicked.connect(
            self._refresh_implementation_detection
        )
        detection_actions.addWidget(self.refresh_implementation_detection_button)
        detection_layout.addLayout(detection_actions)
        self.implementation_detection_summary = QLabel(
            "Scans existing event logs; folder names are grouping hints only."
        )
        self.implementation_detection_summary.setWordWrap(True)
        detection_layout.addWidget(self.implementation_detection_summary)
        self.implementation_detection_tree = QTreeWidget()
        self.implementation_detection_tree.setColumnCount(5)
        self.implementation_detection_tree.setHeaderLabels(
            ["Implementation / event log", "Classification", "Evidence status",
             "Core languages", "Diagnostics"]
        )
        self.implementation_detection_tree.setAlternatingRowColors(True)
        self.implementation_detection_tree.header().setSectionResizeMode(
            0, QHeaderView.ResizeMode.Interactive
        )
        self.implementation_detection_tree.header().setSectionResizeMode(
            1, QHeaderView.ResizeMode.ResizeToContents
        )
        self.implementation_detection_tree.header().setSectionResizeMode(
            2, QHeaderView.ResizeMode.ResizeToContents
        )
        self.implementation_detection_tree.header().setSectionResizeMode(
            3, QHeaderView.ResizeMode.ResizeToContents
        )
        self.implementation_detection_tree.header().setSectionResizeMode(
            4, QHeaderView.ResizeMode.Stretch
        )
        detection_layout.addWidget(self.implementation_detection_tree, 1)
        self.result_tabs.addTab(detection_page, "Implementation Detection")
        content_layout.addWidget(self.result_tabs, 1)
        self._refresh_workspace_label()
        self._refresh_run_history()
        self._refresh_implementation_detection()

        buttons = QHBoxLayout()
        self.open_run_button = QPushButton("Open Run...")
        self.open_run_button.setToolTip("Reconstruct the result views from an existing mesh-validation-report.json.")
        self.open_run_button.clicked.connect(self._open_run_report)
        buttons.addWidget(self.open_run_button)
        self.recover_run_button = QPushButton("Recover Folder...")
        self.recover_run_button.setToolTip(
            "Rebuild a cautious result view from stage logs and artifacts when the JSON report is missing."
        )
        self.recover_run_button.clicked.connect(self._open_run_directory)
        buttons.addWidget(self.recover_run_button)
        buttons.addStretch(1)
        self.run_button = QPushButton("Run")
        self.run_button.clicked.connect(self._start)
        self.stop_button = QPushButton("Stop")
        self.stop_button.setEnabled(False)
        self.stop_button.clicked.connect(self._stop)
        close_button = QPushButton("Close")
        close_button.clicked.connect(self.close)
        buttons.addWidget(self.run_button)
        buttons.addWidget(self.stop_button)
        buttons.addWidget(close_button)
        content_layout.addLayout(buttons)

    def _refresh_workspace_label(self) -> None:
        """Show the same Case workspace paths that the validation runner will use."""
        if self._stage_root is not None:
            paths = [self._stage_root]
        elif self._mesh_file is not None:
            paths = [
                self._project_directory / "validation"
                if self._project_directory is not None
                else UserDataPaths.discover().mesh_validation
            ]
        else:
            selected = [
                (str(item.data(0, Qt.ItemDataRole.UserRole)),
                 item.data(0, Qt.ItemDataRole.UserRole + 1))
                for items in self._case_items.values()
                for item in items
                if item.checkState(0) == Qt.CheckState.Checked
                and item.data(0, Qt.ItemDataRole.UserRole + 2) is not False
            ]
            paths = []
            operating_mode = self.operating_mode_combo.currentData()
            for case_id, implementation_id in selected:
                try:
                    mode_arguments = mesh_case_runtime_arguments(
                        self._repository_root, case_id,
                        {"operating_mode": operating_mode},
                    )
                    workspace_mode = operating_mode if mode_arguments else None
                    paths.append(mesh_validation_workspace(
                        self._repository_root, case_id, workspace_mode,
                        implementation_id,
                    ))
                except (KeyError, ValueError) as error:
                    self.workspace_label.setText(
                        "Validation output: cannot resolve selected Case workspace: "
                        + str(error)
                    )
                    self.workspace_label.setToolTip("")
                    return
            if not paths:
                paths = [UserDataPaths.discover().mesh_validation]

        unique_paths = list(dict.fromkeys(Path(path) for path in paths))
        if len(unique_paths) == 1:
            self._history_workspace = unique_paths[0]
            rendered_directory = str(unique_paths[0])
            self.workspace_label.setText("Validation output: " + rendered_directory)
            self.workspace_label.setToolTip(rendered_directory)
        else:
            self._history_workspace = UserDataPaths.discover().mesh_validation
            self.workspace_label.setText(
                f"Validation output: {len(unique_paths)} selected Case workspaces"
            )
            self.workspace_label.setToolTip("\n".join(str(path) for path in unique_paths))
        if hasattr(self, "history_tree"):
            self._refresh_run_history()

    def _open_directory_log(self) -> None:
        """Open the latest run's concise Stage-directory inventory."""
        path = UserDataPaths.discover().mesh_validation / "_validation-output-directories.log"
        if not path.is_file():
            QMessageBox.information(
                self, "Validation directories",
                "No Stage directory log is available yet. Run validation first.",
            )
            return
        QDesktopServices.openUrl(QUrl.fromLocalFile(str(path)))

    def _set_subtree_state(self, item: QTreeWidgetItem, state: Qt.CheckState) -> None:
        item.setCheckState(0, state)
        for index in range(item.childCount()):
            self._set_subtree_state(item.child(index), state)

    def _refresh_ancestor_states(self, item: QTreeWidgetItem | None) -> None:
        while item is not None:
            states = [
                item.child(index).checkState(0)
                for index in range(item.childCount())
            ]
            if states and all(state == Qt.CheckState.Checked for state in states):
                item.setCheckState(0, Qt.CheckState.Checked)
            elif states and all(state == Qt.CheckState.Unchecked for state in states):
                item.setCheckState(0, Qt.CheckState.Unchecked)
            else:
                item.setCheckState(0, Qt.CheckState.PartiallyChecked)
            item = item.parent()

    def _set_language_selection(self, language: str | None, checked: bool) -> None:
        """Select producer leaves by language without changing other language branches."""
        state = Qt.CheckState.Checked if checked else Qt.CheckState.Unchecked
        self.case_tree.blockSignals(True)
        for index in range(self.case_tree.topLevelItemCount()):
            dimension = self.case_tree.topLevelItem(index)
            for category_index in range(dimension.childCount()):
                category = dimension.child(category_index)
                for language_index in range(category.childCount()):
                    language_item = category.child(language_index)
                    if (
                        language_item.childCount() == 0
                        or language_item.text(0) not in {"C++", "Hybrid", "Python"}
                    ):
                        continue
                    selected = (
                        language is None
                        or language_item.text(0) == language
                    )
                    self._set_subtree_state(
                        language_item,
                        state if selected else Qt.CheckState.Unchecked,
                    )
                    self._refresh_ancestor_states(language_item.parent())
        self.case_tree.blockSignals(False)

    def _set_all(self, checked: bool) -> None:
        state = Qt.CheckState.Checked if checked else Qt.CheckState.Unchecked
        self.case_tree.blockSignals(True)
        for index in range(self.case_tree.topLevelItemCount()):
            self._set_subtree_state(self.case_tree.topLevelItem(index), state)
        self.case_tree.blockSignals(False)

    def _update_group_state(self, item: QTreeWidgetItem, column: int) -> None:
        if column != 0:
            return
        self.case_tree.blockSignals(True)
        if item.childCount():
            state = item.checkState(0)
            if state == Qt.CheckState.PartiallyChecked:
                state = Qt.CheckState.Unchecked
            for index in range(item.childCount()):
                self._set_subtree_state(item.child(index), state)
            item.setCheckState(0, state)
        self._refresh_ancestor_states(item.parent())
        self.case_tree.blockSignals(False)

    def _start(self) -> None:
        if self._worker is not None and self._worker.isRunning():
            return
        selected = (
            [(self._mesh_case_id, self._mesh_file.name, None)]
            if self._mesh_file is not None else [
                (
                    str(item.data(0, Qt.ItemDataRole.UserRole)),
                    item.text(0),
                    item.data(0, Qt.ItemDataRole.UserRole + 1),
                )
                for items in self._case_items.values()
                for item in items
                if item.checkState(0) == Qt.CheckState.Checked
                and item.data(0, Qt.ItemDataRole.UserRole + 2) is not False
            ]
        )
        if not selected:
            QMessageBox.information(self, "No mesh Cases selected", "Select at least one mesh Case.")
            return
        executable_text = self.executable_combo.currentText().strip()
        executable = Path(executable_text).expanduser().resolve() if executable_text else None
        selected_runs: list[tuple[str, str, str | None]] = list(selected)
        try:
            requires_oneflow = any(
                mesh_case_requires_oneflow_executable(
                    self._repository_root, case_id, implementation_id
                )
                for case_id, _, implementation_id in selected_runs
            )
        except ValueError as error:
            QMessageBox.warning(self, "Invalid mesh Case selection", str(error))
            return
        if requires_oneflow and (executable is None or not executable.is_file()):
            QMessageBox.warning(
                self, "OneFLOW executable required",
                "At least one selected Case includes OneFLOW stages. Select a valid executable.",
            )
            return
        if executable is not None and not executable.is_file():
            executable = None
        commands = []
        missing_mesh_inputs: list[str] = []
        for case_id, title, implementation_id in selected_runs:
            arguments = [
                sys.executable, "-m", "tools.oneflow_gui.mesh_validation",
                "--mesh-case-id", case_id,
                "--cfd-template-id", str(self.template_combo.currentData()),
                "--max-steps", str(self.steps_spin.value()),
            ]
            arguments.extend(mesh_case_runtime_arguments(
                self._repository_root, case_id,
                {"operating_mode": self.operating_mode_combo.currentData()},
            ))
            if implementation_id is not None:
                arguments.extend([
                    "--implementation-id", implementation_id,
                ])
            if executable is not None:
                arguments.extend(["--oneflow-executable", str(executable)])
            if self._stage_root is not None:
                arguments.extend(["--stage-root", str(self._stage_root)])
            if self._mesh_file is not None:
                if not self._mesh_file.is_file():
                    QMessageBox.warning(
                        self, "Mesh file required",
                        f"The current mesh no longer exists: {self._mesh_file}",
                    )
                    return
                arguments.extend(["--mesh-file", str(self._mesh_file)])
                if self._project_directory is not None:
                    arguments.extend(["--project-directory", str(self._project_directory)])
            else:
                existing_mesh_paths = existing_mesh_case_paths(
                    self._repository_root, case_id
                )
                if existing_mesh_paths is not None:
                    existing_mesh, project_directory = existing_mesh_paths
                    if not existing_mesh.is_file():
                        missing_mesh_inputs.append(f"{title}: {existing_mesh}")
                        for item in self._case_items.get(case_id, []):
                            if item.data(0, Qt.ItemDataRole.UserRole + 1) == implementation_id:
                                item.setCheckState(0, Qt.CheckState.Unchecked)
                        continue
                    arguments.extend(["--mesh-file", str(existing_mesh)])
                    arguments.extend(["--project-directory", str(project_directory)])
            implementation_label = ""
            if implementation_id is not None:
                implementation_label = f" [{implementation_id}]"
            commands.append((
                f"Mesh-to-CFD: {title}{implementation_label}",
                tuple(arguments), self._repository_root
            ))
        if missing_mesh_inputs:
            QMessageBox.warning(
                self, "Generated mesh not available",
                "The following existing-mesh inputs were skipped. Generate them "
                "in Mesh Generation before selecting them:\n\n"
                + "\n".join(missing_mesh_inputs),
            )
        if not commands:
            return
        self.log_view.clear()
        self.result_tree.clear()
        self.artifact_tree.clear()
        self.raw_report_view.clear()
        self._reported_outcomes.clear()
        self.result_tabs.setCurrentIndex(0)
        self.result_summary.setText("Validation is running…")
        self.run_button.setEnabled(False)
        self.stop_button.setEnabled(True)
        log_directory = UserDataPaths.discover().mesh_validation / "_execution-logs"
        directory_log_path = UserDataPaths.discover().mesh_validation / "_validation-output-directories.log"
        self._worker = MeshValidationWorker(commands, log_directory, directory_log_path)
        self.execution_stage_tree.clear()
        self.execution_progress.setValue(0)
        self.execution_summary.setText("Execution started. Waiting for structured stage events.")
        self.execution_current_stage.setText("Waiting for the first workflow stage.")
        self._worker.output_line.connect(self.log_view.appendPlainText)
        self._worker.progress_event.connect(self._progress_event_received)
        self._worker.report_ready.connect(self._report_ready)
        self._worker.completed.connect(self._completed)
        self._worker.finished.connect(self._worker_finished)
        self._worker.start()

    def _progress_event_received(self, event: dict) -> None:
        """Render structured workflow events separately from verbose console output."""
        case_id = str(event.get("case_id") or "workflow")
        stage_id = str(event.get("stage_id") or case_id)
        status = str(event.get("status") or "running")
        message = str(event.get("message") or "")
        stage_directory = event.get("stage_directory")
        if status == "running" and isinstance(stage_directory, str) and stage_directory.strip():
            rendered_directory = str(Path(stage_directory).expanduser())
            self.workspace_label.setText("Validation output: " + rendered_directory)
            self.workspace_label.setToolTip(rendered_directory)
        if event.get("progress_scope") == "substage":
            completed = event.get("completed_substages")
            total = event.get("total_substages")
            percent = event.get("substage_percent")
            if isinstance(percent, int) and 0 <= percent <= 100:
                self.execution_substage_progress.setRange(0, 100)
                self.execution_substage_progress.setValue(percent)
            else:
                self.execution_substage_progress.setRange(0, 0)
            self.execution_substage_label.setText(
                f"Backend milestones: {completed}/{total} completed"
                if isinstance(completed, int) and isinstance(total, int)
                else "Backend stage details"
            )
            self.execution_substage_label.setVisible(True)
            self.execution_substage_progress.setVisible(True)
        else:
            percent = event.get("overall_percent")
            if isinstance(percent, int) and 0 <= percent <= 100:
                self.execution_progress.setRange(0, 100)
                self.execution_progress.setValue(percent)
            else:
                self.execution_progress.setRange(0, 0)
            self.execution_substage_label.setVisible(False)
            self.execution_substage_progress.setVisible(False)
            self.execution_summary.setText(
                f"{event.get('workflow', 'Mesh validation')} | "
                f"{event.get('completed_stages', 0)}/{event.get('total_stages', 0)} "
                "stages completed"
            )
        self.execution_current_stage.setText(
            f"Current stage: {case_id} — {stage_id}\n{message}"
        )
        key = (case_id, stage_id)
        item = None
        for index in range(self.execution_stage_tree.topLevelItemCount()):
            candidate = self.execution_stage_tree.topLevelItem(index)
            if candidate.data(0, Qt.ItemDataRole.UserRole) == key:
                item = candidate
                break
        if item is None:
            item = QTreeWidgetItem(self.execution_stage_tree, [stage_id, status, message])
            item.setData(0, Qt.ItemDataRole.UserRole, key)
        else:
            item.setText(1, status)
            item.setText(2, message)
        item.setToolTip(2, message)
        self.execution_stage_tree.scrollToItem(item)

    def _stop(self) -> None:
        if self._worker is not None:
            self._worker.request_stop()
            self.stop_button.setEnabled(False)

    def _open_run_report(self) -> None:
        filename, _ = QFileDialog.getOpenFileName(
            self, "Open Mesh Validation Report", "",
            "Mesh Validation Report (mesh-validation-report.json);;JSON files (*.json)",
        )
        if not filename:
            return
        report_path = Path(filename).expanduser().resolve()
        try:
            report = json.loads(report_path.read_text(encoding="utf-8"))
        except (OSError, json.JSONDecodeError) as error:
            QMessageBox.warning(self, "Cannot open validation report", str(error))
            return
        if not isinstance(report, dict) or report.get("schema") != "oneflow.run-report":
            QMessageBox.warning(
                self, "Unsupported validation report",
                "The selected file is not a supported oneflow.run-report JSON document.",
            )
            return
        artifacts = report.setdefault("artifacts", {})
        artifacts["report"] = str(report_path)
        artifacts["run_directory"] = str(report_path.parent)
        report["run_directory"] = str(report_path.parent)
        label = str(report.get("mesh_case_id") or report.get("workflow") or report_path.parent.name)
        self.result_tree.clear()
        self.artifact_tree.clear()
        self.log_view.clear()
        self._reported_outcomes.clear()
        self._report_ready(label, report)
        self.raw_report_view.setPlainText(json.dumps(report, indent=2, ensure_ascii=False))
        execution = report.get("execution") or {}
        console_value = execution.get("console_log") or (report.get("artifacts") or {}).get("console_log")
        if isinstance(console_value, str):
            console_path = Path(console_value).expanduser()
            if not console_path.is_absolute():
                console_path = report_path.parent / console_path
            if console_path.is_file():
                try:
                    self.log_view.setPlainText(console_path.read_text(encoding="utf-8", errors="replace"))
                except OSError as error:
                    self.log_view.setPlainText(f"Unable to read console log: {error}")
            else:
                self.log_view.setPlainText(f"Console log is missing: {console_path}")
        else:
            self.log_view.setPlainText("Console log: Not recorded in this report.")
        self.result_tabs.setCurrentIndex(0)

    def _open_run_directory(self) -> None:
        directory = QFileDialog.getExistingDirectory(self, "Recover Mesh Validation Run", "")
        if directory:
            self._show_run_directory(Path(directory).expanduser().resolve())


    def _refresh_implementation_detection(self) -> None:
        self.implementation_detection_tree.clear()
        root = Path(self._history_workspace)
        try:
            report = scan_implementation_logs(root)
        except (OSError, ValueError, TypeError) as error:
            self.implementation_detection_summary.setText(
                f"Implementation detection failed for {root}: {error}"
            )
            return
        self.implementation_detection_summary.setText(
            f"Scan root: {report['root']} | Event files: {report.get('event_file_count', 0)}"
            f" | Result: {report['status']}"
        )
        for implementation in report.get("implementations", []):
            languages = ", ".join(implementation["languages"]) or "No core language evidence"
            parent = QTreeWidgetItem(self.implementation_detection_tree, [
                implementation["implementation_directory"],
                implementation["classification"], implementation["status"],
                languages, ""
            ])
            parent.setToolTip(0, implementation["implementation_directory"])
            for event_file in implementation["event_files"]:
                issues = "; ".join(event_file["issues"])
                child = QTreeWidgetItem(parent, [
                    event_file["path"], ", ".join(event_file["languages"]) or "—",
                    event_file["status"], ", ".join(event_file["stages"]) or "—",
                    issues or f"{event_file['events']} event(s)"
                ])
                child.setToolTip(0, event_file["path"])
                child.setToolTip(4, issues)
            parent.setExpanded(True)
        if not report.get("implementations"):
            QTreeWidgetItem(self.implementation_detection_tree, [
                "No *.events.jsonl files found", "INCOMPLETE",
                "LEGACY_NO_TRACE", "—",
                "No runtime language evidence is available under the scan root."
            ])

    def _refresh_run_history(self) -> None:
        self.history_tree.clear()
        try:
            records = list_mesh_validation_runs(self._history_workspace)
        except (OSError, ValueError) as error:
            self.result_summary.setText(f"Unable to read run history: {error}")
            return
        for record in records:
            item = QTreeWidgetItem(self.history_tree, [
                record["mesh_case_id"], record["status"], record["started_at"], record["directory"],
            ])
            item.setData(0, Qt.ItemDataRole.UserRole, record["directory"])
            item.setToolTip(3, record["directory"])
        if not records:
            QTreeWidgetItem(self.history_tree, ["No validation runs", "", "", str(self._history_workspace)])

    def _open_selected_history_run(self, item: QTreeWidgetItem, column: int) -> None:
        directory = item.data(0, Qt.ItemDataRole.UserRole)
        if directory:
            self._show_run_directory(Path(directory))

    def _show_run_directory(self, run_directory: Path) -> None:
        report_path = run_directory / "mesh-validation-report.json"
        try:
            if report_path.is_file():
                report = json.loads(report_path.read_text(encoding="utf-8"))
                if not isinstance(report, dict) or report.get("schema") != "oneflow.run-report":
                    raise ValueError("The run report has an unsupported schema.")
                artifacts = report.setdefault("artifacts", {})
                artifacts["report"] = str(report_path)
                artifacts["run_directory"] = str(run_directory)
                report["run_directory"] = str(run_directory)
            else:
                report = recover_mesh_validation_run(run_directory)
        except (OSError, ValueError, TypeError, json.JSONDecodeError) as error:
            QMessageBox.warning(self, "Cannot open validation run", str(error))
            return

        self.result_tree.clear()
        self.artifact_tree.clear()
        self.log_view.clear()
        self._reported_outcomes.clear()
        self._report_ready(run_directory.name, report)

        console_path = run_directory / "mesh-validation-console.log"
        if console_path.is_file():
            try:
                log_text = console_path.read_text(encoding="utf-8", errors="replace")
            except OSError as error:
                log_text = f"Unable to read recovered console log: {error}"
        else:
            sections = []
            for case_id in (
                "stl_to_gmsh", "gmsh_to_cgns", "cgns_to_oneflow",
                "oneflow_cfd_solve",
            ):
                stage_log = run_directory / case_id / "results" / "mesh-validation.log"
                if stage_log.is_file():
                    try:
                        sections.append(
                            f"===== {case_id} =====\n"
                            + stage_log.read_text(encoding="utf-8", errors="replace")
                        )
                    except OSError as error:
                        sections.append(f"===== {case_id} =====\nUnable to read log: {error}")
            log_text = (
                "\n\n".join(sections)
                if sections else "No durable console or stage logs were found."
            )
        self.log_view.setPlainText(log_text)
        self.result_tabs.setCurrentIndex(0)
        self._refresh_run_history()

    def _populate_artifacts(self, report: dict) -> None:
        artifacts = report.get("artifacts") or {}
        if not isinstance(artifacts, dict):
            artifacts = {}
        report_value = artifacts.get("report")
        run_directory = report.get("run_directory") or artifacts.get("run_directory")
        if isinstance(report_value, str):
            base_directory = Path(report_value).expanduser().parent
        elif isinstance(run_directory, str):
            base_directory = Path(run_directory).expanduser()
        else:
            base_directory = None

        def add_entry(parent, name: str, value) -> None:
            if isinstance(value, dict):
                item = QTreeWidgetItem(parent, [name, "Recorded", ""])
                for child_name, child_value in value.items():
                    add_entry(item, str(child_name), child_value)
                item.setExpanded(True)
                return
            if isinstance(value, list):
                item = QTreeWidgetItem(parent, [name, "Recorded", str(len(value)) + " entries"])
                for index, child_value in enumerate(value):
                    add_entry(item, "[" + str(index) + "]", child_value)
                item.setExpanded(True)
                return
            details = str(value)
            status = "Recorded"
            if isinstance(value, str) and (
                name.lower().endswith(("path", "file", "directory"))
                or "/" in value or "\\" in value
            ):
                candidate = Path(value).expanduser()
                if not candidate.is_absolute() and base_directory is not None:
                    candidate = base_directory / candidate
                try:
                    status = "Available" if candidate.exists() else "Missing"
                except OSError:
                    status = "Unresolved"
            item = QTreeWidgetItem(parent, [name, status, details])
            item.setToolTip(2, details)

        # Keep scalar run metadata visible, but render the file manifest as a
        # categorized inventory rather than a generic nested JSON list.
        for name, value in artifacts.items():
            if name != "files":
                add_entry(self.artifact_tree, str(name), value)

        manifest = artifacts.get("files")
        if isinstance(manifest, list):
            groups = {}
            for record in manifest:
                if not isinstance(record, dict) or not isinstance(record.get("path"), str):
                    continue
                category = str(record.get("category") or "Other")
                group = groups.get(category)
                if group is None:
                    group = QTreeWidgetItem(self.artifact_tree, [category, "", ""])
                    group.setExpanded(True)
                    groups[category] = group
                relative = Path(record["path"])
                status, candidate = _artifact_file_state(record["path"], base_directory)
                size = record.get("size_bytes")
                digest = record.get("sha256")
                details = record["path"]
                if isinstance(size, int):
                    details += " | " + format(size, ",") + " bytes"
                if isinstance(digest, str):
                    details += " | SHA-256: " + digest
                item = QTreeWidgetItem(
                    group, [str(record.get("name") or relative.name), status, details]
                )
                item.setToolTip(2, details)
                if candidate is not None:
                    item.setToolTip(0, str(candidate))
        elif manifest is None:
            # Backward compatibility: pre-inventory reports use legacy fields.
            pass
        elif manifest:
            add_entry(self.artifact_tree, "Unrecognized file manifest", manifest)

        lineage = report.get("geometry_lineage")
        if lineage:
            add_entry(self.artifact_tree, "Geometry lineage", lineage)
        if self.artifact_tree.topLevelItemCount() == 0:
            QTreeWidgetItem(
                self.artifact_tree,
                ["Artifacts", "Not recorded", "This report contains no artifact manifest."],
            )

    def _report_ready(self, label: str, report: dict) -> None:
        status = str(report.get("status", "unknown")).upper()
        exit_code = report.get("exit_code", "unknown")
        self.raw_report_view.setPlainText(json.dumps(report, indent=2, ensure_ascii=False))
        self._populate_artifacts(report)
        self._reported_outcomes.append(status)
        root = QTreeWidgetItem(self.result_tree, [label, status, f"Exit code: {exit_code}"])
        for stage_name, stage_status, stage_message in run_report_stage_rows(report):
            QTreeWidgetItem(root, [stage_name, stage_status, stage_message])
        native_rows = native_mesh_validation_rows(report)
        if native_rows:
            native_item = QTreeWidgetItem(
                root, ["Native mesh validations", "", "Structured evidence from native C++ reports"]
            )
            for record in native_rows:
                path = record.get("path", "")
                if record["kind"] == "validation":
                    item = QTreeWidgetItem(
                        native_item,
                        [record["validator_id"], record["status"], record["message"]],
                    )
                    evidence_item = QTreeWidgetItem(item, ["Evidence", "RECORDED", path])
                    evidence_item.setText(2, json.dumps(record["evidence"], indent=2, ensure_ascii=False))
                else:
                    QTreeWidgetItem(native_item, [path, record["status"], record["message"]])
            native_item.setExpanded(True)
        lineage_item = QTreeWidgetItem(root, ["Geometry lineage", "", "Source and derived artifact trace"])
        for name, lineage_status, details in geometry_lineage_rows(report):
            QTreeWidgetItem(lineage_item, [name, lineage_status, details])
        lineage_item.setExpanded(True)
        root.setExpanded(True)
        failed = sum(item == "FAILED" for item in self._reported_outcomes)
        passed = sum(item == "SUCCESS" for item in self._reported_outcomes)
        self.result_summary.setText(
            f"Run reports: {len(self._reported_outcomes)}    "
            f"SUCCESS: {passed}    FAILED: {failed}"
        )

    def _completed(self, passed: bool, message: str) -> None:
        self.log_view.appendPlainText("\n" + message)
        verdict = "SUCCESS" if passed else "FAILED / CANCELLED"
        self.log_view.appendPlainText("OVERALL: " + verdict)
        self.result_summary.setText("OVERALL: " + verdict)
        self._refresh_run_history()
        self._refresh_implementation_detection()

    def _worker_finished(self) -> None:
        self._worker = None
        self.run_button.setEnabled(True)
        self.stop_button.setEnabled(False)

    def closeEvent(self, event) -> None:
        if self._worker is not None and self._worker.isRunning():
            self._stop()
            event.ignore()
            return
        event.accept()
