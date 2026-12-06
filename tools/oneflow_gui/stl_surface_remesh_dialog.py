"""Selectable Gmsh-driven STL surface remeshing workbench."""
from __future__ import annotations

import shlex
import subprocess
import sys
from pathlib import Path

from PySide6.QtCore import QProcess, Qt
from PySide6.QtWidgets import (
    QDialog, QFileDialog, QFormLayout, QHBoxLayout, QLabel, QLineEdit,
    QMessageBox, QPlainTextEdit, QPushButton, QTreeWidget, QTreeWidgetItem,
    QVBoxLayout,
)

from grid.stl_to_gmsh.remesh_sparse_surface import CASE_CHOICES
from .user_data_paths import UserDataPaths


class StlSurfaceRemeshDialog(QDialog):
    """Select one or more deterministic STL fixtures or remesh a user STL."""

    def __init__(self, repository_root: Path, parent=None) -> None:
        super().__init__(parent)
        self.repository_root = Path(repository_root).resolve()
        self.setWindowTitle("STL Surface Reparameterization & Remeshing")
        self.resize(980, 760)
        self.setMinimumSize(820, 620)
        self.process = QProcess(self)
        self.process.readyReadStandardOutput.connect(self._stdout)
        self.process.readyReadStandardError.connect(self._stderr)
        self.process.finished.connect(self._finished)
        self._pending_tasks: list[tuple[str, list[str]]] = []
        self._current_task = ""

        root = QVBoxLayout(self)
        heading = QLabel("STL Surface Reparameterization & Remeshing")
        heading.setStyleSheet("font-size: 20px; font-weight: 650;")
        root.addWidget(heading)
        intro = QLabel(
            "Choose built-in planar and 3-D STL test cases (multiple selection is supported), "
            "or provide your own STL. Each selected case is generated independently "
            "and remeshed by Gmsh; the application does not subdivide triangles."
        )
        intro.setWordWrap(True)
        root.addWidget(intro)

        self.case_tree = QTreeWidget()
        self.case_tree.setObjectName("surfaceRemeshCaseTree")
        self.case_tree.setHeaderLabels(["Built-in STL test cases"])
        self.case_tree.setAlternatingRowColors(True)
        self.case_tree.setMinimumHeight(190)
        planar_group = QTreeWidgetItem(self.case_tree)
        planar_group.setText(0, "Planar rectangle stress tests")
        tee_group = QTreeWidgetItem(self.case_tree)
        tee_group.setText(0, "3-D intersecting-cylinder wall cases")
        self.case_items: dict[str, QTreeWidgetItem] = {}
        for case_id, title, description in CASE_CHOICES:
            group = tee_group if case_id == "circular_tee_intersection_wall" else planar_group
            item = QTreeWidgetItem(group)
            item.setText(0, title)
            item.setToolTip(0, description)
            item.setData(0, Qt.ItemDataRole.UserRole, case_id)
            item.setFlags(item.flags() | Qt.ItemFlag.ItemIsUserCheckable)
            item.setCheckState(0, Qt.CheckState.Checked)
            self.case_items[case_id] = item
        planar_group.setExpanded(True)
        tee_group.setExpanded(True)
        root.addWidget(self.case_tree)

        selection_row = QHBoxLayout()
        self.select_all_button = QPushButton("Select all")
        self.select_all_button.setObjectName("surfaceRemeshSelectAll")
        self.select_all_button.clicked.connect(lambda: self._set_cases_checked(True))
        self.select_none_button = QPushButton("Select none")
        self.select_none_button.setObjectName("surfaceRemeshSelectNone")
        self.select_none_button.clicked.connect(lambda: self._set_cases_checked(False))
        selection_row.addWidget(self.select_all_button)
        selection_row.addWidget(self.select_none_button)
        selection_row.addStretch(1)
        root.addLayout(selection_row)

        form = QFormLayout()
        self.input_stl = QLineEdit()
        self.input_stl.setObjectName("surfaceRemeshInputStl")
        input_row = QHBoxLayout()
        input_row.addWidget(self.input_stl, 1)
        browse = QPushButton("Browse...")
        browse.clicked.connect(self._browse_input)
        input_row.addWidget(browse)
        form.addRow("Custom input STL (optional):", input_row)

        self.gmsh_path = QLineEdit("gmsh")
        self.gmsh_path.setObjectName("surfaceRemeshGmshPath")
        form.addRow("Gmsh executable:", self.gmsh_path)
        self.mesh_size = QLineEdit("0.5")
        self.mesh_size.setObjectName("surfaceRemeshMeshSize")
        form.addRow("Target mesh size:", self.mesh_size)
        self.output_dir = QLineEdit(
            str(UserDataPaths.discover().mesh_generation / "surface-remeshing")
        )
        self.output_dir.setObjectName("surfaceRemeshOutputDirectory")
        output_row = QHBoxLayout()
        output_row.addWidget(self.output_dir, 1)
        output_browse = QPushButton("Browse...")
        output_browse.clicked.connect(self._browse_output)
        output_row.addWidget(output_browse)
        form.addRow("Output directory:", output_row)
        root.addLayout(form)

        actions = QHBoxLayout()
        self.demo_button = QPushButton("Create 2-Triangle Rectangle Demo")
        self.demo_button.setObjectName("surfaceRemeshCreateDemo")
        self.demo_button.setToolTip("Run only the original two-facet rectangle demonstration.")
        self.demo_button.clicked.connect(self._run_demo)
        actions.addWidget(self.demo_button)
        self.run_button = QPushButton("Run selected cases with Gmsh")
        self.run_button.setObjectName("surfaceRemeshRun")
        self.run_button.clicked.connect(self._run)
        actions.addWidget(self.run_button)
        root.addLayout(actions)

        self.output = QPlainTextEdit()
        self.output.setObjectName("surfaceRemeshOutput")
        self.output.setReadOnly(True)
        self.output.setMaximumBlockCount(4000)
        root.addWidget(self.output, 1)

    def _set_cases_checked(self, checked: bool) -> None:
        state = Qt.CheckState.Checked if checked else Qt.CheckState.Unchecked
        for item in self.case_items.values():
            item.setCheckState(0, state)

    def _selected_cases(self) -> list[str]:
        return [
            case_id for case_id, item in self.case_items.items()
            if item.checkState(0) == Qt.CheckState.Checked
        ]

    def _browse_input(self) -> None:
        path, _ = QFileDialog.getOpenFileName(
            self, "Select STL", "", "STL files (*.stl)"
        )
        if path:
            self.input_stl.setText(path)
            self._set_cases_checked(False)

    def _browse_output(self) -> None:
        path = QFileDialog.getExistingDirectory(
            self, "Select remeshing output directory", self.output_dir.text()
        )
        if path:
            self.output_dir.setText(path)

    def _arguments(self, demo: bool = False, case_id: str | None = None) -> list[str]:
        import math

        size = float(self.mesh_size.text())
        if not math.isfinite(size) or size <= 0:
            raise ValueError("Target mesh size must be finite and positive.")
        output = Path(self.output_dir.text()).expanduser()
        script = self.repository_root / "grid" / "stl_to_gmsh" / "remesh_sparse_surface.py"
        args = [
            str(script), "--output-dir", str(output), "--gmsh",
            self.gmsh_path.text().strip(), "--mesh-size", str(size),
        ]
        if case_id:
            args += ["--case", case_id]
        elif demo:
            args.append("--create-demo")
        else:
            source = Path(self.input_stl.text()).expanduser()
            if not source.is_file():
                raise ValueError("Select a custom STL or choose one or more built-in test cases.")
            args += ["--input", str(source)]
        return args

    def _start_tasks(self, tasks: list[tuple[str, list[str]]]) -> None:
        if not tasks:
            QMessageBox.information(self, "No test cases selected", "Select at least one test case.")
            return
        self._pending_tasks = tasks
        for widget in (
            self.run_button, self.demo_button, self.select_all_button,
            self.select_none_button, self.case_tree,
        ):
            widget.setEnabled(False)
        self.output.appendPlainText(f"Queued {len(tasks)} Gmsh remeshing task(s).")
        self._start_next_task()

    def _start_next_task(self) -> None:
        if not self._pending_tasks:
            for widget in (
                self.run_button, self.demo_button, self.select_all_button,
                self.select_none_button, self.case_tree,
            ):
                widget.setEnabled(True)
            self.output.appendPlainText("All selected remeshing tasks finished.")
            return
        self._current_task, args = self._pending_tasks.pop(0)
        command = [sys.executable, *args]
        self.output.appendPlainText(f"\n=== {self._current_task} ===")
        self.output.appendPlainText("Command: " + (
            subprocess.list2cmdline(command) if sys.platform == "win32" else shlex.join(command)
        ))
        self.process.start(sys.executable, args)

    def _run(self) -> None:
        try:
            selected = self._selected_cases()
            tasks: list[tuple[str, list[str]]] = []
            if self.input_stl.text().strip():
                tasks.append(("custom_stl", self._arguments()))
            elif selected:
                for case_id in selected:
                    case_output = Path(self.output_dir.text()).expanduser() / case_id
                    args = self._arguments(case_id=case_id)
                    args[args.index("--output-dir") + 1] = str(case_output)
                    tasks.append((case_id, args))
            else:
                raise ValueError("Select one or more built-in cases, or choose a custom STL.")
            self._start_tasks(tasks)
        except (OSError, ValueError) as error:
            QMessageBox.warning(self, "Invalid remeshing settings", str(error))

    def _run_demo(self) -> None:
        try:
            self._start_tasks([("two_triangle_rectangle_demo", self._arguments(demo=True))])
        except (OSError, ValueError) as error:
            QMessageBox.warning(self, "Invalid remeshing settings", str(error))

    def _stdout(self) -> None:
        self.output.appendPlainText(
            bytes(self.process.readAllStandardOutput()).decode("utf-8", "replace")
        )

    def _stderr(self) -> None:
        self.output.appendPlainText(
            bytes(self.process.readAllStandardError()).decode("utf-8", "replace")
        )

    def _finished(self, exit_code: int, _status) -> None:
        self.output.appendPlainText(
            f"{self._current_task}: {'PASS' if exit_code == 0 else f'FAILED (exit {exit_code})'}"
        )
        self._start_next_task()
