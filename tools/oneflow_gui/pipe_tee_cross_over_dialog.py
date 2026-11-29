"""Isolated GUI for the Pipe Tee full-route cross-over experiment.

This dialog invokes only the experiment harness under grid/.../experiments and
writes artifacts below the user's OneFLOW data directory. It does not register
or alter production mesh Cases.
"""
from __future__ import annotations

import json
import shutil
import subprocess
import sys
import threading
import os
from pathlib import Path

from PySide6.QtCore import QThread, Signal, QUrl
from PySide6.QtGui import QDesktopServices
from PySide6.QtWidgets import (
    QComboBox, QDialog, QFileDialog, QFormLayout, QHBoxLayout, QLabel,
    QCheckBox, QLineEdit, QMessageBox, QPlainTextEdit, QPushButton, QSpinBox,
    QTableWidget, QTableWidgetItem, QVBoxLayout,
)

from .executable_discovery import executable_candidates
from .process_control import process_group_options, terminate_process_tree
from .user_data_paths import UserDataPaths


GEOMETRIES = (
    ("Both geometries (2 x 2)", "all"),
    ("Circular Duct", "circular_duct"),
    ("OECD/NEA-Vattenfall", "oecd_nea_vattenfall"),
)
METHODS = (
    ("Both complete methods", "all"),
    ("Circular method", "circular"),
    ("OECD/NEA method", "oecd"),
)


def default_cross_over_output_root() -> Path:
    """Return the stable user-owned root for all Pipe Tee cross-over matrix cells."""
    return UserDataPaths.discover().mesh_validation / "pipe_tee" / "cross_over"


def build_cross_over_command(
    repository_root: Path,
    output_root: Path,
    gmsh: str,
    *,
    geometry: str = "all",
    strategy: str = "all",
    oneflow_executable: str = "",
    max_steps: int = 2,
    reuse_existing_meshes: bool = False,
    python_executable: str = sys.executable,
) -> list[str]:
    """Build the exact CLI invocation used by the GUI and its tests."""
    script = (
        Path(repository_root).resolve()
        / "grid" / "stl_to_gmsh" / "3d" / "pipe_tee"
        / "experiments" / "cross_over" / "run_cross_over.py"
    )
    command = [
        str(python_executable), str(script),
        "--gmsh", gmsh,
        "--output-root", str(Path(output_root).expanduser().resolve()),
        "--geometry", geometry,
        "--strategy", strategy,
        "--oneflow-executable", oneflow_executable,
        "--max-steps", str(max_steps),
    ]
    if reuse_existing_meshes:
        command.append("--reuse-existing-meshes")
    return command


def matrix_rows(matrix: object) -> list[tuple[str, str, str, str, str, str, str, str]]:
    """Convert a matrix report into display-only rows without upgrading status."""
    if not isinstance(matrix, dict):
        return []
    rows = []
    for result in matrix.get("results", []):
        if not isinstance(result, dict):
            continue
        summary = result.get("volume_mesh_summary")
        if not isinstance(summary, dict):
            summary = {}
        tetrahedra = summary.get("tetrahedron_elements", "NOT_REPORTED")
        # The current generic converter does not calculate tetra volume or quality.
        # Keep these states explicit rather than implying an acceptance result.
        volume = summary.get("total_tetrahedron_volume", "NOT_REPORTED")
        quality = summary.get("minimum_mean_ratio", "NOT_CHECKED")
        cfd = result.get("cfd_validation") or {}
        residual = cfd.get("residual_summary")
        last_residuals = (
            residual.get("residuals_last")
            if isinstance(residual, dict) else None
        )
        residual_text = (
            ", ".join(
                f"{name}={value:.3e}" if isinstance(value, (int, float))
                else f"{name}={value}"
                for name, value in last_residuals.items()
            )
            if isinstance(last_residuals, dict) and last_residuals else
            "NON_FINITE" if isinstance(residual, dict) and residual.get("finite") is False
            else "NOT_REPORTED"
        )
        rows.append((
            str(result.get("geometry_id", "-")),
            str(result.get("generation_method", "-")),
            str(result.get("status", "UNKNOWN")),
            str(cfd.get("status", "NOT_RUN")),
            str(tetrahedra),
            str(volume),
            str(quality),
            residual_text,
        ))
    return rows


class CrossOverWorker(QThread):
    """Execute the isolated experiment off the GUI thread."""

    output_line = Signal(str)
    completed = Signal(bool, str, object)

    def __init__(self, command: list[str], working_directory: Path, output_root: Path):
        super().__init__()
        self.command = command
        self.working_directory = Path(working_directory)
        self.output_root = Path(output_root)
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
        try:
            with subprocess.Popen(
                self.command,
                cwd=self.working_directory,
                stdout=subprocess.PIPE,
                stderr=subprocess.STDOUT,
                text=True,
                encoding="utf-8",
                errors="replace",
                bufsize=1,
                **process_group_options(),
            ) as process:
                with self._lock:
                    self._process = process
                try:
                    if process.stdout is not None:
                        for line in process.stdout:
                            self.output_line.emit(line.rstrip("\r\n"))
                            if self._cancel.is_set():
                                terminate_process_tree(process)
                                break
                    return_code = process.wait()
                finally:
                    with self._lock:
                        if self._process is process:
                            self._process = None
            matrix_path = self.output_root / "cross-over-matrix.json"
            matrix = None
            if matrix_path.is_file():
                matrix = json.loads(matrix_path.read_text(encoding="utf-8"))
            success = return_code == 0 and isinstance(matrix, dict)
            message = (
                f"Experiment process exited with code {return_code}."
                if not self._cancel.is_set()
                else "Experiment cancelled."
            )
            self.completed.emit(success, message, matrix)
        except (OSError, ValueError, json.JSONDecodeError) as error:
            self.completed.emit(False, f"Experiment could not be completed: {error}", None)


class PipeTeeCrossOverDialog(QDialog):
    """Run and compare isolated Circular/OECD full-route methods."""

    def __init__(self, repository_root: Path, parent=None):
        super().__init__(parent)
        self.repository_root = Path(repository_root).resolve()
        self.output_root = default_cross_over_output_root()
        self.worker: CrossOverWorker | None = None
        self.setWindowTitle("Pipe Tee Cross-over Experiment")
        self.resize(980, 680)
        self.setMinimumSize(760, 540)

        layout = QVBoxLayout(self)
        intro = QLabel(
            "Experimental-only 2 x 2 comparison. Existing MSH files are reused by "
            "default; each selected mesh is passed through the shared Gmsh-to-CGNS, "
            "OneFLOW ingestion and bounded CFD smoke workflow. CFD output is retained "
            "per matrix cell for inspection; this is not a physical-accuracy claim."
        )
        intro.setWordWrap(True)
        layout.addWidget(intro)

        form = QFormLayout()
        self.geometry_combo = QComboBox()
        for label, value in GEOMETRIES:
            self.geometry_combo.addItem(label, value)
        self.method_combo = QComboBox()
        for label, value in METHODS:
            self.method_combo.addItem(label, value)
        configured_gmsh = os.environ.get("GMSH_EXECUTABLE", "").strip()
        self.gmsh_edit = QLineEdit(configured_gmsh or shutil.which("gmsh") or shutil.which("gmsh.exe") or "")
        self.gmsh_edit.setPlaceholderText("Path to gmsh executable")
        configured_oneflow = os.environ.get("ONEFLOW_EXECUTABLE", "").strip()
        candidates = executable_candidates(self.repository_root)
        self.oneflow_edit = QLineEdit(
            configured_oneflow or (str(candidates[0]) if candidates else "")
        )
        self.oneflow_edit.setPlaceholderText("Path to OneFLOW executable")
        self.max_steps_spin = QSpinBox()
        self.max_steps_spin.setRange(1, 100000)
        self.max_steps_spin.setValue(2)
        self.max_steps_spin.setToolTip("Bounded CFD smoke-test iteration count.")
        self.output_edit = QLineEdit(str(self.output_root))
        browse = QPushButton("Browse...")
        browse.clicked.connect(self._browse_output)
        output_row = QHBoxLayout()
        output_row.addWidget(self.output_edit, 1)
        output_row.addWidget(browse)
        form.addRow("Target geometry", self.geometry_combo)
        form.addRow("Complete generation method", self.method_combo)
        form.addRow("Gmsh executable", self.gmsh_edit)
        form.addRow("OneFLOW executable", self.oneflow_edit)
        form.addRow("CFD smoke-test steps", self.max_steps_spin)
        self.reuse_existing_checkbox = QCheckBox(
            "Reuse existing 2 × 2 meshes (skip mesh regeneration)"
        )
        self.reuse_existing_checkbox.setChecked(True)
        self.reuse_existing_checkbox.setToolTip(
            "Use the four MSH/STL results already under cross_over. Only the shared "
            "CGNS/OneFLOW/CFD validation outputs and result reports are updated."
        )
        form.addRow(self.reuse_existing_checkbox)
        form.addRow("Experiment output", output_row)
        layout.addLayout(form)

        self.status_label = QLabel("Ready. No experiment has been run from this dialog.")
        self.status_label.setWordWrap(True)
        layout.addWidget(self.status_label)

        self.results = QTableWidget(0, 8)
        self.results.setHorizontalHeaderLabels(
            ["Target geometry", "Method", "Mesh status", "CFD status",
             "Tetrahedra", "Tet volume", "Min Mean Ratio", "Last residuals"]
        )
        self.results.horizontalHeader().setStretchLastSection(True)
        self.results.setEditTriggers(QTableWidget.EditTrigger.NoEditTriggers)
        layout.addWidget(self.results, 1)

        self.log = QPlainTextEdit()
        self.log.setReadOnly(True)
        self.log.setPlaceholderText("Experiment output will appear here.")
        layout.addWidget(self.log, 1)

        note = QLabel(
            "PROCESS_PASS means mesh generation completed. CFD PASS means the shared "
            "conversion, OneFLOW ingestion and bounded solver run completed. Inspect "
            "each cell's cfd_validation folder and residual/visual/restart outputs; "
            "neither status proves mesh quality or physical accuracy."
        )
        note.setWordWrap(True)
        layout.addWidget(note)

        actions = QHBoxLayout()
        self.run_button = QPushButton("Run selected matrix")
        self.stop_button = QPushButton("Stop")
        self.stop_button.setEnabled(False)
        self.open_button = QPushButton("Open output folder")
        self.open_button.clicked.connect(self._open_output)
        self.run_button.clicked.connect(self._run)
        self.stop_button.clicked.connect(self._stop)
        actions.addWidget(self.run_button)
        actions.addWidget(self.stop_button)
        actions.addStretch(1)
        actions.addWidget(self.open_button)
        layout.addLayout(actions)

    def _browse_output(self) -> None:
        selected = QFileDialog.getExistingDirectory(
            self, "Select experiment output parent", str(Path(self.output_edit.text()).parent)
        )
        if selected:
            self.output_edit.setText(str(Path(selected) / Path(self.output_edit.text()).name))

    def _run(self) -> None:
        if self.worker is not None and self.worker.isRunning():
            return
        reuse_existing = self.reuse_existing_checkbox.isChecked()
        gmsh = self.gmsh_edit.text().strip()
        if not gmsh and not reuse_existing:
            QMessageBox.warning(self, "Gmsh required", "Select a Gmsh executable before regenerating meshes.")
            return
        gmsh = gmsh or "gmsh"
        oneflow = Path(self.oneflow_edit.text().strip()).expanduser()
        if not oneflow.is_file():
            QMessageBox.warning(
                self, "OneFLOW executable required",
                "Select a valid OneFLOW executable to run the CFD smoke test for all four matrix cells.",
            )
            return
        output = Path(self.output_edit.text()).expanduser().resolve()
        if output == self.repository_root or self.repository_root in output.parents:
            QMessageBox.warning(
                self, "Unsafe output path",
                "Experiment output must be outside the OneFLOW source tree.",
            )
            return
        if output.exists() and not output.is_dir():
            QMessageBox.warning(
                self, "Invalid output path",
                "The experiment output path exists but is not a directory.",
            )
            return
        geometry_value = str(self.geometry_combo.currentData())
        method_value = str(self.method_combo.currentData())
        selected_geometries = (
            ("circular_duct", "oecd_nea_vattenfall")
            if geometry_value == "all" else (geometry_value,)
        )
        selected_methods = (
            ("circular", "oecd") if method_value == "all" else (method_value,)
        )
        if reuse_existing:
            missing = []
            for geometry_id in selected_geometries:
                for method_id in selected_methods:
                    cell = output / geometry_id / f"{method_id}_method"
                    for relative in (
                        Path("input/cross_over_surface.stl"),
                        Path("input/cross_over_surface.msh"),
                        Path("input/region_manifest.json"),
                        Path("input/cross_over_surface.geometry.json"),
                        Path("results/cross_over_volume.msh"),
                        Path("results/cross_over_volume.report.json"),
                        Path("results/cross-over-result.json"),
                    ):
                        if not (cell / relative).is_file():
                            missing.append(str(cell / relative))
            if missing:
                QMessageBox.warning(
                    self, "Existing cross-over meshes incomplete",
                    "Reuse mode requires the completed matrix artifacts. Uncheck "
                    "'Reuse existing 2 × 2 meshes' to regenerate the missing cells.\n\n"
                    + "\n".join(missing),
                )
                return
        if output.exists() and any(output.iterdir()):
            message = (
                "Existing MSH/STL geometry and volume meshes will be reused unchanged. "
                "Only project metadata, CFD validation outputs and result reports will "
                "be updated. Continue?"
                if reuse_existing else
                "Existing generated mesh artifacts for the selected cells may be "
                "replaced. Continue?"
            )
            answer = QMessageBox.question(
                self, "Reuse cross-over output directory", message,
                QMessageBox.StandardButton.Yes | QMessageBox.StandardButton.No,
                QMessageBox.StandardButton.No,
            )
            if answer != QMessageBox.StandardButton.Yes:
                return
        script = self.repository_root / "grid/stl_to_gmsh/3d/pipe_tee/experiments/cross_over/run_cross_over.py"
        if not script.is_file():
            QMessageBox.critical(self, "Experiment unavailable", f"Missing experiment script: {script}")
            return
        command = build_cross_over_command(
            self.repository_root, output, gmsh,
            geometry=str(self.geometry_combo.currentData()),
            strategy=str(self.method_combo.currentData()),
            oneflow_executable=str(oneflow.resolve()),
            max_steps=self.max_steps_spin.value(),
            reuse_existing_meshes=reuse_existing,
        )
        self.log.clear()
        self.results.setRowCount(0)
        self.status_label.setText("Running the isolated experiment...")
        self.run_button.setEnabled(False)
        self.stop_button.setEnabled(True)
        self.geometry_combo.setEnabled(False)
        self.method_combo.setEnabled(False)
        self.worker = CrossOverWorker(command, self.repository_root, output)
        self.worker.output_line.connect(self.log.appendPlainText)
        self.worker.completed.connect(self._completed)
        self.worker.start()

    def _completed(self, success: bool, message: str, matrix: object) -> None:
        self.status_label.setText(message)
        rows = matrix_rows(matrix)
        self.results.setRowCount(len(rows))
        for row_index, row in enumerate(rows):
            for column, value in enumerate(row):
                self.results.setItem(row_index, column, QTableWidgetItem(value))
        if success:
            self.status_label.setText(
                message + " Review the reports; PROCESS_PASS is not mesh acceptance."
            )
        self.run_button.setEnabled(True)
        self.stop_button.setEnabled(False)
        self.geometry_combo.setEnabled(True)
        self.method_combo.setEnabled(True)

    def _stop(self) -> None:
        if self.worker is not None:
            self.worker.request_stop()
            self.status_label.setText("Stopping experiment processes...")

    def _open_output(self) -> None:
        output = Path(self.output_edit.text()).expanduser().resolve()
        if output == self.repository_root or self.repository_root in output.parents:
            QMessageBox.warning(
                self, "Unsafe output path",
                "Experiment output must be outside the OneFLOW source tree.",
            )
            return
        if output.exists() and not output.is_dir():
            QMessageBox.warning(self, "Invalid output path", "The output path is a file.")
            return
        output.mkdir(parents=True, exist_ok=True)
        QDesktopServices.openUrl(QUrl.fromLocalFile(str(output)))

    def closeEvent(self, event) -> None:
        if self.worker is not None and self.worker.isRunning():
            self.worker.request_stop()
            if not self.worker.wait(15000):
                QMessageBox.warning(
                    self, "Experiment is still stopping",
                    "The experiment process tree has not stopped yet. Keep this dialog open.",
                )
                event.ignore()
                return
        event.accept()
