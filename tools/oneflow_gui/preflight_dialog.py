"""Standalone GUI entry point for the deterministic engineering preflight."""

from __future__ import annotations

import subprocess
import sys
from pathlib import Path

from PySide6.QtCore import QThread, Signal
from PySide6.QtWidgets import (
    QDialog,
    QHBoxLayout,
    QLabel,
    QMessageBox,
    QPlainTextEdit,
    QPushButton,
    QVBoxLayout,
)


class PreflightWorker(QThread):
    """Run the existing preflight CLI without blocking the Qt event loop."""

    output_ready = Signal(str)
    completed = Signal(bool, int, str)

    def __init__(self, repository_root: Path) -> None:
        super().__init__()
        self._repository_root = repository_root.resolve()

    def run(self) -> None:
        command = [
            sys.executable,
            "-m",
            "tools.verification.preflight",
        ]
        try:
            result = subprocess.run(
                command,
                cwd=self._repository_root,
                capture_output=True,
                text=True,
                encoding="utf-8",
                errors="replace",
                timeout=120,
                check=False,
            )
        except (OSError, subprocess.TimeoutExpired) as error:
            message = str(error)
            self.output_ready.emit(f"ERROR: {message}")
            self.completed.emit(False, -1, message)
            return

        output = result.stdout or ""
        if result.stderr:
            output = f"{output.rstrip()}\n\nSTDERR:\n{result.stderr}"
        if output:
            self.output_ready.emit(output.rstrip())
        self.completed.emit(
            result.returncode == 0,
            result.returncode,
            output.rstrip(),
        )


class PreflightDialog(QDialog):
    """Display PASS/WARN/FAIL output from the canonical preflight command."""

    def __init__(self, repository_root: Path, parent=None) -> None:
        super().__init__(parent)
        self._repository_root = repository_root.resolve()
        self._worker: PreflightWorker | None = None

        self.setWindowTitle("Engineering Compliance")
        self.resize(900, 640)
        layout = QVBoxLayout(self)
        layout.addWidget(
            QLabel(
                "Runs the repository's read-only engineering preflight. "
                "This check does not compile code, launch Gmsh/CGNS, generate "
                "meshes, or run CFD."
            )
        )
        self.status_label = QLabel("Not run")
        self.status_label.setObjectName("preflightStatus")
        layout.addWidget(self.status_label)

        self.output_view = QPlainTextEdit()
        self.output_view.setReadOnly(True)
        self.output_view.setPlaceholderText(
            "Select Run preflight to inspect the current engineering contracts."
        )
        self.output_view.setLineWrapMode(QPlainTextEdit.LineWrapMode.NoWrap)
        layout.addWidget(self.output_view, 1)

        actions = QHBoxLayout()
        actions.addStretch(1)
        self.run_button = QPushButton("Run preflight")
        self.run_button.clicked.connect(self._start_preflight)
        actions.addWidget(self.run_button)
        self.close_button = QPushButton("Close")
        self.close_button.clicked.connect(self.accept)
        actions.addWidget(self.close_button)
        layout.addLayout(actions)

    def _start_preflight(self) -> None:
        if self._worker is not None and self._worker.isRunning():
            return
        self.output_view.clear()
        self.status_label.setText("Running engineering preflight...")
        self.run_button.setEnabled(False)
        self.close_button.setEnabled(False)
        self._worker = PreflightWorker(self._repository_root)
        self._worker.output_ready.connect(self.output_view.setPlainText)
        self._worker.completed.connect(self._finish_preflight)
        self._worker.start()

    def _finish_preflight(
        self, succeeded: bool, return_code: int, output: str
    ) -> None:
        if succeeded:
            self.status_label.setText("PASS: engineering preflight completed.")
        else:
            self.status_label.setText(
                f"FAIL: engineering preflight exited with code {return_code}."
            )
            if not output:
                self.output_view.setPlainText(
                    "Preflight did not produce a report. Check the Python "
                    "environment and repository path."
                )
        self.run_button.setEnabled(True)
        self.close_button.setEnabled(True)

    def closeEvent(self, event) -> None:
        if self._worker is not None and self._worker.isRunning():
            QMessageBox.information(
                self,
                "Preflight is running",
                "Wait for the read-only engineering check to finish before closing.",
            )
            event.ignore()
            return
        event.accept()
