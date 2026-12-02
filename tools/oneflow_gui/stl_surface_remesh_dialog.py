"""GUI for Gmsh-driven sparse STL surface reparameterization and remeshing."""
from __future__ import annotations

import json
import shlex
import subprocess
import sys
from pathlib import Path

from PySide6.QtCore import QProcess
from PySide6.QtWidgets import (
    QDialog, QFileDialog, QFormLayout, QHBoxLayout, QLabel, QLineEdit,
    QMessageBox, QPlainTextEdit, QPushButton, QVBoxLayout,
)

from .user_data_paths import UserDataPaths


class StlSurfaceRemeshDialog(QDialog):
    """Rebuild a parametrizable surface from sparse STL facets and remesh with Gmsh."""

    def __init__(self, repository_root: Path, parent=None) -> None:
        super().__init__(parent)
        self.repository_root = Path(repository_root).resolve()
        self.setWindowTitle("STL Surface Reparameterization & Remeshing")
        self.resize(760, 620)
        self.setMinimumSize(620, 500)
        self.process = QProcess(self)
        self.process.readyReadStandardOutput.connect(self._stdout)
        self.process.readyReadStandardError.connect(self._stderr)
        self.process.finished.connect(self._finished)

        root = QVBoxLayout(self)
        heading = QLabel("STL Surface Reparameterization & Remeshing")
        heading.setStyleSheet("font-size: 20px; font-weight: 650;")
        root.addWidget(heading)
        intro = QLabel(
            "Input may be an extremely sparse planar STL (for example, one rectangle "
            "represented by two triangles). Gmsh classifies the discrete surface, "
            "creates a parametrizable geometry and generates a new 2-D mesh. "
            "No Python-side triangle subdivision is used."
        )
        intro.setWordWrap(True)
        root.addWidget(intro)

        form = QFormLayout()
        self.input_stl = QLineEdit()
        self.input_stl.setObjectName("surfaceRemeshInputStl")
        input_row = QHBoxLayout()
        input_row.addWidget(self.input_stl, 1)
        browse = QPushButton("Browse...")
        browse.clicked.connect(self._browse_input)
        input_row.addWidget(browse)
        form.addRow("Input STL:", input_row)

        self.gmsh_path = QLineEdit("gmsh")
        self.gmsh_path.setObjectName("surfaceRemeshGmshPath")
        form.addRow("Gmsh executable:", self.gmsh_path)

        self.mesh_size = QLineEdit("0.5")
        self.mesh_size.setObjectName("surfaceRemeshMeshSize")
        form.addRow("Target mesh size:", self.mesh_size)

        self.output_dir = QLineEdit(str(UserDataPaths.discover().mesh_generation / "surface-remeshing"))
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
        self.demo_button.clicked.connect(self._run_demo)
        actions.addWidget(self.demo_button)
        self.run_button = QPushButton("Remesh with Gmsh")
        self.run_button.setObjectName("surfaceRemeshRun")
        self.run_button.clicked.connect(self._run)
        actions.addWidget(self.run_button)
        root.addLayout(actions)

        self.output = QPlainTextEdit()
        self.output.setObjectName("surfaceRemeshOutput")
        self.output.setReadOnly(True)
        self.output.setMaximumBlockCount(2000)
        root.addWidget(self.output, 1)

    def _browse_input(self) -> None:
        path, _ = QFileDialog.getOpenFileName(self, "Select sparse STL", "", "STL files (*.stl)")
        if path:
            self.input_stl.setText(path)

    def _browse_output(self) -> None:
        path = QFileDialog.getExistingDirectory(self, "Select remeshing output directory",
                                                self.output_dir.text())
        if path:
            self.output_dir.setText(path)

    def _arguments(self, demo: bool = False) -> list[str]:
        size = float(self.mesh_size.text())
        if size <= 0:
            raise ValueError("Target mesh size must be positive.")
        output = Path(self.output_dir.text()).expanduser()
        script = self.repository_root / "grid" / "stl_to_gmsh" / "remesh_sparse_surface.py"
        args = [str(script), "--output-dir", str(output), "--gmsh", self.gmsh_path.text().strip(),
                "--mesh-size", str(size)]
        if demo:
            args.append("--create-demo")
        else:
            source = Path(self.input_stl.text()).expanduser()
            if not source.is_file():
                raise ValueError("Select an existing input STL, or use the two-triangle demo.")
            args += ["--input", str(source)]
        return args

    def _start(self, demo: bool) -> None:
        try:
            args = self._arguments(demo)
        except (OSError, ValueError) as error:
            QMessageBox.warning(self, "Invalid remeshing settings", str(error))
            return
        self.run_button.setEnabled(False)
        self.demo_button.setEnabled(False)
        command = [sys.executable, *args]
        self.output.appendPlainText("Command: " + (
            subprocess.list2cmdline(command) if sys.platform == "win32" else shlex.join(command)
        ))
        self.process.start(sys.executable, args)

    def _run(self) -> None:
        self._start(False)

    def _run_demo(self) -> None:
        self._start(True)

    def _stdout(self) -> None:
        self.output.appendPlainText(bytes(self.process.readAllStandardOutput()).decode("utf-8", "replace"))

    def _stderr(self) -> None:
        self.output.appendPlainText(bytes(self.process.readAllStandardError()).decode("utf-8", "replace"))

    def _finished(self, exit_code: int, _status) -> None:
        self.run_button.setEnabled(True)
        self.demo_button.setEnabled(True)
        self.output.appendPlainText(f"Remeshing {'PASS' if exit_code == 0 else 'FAILED'} (exit {exit_code}).")
