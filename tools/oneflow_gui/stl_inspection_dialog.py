"""Native C++ STL geometry and topology inspection dialog."""

from __future__ import annotations

import json
import math
from pathlib import Path

from PySide6.QtCore import QProcess
from PySide6.QtWidgets import (
    QDialog,
    QFileDialog,
    QFormLayout,
    QHBoxLayout,
    QLabel,
    QLineEdit,
    QMessageBox,
    QPlainTextEdit,
    QPushButton,
    QVBoxLayout,
)

from .executable_discovery import discover_geometry_executable


def build_stl_inspection_arguments(
    input_path: Path,
    report_path: Path | None = None,
    topology_weld_tolerance: float = 1.0e-9,
) -> list[str]:
    """Build arguments for the native inspect-stl command."""
    tolerance = float(topology_weld_tolerance)
    if not math.isfinite(tolerance) or tolerance <= 0.0:
        raise ValueError("Topology weld tolerance must be positive and finite.")
    arguments = ["inspect-stl", "--input", str(input_path)]
    if report_path is not None:
        arguments.extend(["--output", str(report_path)])
    arguments.extend(["--topology-weld-tolerance", format(tolerance, ".17g")])
    return arguments


class StlInspectionDialog(QDialog):
    """Run read-only STL inspection through the prebuilt C++ geometry CLI."""

    def __init__(self, repository_root: Path, parent=None) -> None:
        super().__init__(parent)
        self.repository_root = Path(repository_root).resolve()
        self.setWindowTitle("STL Inspection (Native C++)")
        self.resize(820, 620)
        self.setMinimumSize(660, 480)

        self.process = QProcess(self)
        self.process.readyReadStandardOutput.connect(self._stdout)
        self.process.readyReadStandardError.connect(self._stderr)
        self.process.finished.connect(self._finished)
        self.process.errorOccurred.connect(self._process_error)
        self._stdout_text = ""

        root = QVBoxLayout(self)
        heading = QLabel("STL Geometry & Topology Inspection")
        heading.setStyleSheet("font-size: 20px; font-weight: 650;")
        root.addWidget(heading)
        description = QLabel(
            "The native C++ inspector reports facet geometry quality and independently "
            "analyzes welded surface topology. The source STL is never modified. "
            "A successful topology report is not a CFD-readiness certification."
        )
        description.setWordWrap(True)
        root.addWidget(description)

        form = QFormLayout()
        self.input_path = QLineEdit()
        self.input_path.setObjectName("stlInspectionInput")
        input_row = QHBoxLayout()
        input_row.addWidget(self.input_path, 1)
        input_browse = QPushButton("Browse...")
        input_browse.clicked.connect(self._browse_input)
        input_row.addWidget(input_browse)
        form.addRow("Input STL:", input_row)

        self.report_path = QLineEdit()
        self.report_path.setObjectName("stlInspectionReport")
        report_row = QHBoxLayout()
        report_row.addWidget(self.report_path, 1)
        report_browse = QPushButton("Browse...")
        report_browse.clicked.connect(self._browse_report)
        report_row.addWidget(report_browse)
        form.addRow("JSON report (optional):", report_row)

        self.weld_tolerance = QLineEdit("1e-9")
        self.weld_tolerance.setObjectName("stlInspectionWeldTolerance")
        form.addRow("Topology weld tolerance:", self.weld_tolerance)
        root.addLayout(form)

        actions = QHBoxLayout()
        self.inspect_button = QPushButton("Inspect with C++")
        self.inspect_button.setObjectName("stlInspectionRun")
        self.inspect_button.clicked.connect(self._inspect)
        actions.addWidget(self.inspect_button)
        actions.addStretch(1)
        root.addLayout(actions)

        self.output = QPlainTextEdit()
        self.output.setObjectName("stlInspectionLog")
        self.output.setReadOnly(True)
        self.output.setMaximumBlockCount(4000)
        root.addWidget(self.output, 1)

    def _browse_input(self) -> None:
        path, _ = QFileDialog.getOpenFileName(
            self, "Select STL to inspect", "", "STL files (*.stl);;All files (*)"
        )
        if path:
            self.input_path.setText(path)

    def _browse_report(self) -> None:
        path, _ = QFileDialog.getSaveFileName(
            self, "Save inspection JSON report", self.report_path.text(),
            "JSON files (*.json);;All files (*)",
        )
        if path:
            self.report_path.setText(path)

    def _inspect(self) -> None:
        if self.process.state() != QProcess.ProcessState.NotRunning:
            return
        source_text = self.input_path.text().strip()
        if not source_text:
            QMessageBox.warning(self, "STL inspection", "Select an input STL file.")
            return
        source = Path(source_text).expanduser().resolve()
        if not source.is_file():
            QMessageBox.warning(self, "STL inspection", f"Input STL does not exist: {source}")
            return

        report_text = self.report_path.text().strip()
        report = Path(report_text).expanduser().resolve() if report_text else None
        if report is not None and source == report:
            QMessageBox.warning(
                self, "STL inspection",
                "The JSON report path must differ from the input STL path.",
            )
            return
        try:
            tolerance = float(self.weld_tolerance.text().strip())
            arguments = build_stl_inspection_arguments(source, report, tolerance)
            executable = discover_geometry_executable(self.repository_root)
        except (ValueError, FileNotFoundError) as error:
            QMessageBox.warning(self, "Native C++ executable unavailable", str(error))
            return

        self._stdout_text = ""
        self.output.clear()
        self.output.appendPlainText(f"$ {executable} {' '.join(arguments)}")
        self.inspect_button.setEnabled(False)
        self.process.setWorkingDirectory(str(self.repository_root))
        self.process.start(str(executable), arguments)

    def _stdout(self) -> None:
        chunk = bytes(self.process.readAllStandardOutput()).decode("utf-8", errors="replace")
        if chunk:
            self._stdout_text += chunk
            self.output.appendPlainText(chunk.rstrip())

    def _stderr(self) -> None:
        chunk = bytes(self.process.readAllStandardError()).decode("utf-8", errors="replace")
        if chunk:
            self.output.appendPlainText(chunk.rstrip())

    def _process_error(self, error) -> None:
        if error == QProcess.ProcessError.FailedToStart:
            self.inspect_button.setEnabled(True)
            self.output.appendPlainText(
                f"ERROR: could not start native C++ executable: {self.process.errorString()}"
            )

    def _finished(self, exit_code: int, _exit_status) -> None:
        self._stdout()
        self._stderr()
        self.inspect_button.setEnabled(True)
        if exit_code != 0:
            self.output.appendPlainText(f"Inspection failed (exit code {exit_code}).")
            return
        try:
            report = json.loads(self._stdout_text)
        except json.JSONDecodeError as error:
            self.output.appendPlainText(f"ERROR: native inspector returned invalid JSON: {error}")
            return

        self.output.appendPlainText("")
        self.output.appendPlainText("Inspection summary")
        self.output.appendPlainText(f"Triangles: {report['triangle_count']}")
        self.output.appendPlainText(f"Surface area: {report['surface_area']:.12g}")
        if report["has_bounds"]:
            self.output.appendPlainText(
                f"Bounds: {report['bounds_min']} to {report['bounds_max']}"
            )
        self.output.appendPlainText(
            f"Degenerate triangles: {report['degenerate_triangle_count']}; "
            f"zero normals: {report['zero_normal_count']}; "
            f"non-unit normals: {report['non_unit_normal_count']}; "
            f"winding mismatches: {report['normal_winding_mismatch_count']}"
        )
        self.output.appendPlainText(f"Topology: {report['topology_assessment']}")
        if report["topology_assessment"] == "evaluated":
            topology = report["topology"]
            self.output.appendPlainText(
                f"Boundary edges: {topology['boundary_edge_count']}; "
                f"non-manifold edges: {topology['non_manifold_edge_count']}"
            )
            self.output.appendPlainText(
                f"Connected components: {topology['connected_component_count']}; "
                f"Euler characteristic: {topology['euler_characteristic']}"
            )
            self.output.appendPlainText(
                f"Closed two-manifold: {topology['is_closed_two_manifold']}; "
                f"genus-zero shell: {topology['is_closed_genus_zero_shell']}; "
                f"outward orientation: {topology['has_consistent_outward_orientation']}"
            )
        else:
            self.output.appendPlainText(f"Topology diagnostic: {report.get('topology_error', '')}")
        self.output.appendPlainText("CFD readiness: not assessed")
        report_text = self.report_path.text().strip()
        if report_text:
            target = Path(report_text).expanduser()
            if target.is_file() and target.stat().st_size > 0:
                self.output.appendPlainText(f"JSON report saved: {target}")
            else:
                self.output.appendPlainText("ERROR: JSON report file was not created.")
