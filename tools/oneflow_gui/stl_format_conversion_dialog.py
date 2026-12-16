"""Native C++ ASCII/Binary STL conversion dialog."""

from __future__ import annotations

from pathlib import Path

from PySide6.QtCore import QProcess
from PySide6.QtWidgets import (
    QComboBox,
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


def build_stl_conversion_arguments(
    input_path: Path, output_path: Path, output_format: str
) -> list[str]:
    """Build arguments for the native convert-stl command."""
    if output_format not in {"ascii", "binary"}:
        raise ValueError("Output format must be 'ascii' or 'binary'.")
    return [
        "convert-stl",
        "--input", str(input_path),
        "--output", str(output_path),
        "--format", output_format,
    ]


class StlFormatConversionDialog(QDialog):
    """Run ASCII/Binary STL conversion through the prebuilt C++ geometry CLI."""

    def __init__(self, repository_root: Path, parent=None) -> None:
        super().__init__(parent)
        self.repository_root = Path(repository_root).resolve()
        self.setWindowTitle("STL Format Conversion (Native C++)")
        self.resize(760, 520)
        self.setMinimumSize(620, 420)

        self.process = QProcess(self)
        self.process.readyReadStandardOutput.connect(self._stdout)
        self.process.readyReadStandardError.connect(self._stderr)
        self.process.finished.connect(self._finished)
        self.process.errorOccurred.connect(self._process_error)

        root = QVBoxLayout(self)
        heading = QLabel("ASCII STL ↔ Binary STL")
        heading.setStyleSheet("font-size: 20px; font-weight: 650;")
        root.addWidget(heading)
        description = QLabel(
            "Conversion is executed by the native OneFLOW_Geometry_CLI and its "
            "C++ STL reader/writer. Python is not used to transform the mesh. "
            "Binary facet attributes that cannot be represented in ASCII are "
            "rejected rather than silently discarded."
        )
        description.setWordWrap(True)
        root.addWidget(description)

        form = QFormLayout()
        self.input_path = QLineEdit()
        self.input_path.setObjectName("stlConversionInput")
        input_row = QHBoxLayout()
        input_row.addWidget(self.input_path, 1)
        input_browse = QPushButton("Browse...")
        input_browse.clicked.connect(self._browse_input)
        input_row.addWidget(input_browse)
        form.addRow("Input STL:", input_row)

        self.output_format = QComboBox()
        self.output_format.setObjectName("stlConversionFormat")
        self.output_format.addItem("Binary STL", "binary")
        self.output_format.addItem("ASCII STL", "ascii")
        self.output_format.currentIndexChanged.connect(self._update_suggested_output)
        form.addRow("Output format:", self.output_format)

        self.output_path = QLineEdit()
        self.output_path.setObjectName("stlConversionOutput")
        output_row = QHBoxLayout()
        output_row.addWidget(self.output_path, 1)
        output_browse = QPushButton("Browse...")
        output_browse.clicked.connect(self._browse_output)
        output_row.addWidget(output_browse)
        form.addRow("Output STL:", output_row)
        root.addLayout(form)

        actions = QHBoxLayout()
        self.convert_button = QPushButton("Convert with C++")
        self.convert_button.setObjectName("stlConversionRun")
        self.convert_button.clicked.connect(self._convert)
        actions.addWidget(self.convert_button)
        actions.addStretch(1)
        root.addLayout(actions)

        self.output = QPlainTextEdit()
        self.output.setObjectName("stlConversionLog")
        self.output.setReadOnly(True)
        self.output.setMaximumBlockCount(2000)
        root.addWidget(self.output, 1)

    def _browse_input(self) -> None:
        path, _ = QFileDialog.getOpenFileName(
            self, "Select input STL", "", "STL files (*.stl);;All files (*)"
        )
        if path:
            self.input_path.setText(path)
            self._update_suggested_output()

    def _browse_output(self) -> None:
        path, _ = QFileDialog.getSaveFileName(
            self, "Select output STL", self.output_path.text(),
            "STL files (*.stl);;All files (*)",
        )
        if path:
            self.output_path.setText(path)

    def _update_suggested_output(self) -> None:
        source_text = self.input_path.text().strip()
        if not source_text:
            return
        source = Path(source_text)
        target_format = str(self.output_format.currentData())
        suffix = "_binary.stl" if target_format == "binary" else "_ascii.stl"
        self.output_path.setText(str(source.with_name(source.stem + suffix)))

    def _convert(self) -> None:
        if self.process.state() != QProcess.ProcessState.NotRunning:
            return
        source_text = self.input_path.text().strip()
        output_text = self.output_path.text().strip()
        if not source_text or not output_text:
            QMessageBox.warning(self, "STL conversion", "Select both input and output STL files.")
            return
        source = Path(source_text).expanduser().resolve()
        target = Path(output_text).expanduser().resolve()
        if not source.is_file():
            QMessageBox.warning(self, "STL conversion", f"Input STL does not exist: {source}")
            return
        if source == target:
            QMessageBox.warning(
                self, "STL conversion",
                "Input and output paths must be different; the source will not be overwritten.",
            )
            return
        try:
            executable = discover_geometry_executable(self.repository_root)
            arguments = build_stl_conversion_arguments(
                source, target, str(self.output_format.currentData())
            )
        except (FileNotFoundError, ValueError) as error:
            QMessageBox.warning(self, "Native C++ executable unavailable", str(error))
            return

        self.output.appendPlainText(f"$ {executable} {' '.join(arguments)}")
        self.convert_button.setEnabled(False)
        self.process.setWorkingDirectory(str(self.repository_root))
        self.process.start(str(executable), arguments)

    def _stdout(self) -> None:
        text = bytes(self.process.readAllStandardOutput()).decode("utf-8", errors="replace")
        if text:
            self.output.appendPlainText(text.rstrip())

    def _stderr(self) -> None:
        text = bytes(self.process.readAllStandardError()).decode("utf-8", errors="replace")
        if text:
            self.output.appendPlainText(text.rstrip())

    def _process_error(self, error) -> None:
        if error == QProcess.ProcessError.FailedToStart:
            self.convert_button.setEnabled(True)
            self.output.appendPlainText(
                f"ERROR: could not start native C++ executable: {self.process.errorString()}"
            )

    def _finished(self, exit_code: int, _exit_status) -> None:
        self.convert_button.setEnabled(True)
        if exit_code == 0:
            output = Path(self.output_path.text().strip()).expanduser()
            if output.is_file() and output.stat().st_size > 0:
                self.output.appendPlainText(f"Conversion completed: {output}")
            else:
                self.output.appendPlainText(
                    "ERROR: C++ CLI returned success but the output STL is missing or empty."
                )
        else:
            self.output.appendPlainText(f"Conversion failed (exit code {exit_code}).")
