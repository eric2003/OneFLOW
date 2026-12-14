"""Query and display dependency information from the running OneFLOW binary."""

from __future__ import annotations

from pathlib import Path

from PySide6.QtWidgets import (
    QDialog,
    QHeaderView,
    QHBoxLayout,
    QLabel,
    QPushButton,
    QTableWidget,
    QTableWidgetItem,
    QVBoxLayout,
)

from .runtime_environment import query_runtime_environment
from .runtime_capabilities import RuntimeCapabilityService


class RuntimeEnvironmentDialog(QDialog):
    """Display runtime versions and the modules loaded by a OneFLOW process."""

    def __init__(
        self,
        executable: str | Path,
        parent=None,
        *,
        capability_service: RuntimeCapabilityService | None = None,
    ) -> None:
        super().__init__(parent)
        self._executable = Path(executable).expanduser().resolve()
        self._capability_service = capability_service

        self.setWindowTitle("OneFLOW Runtime Environment")
        self.resize(1120, 520)

        layout = QVBoxLayout(self)
        self.summary_label = QLabel("Querying the selected OneFLOW executable...")
        self.summary_label.setWordWrap(True)
        layout.addWidget(self.summary_label)
        self.capability_label = QLabel("")
        self.capability_label.setWordWrap(True)
        layout.addWidget(self.capability_label)

        self.table = QTableWidget(0, 6, self)
        self.table.setHorizontalHeaderLabels(
            [
                "Dependency",
                "Runtime version",
                "Header version",
                "Version consistency",
                "Status",
                "Loaded module",
            ]
        )
        self.table.setEditTriggers(QTableWidget.EditTrigger.NoEditTriggers)
        self.table.setSelectionBehavior(
            QTableWidget.SelectionBehavior.SelectRows
        )
        self.table.setAlternatingRowColors(True)
        self.table.horizontalHeader().setSectionResizeMode(
            QHeaderView.ResizeMode.ResizeToContents
        )
        self.table.horizontalHeader().setStretchLastSection(True)
        layout.addWidget(self.table, 1)

        button_layout = QHBoxLayout()
        button_layout.addStretch(1)
        refresh_button = QPushButton("Refresh")
        refresh_button.clicked.connect(lambda checked=False: self.refresh(force=True))
        button_layout.addWidget(refresh_button)
        close_button = QPushButton("Close")
        close_button.clicked.connect(self.accept)
        button_layout.addWidget(close_button)
        layout.addLayout(button_layout)

        self.refresh()

    def refresh(self, *, force: bool = False) -> None:
        """Display the cached capability snapshot or explicitly refresh it."""
        if self._capability_service is not None:
            snapshot = self._capability_service.refresh() if force else self._capability_service.snapshot()
            self.capability_label.setText(
                f"Platform: {snapshot.platform_key} | "
                f"User data: {snapshot.user_data_status} "
                f"({snapshot.user_data_root or snapshot.user_data_detail or 'unavailable'}) | "
                f"Geometry CLI: {snapshot.geometry_cli.status} | "
                f"Gmsh: {snapshot.gmsh.status}"
                + (f" ({snapshot.gmsh.version})" if snapshot.gmsh.version else "")
            )
            document = snapshot.environment_document
            if document is None:
                detail = snapshot.oneflow.detail or snapshot.oneflow.status
                self.summary_label.setText(f"Could not query runtime environment: {detail}")
                self.table.setRowCount(0)
                return
            if snapshot.oneflow.path is not None:
                self._executable = snapshot.oneflow.path
        else:
            self.capability_label.clear()
            try:
                document = query_runtime_environment(self._executable)
            except (OSError, RuntimeError, ValueError) as error:
                self.summary_label.setText(
                    f"Could not query runtime environment: {error}"
                )
                self.table.setRowCount(0)
                return

        oneflow = document["oneflow"]
        build = document["build"]
        self.summary_label.setText(
            f"OneFLOW {oneflow.get('version', 'unknown')} | "
            f"{build.get('compiler', 'unknown')} "
            f"{build.get('compiler_version', '')} | "
            f"{build.get('configuration', 'unknown')} | "
            f"FP: {build.get('floating_point_mode', 'unknown')} | "
            f"Executable: {self._executable}"
        )

        dependencies = document["dependencies"]
        self.table.setRowCount(len(dependencies))
        for row, dependency in enumerate(dependencies):
            runtime = dependency.get("runtime_version") or {}
            header = dependency.get("header_version") or {}
            runtime_value = runtime.get("value")
            runtime_source = runtime.get("source")
            runtime_text = (
                f"{runtime_value} ({runtime_source})"
                if runtime_value
                else "Unavailable"
            )
            header_text = header.get("value") or "—"
            compatibility = dependency.get("version_compatibility") or {}
            compatibility_status = compatibility.get("status", "unknown")
            compatibility_basis = compatibility.get("basis", "")
            compatibility_text = (
                f"{compatibility_status} ({compatibility_basis})"
                if compatibility_basis
                else compatibility_status
            )
            compatibility_detail = compatibility.get("detail", "")
            runtime_library = dependency.get("runtime_library") or {}
            module_path = runtime_library.get("module_path") or "—"
            linkage = runtime_library.get("linkage")
            if linkage:
                module_text = f"{linkage}: {module_path}"
            else:
                module_text = module_path

            values = (
                dependency.get("name", "Unknown"),
                runtime_text,
                header_text,
                compatibility_text,
                dependency.get("status", "unknown"),
                module_text,
            )
            for column, value in enumerate(values):
                item = QTableWidgetItem(str(value))
                if column == 2:
                    header_source = header.get("source", "compile-time")
                    header_path = header.get("header_path")
                    tooltip = str(header_source)
                    if header_path:
                        tooltip += f"\\n{header_path}"
                    item.setToolTip(tooltip)
                elif column == 3:
                    item.setToolTip(str(compatibility_detail))
                elif column == 5:
                    item.setToolTip(str(module_path))
                self.table.setItem(row, column, item)

        self.table.resizeRowsToContents()
