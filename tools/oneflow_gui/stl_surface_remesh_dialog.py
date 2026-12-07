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
            "or provide your own STL. The Circular T-junction series includes a protected "
            "known-good baseline and independently reported candidate methods. The OECD/NEA–Vattenfall "
            "group also provides similarity-preserving, main-only, branch-only and engineering-reference "
            "length sequences. The table displays both axial lengths and their length/radius ratios. "
            "Each selected case is generated independently and remeshed by Gmsh; the application does not "
            "subdivide triangles."
        )
        intro.setWordWrap(True)
        root.addWidget(intro)

        self.case_tree = QTreeWidget()
        self.case_tree.setObjectName("surfaceRemeshCaseTree")
        self.case_tree.setHeaderLabels([
            "Built-in STL test cases / experiment",
            "Main half-length / branch length (mm)",
            "Lmain,half/Rmain / Lbranch/Rbranch",
        ])
        self.case_tree.setColumnWidth(0, 470)
        self.case_tree.setColumnWidth(1, 235)
        self.case_tree.setColumnWidth(2, 180)
        self.case_tree.setAlternatingRowColors(True)
        self.case_tree.setMinimumHeight(190)
        planar_group = QTreeWidgetItem(self.case_tree)
        planar_group.setText(0, "Planar rectangle stress tests")
        tee_group = QTreeWidgetItem(self.case_tree)
        tee_group.setText(0, "3-D intersecting-cylinder wall fixtures")
        historical_group = QTreeWidgetItem(self.case_tree)
        historical_group.setText(0, "Historical known-good reference")
        circular_study_group = QTreeWidgetItem(self.case_tree)
        circular_study_group.setText(
            0, "Circular T-junction — 10/8 mm reference and radius-ratio studies"
        )
        oecd_group = QTreeWidgetItem(self.case_tree)
        oecd_group.setText(0, "T-Junction: OECD/NEA–Vattenfall")
        oecd_ratio_group = QTreeWidgetItem(oecd_group)
        oecd_ratio_group.setText(
            0, "Truncated OECD/NEA–Vattenfall geometry — similarity baseline (210/250 mm)"
        )
        oecd_engineering_group = QTreeWidgetItem(oecd_group)
        oecd_engineering_group.setText(
            0, "Engineering geometry — 70/50 mm (1220/693 mm lengths)"
        )
        oecd_length_group = QTreeWidgetItem(oecd_group)
        oecd_length_group.setText(
            0, "Axial length studies — 70/50 mm radii; fixed wall mesh density"
        )
        oecd_length_group.setToolTip(
            0,
            "Main length is specified as the half-length from the junction centre to one end; "
            "the full straight main-pipe length is twice this value. Ratios are "
            "main_half_length/main_radius and branch_length/branch_radius. "
            "All length-study rows keep the source and target wall mesh sizes fixed.",
        )
        oecd_similarity_group = QTreeWidgetItem(oecd_length_group)
        oecd_similarity_group.setText(0, "A. Similarity-preserving length sequence")
        oecd_main_length_group = QTreeWidgetItem(oecd_length_group)
        oecd_main_length_group.setText(0, "B. Main-pipe length sequence — branch fixed at 250 mm")
        oecd_branch_length_group = QTreeWidgetItem(oecd_length_group)
        oecd_branch_length_group.setText(0, "C. Branch length sequence — main half-length fixed at 1220 mm")
        oecd_engineering_length_group = QTreeWidgetItem(oecd_length_group)
        oecd_engineering_length_group.setText(0, "D. OECD/NEA–Vattenfall engineering reference")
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

        series_choices = (
            (
                "circular_tee_historical_known_good_baseline",
                "Known-good historical baseline — equal-radius 0.5 / 0.5",
                "The original 18e4e95 reference generator and settings: equal-radius 0.5 m cylinders, source max edge 0.12 m, target wall size 0.03 m, forced parametrizable patches, analytic intersection nodes and three clean port loops.",
                True,
            ),
            (
                "circular_tee_current_baseline",
                "Current geometry baseline — 10 / 8 mm",
                "Run the protected force-parametrizable-patches route on the current unequal-radius T-junction using the editable source and target sizes.",
                False,
            ),
            (
                "circular_tee_classifier_default",
                "Candidate — default surface classifier (10 / 8 mm)",
                "Run Gmsh ClassifySurfaces with the default parametrization mode on the current geometry.",
                False,
            ),
            (
                "circular_tee_simply_connected",
                "Candidate — simply-connected topology (10 / 8 mm)",
                "Run Gmsh createTopology(makeSimplyConnected=True) followed by createGeometry and remeshing on the current geometry.",
                False,
            ),
            (
                "circular_tee_compare_all",
                "Compare all 10 / 8 mm methods",
                "Run the protected baseline and both candidate methods against identical 10/8 mm source STL input.",
                False,
            ),
            (
                "circular_tee_radius_10_9",
                "Radius-ratio test — 10 / 9 mm",
                "Run all three Gmsh remeshing methods on the 10/9 mm near-equal-radius geometry.",
                False,
            ),
            (
                "circular_tee_radius_10_9_9",
                "Radius-ratio test — 10 / 9.9 mm",
                "Run all three Gmsh remeshing methods on the 10/9.9 mm near-equal-radius geometry.",
                False,
            ),
            (
                "circular_tee_radius_10_10",
                "Equal-radius limit — 10 / 10 mm",
                "Run all three Gmsh remeshing methods on the small-scale equal-radius limiting geometry.",
                False,
            ),
            (
                "circular_tee_density_coarse",
                "Manual STL density — coarse (2.0 → 1.0 mm)",
                "Same 10/8 mm Manual STL T-junction; source STL max edge 2.0 mm and target remesh size 1.0 mm. Compare all three Gmsh methods.",
                False,
            ),
            (
                "circular_tee_density_baseline",
                "Manual STL density — baseline (1.5 → 0.75 mm)",
                "Same 10/8 mm Manual STL T-junction; source STL max edge 1.5 mm and target remesh size 0.75 mm. Compare all three Gmsh methods.",
                False,
            ),
            (
                "circular_tee_density_fine",
                "Manual STL density — fine (1.0 → 0.5 mm)",
                "Same 10/8 mm Manual STL T-junction; source STL max edge 1.0 mm and target remesh size 0.5 mm. Compare all three Gmsh methods.",
                False,
            ),
            (
                "oecd_nea_vattenfall_wall_ratio_baseline_force",
                "Truncated OECD geometry — forced parametrizable patches",
                "70/50 mm radii; main half-length 210 mm and branch length 250 mm, preserving the 10/8 mm baseline's length/radius ratios. Wall-only STL; source max edge 10.5 mm, target 5.25 mm.",
                False,
            ),
            (
                "oecd_nea_vattenfall_wall_ratio_baseline_classifier",
                "Truncated OECD geometry — default classifier",
                "Same 70/50 mm ratio-scaled geometry and identical wall-only input settings as the protected baseline; tests Gmsh's default surface classifier.",
                False,
            ),
            (
                "oecd_nea_vattenfall_wall_ratio_baseline_simply_connected",
                "Truncated OECD geometry — simply-connected topology",
                "Same 70/50 mm ratio-scaled geometry and identical wall-only input settings; tests createTopology(makeSimplyConnected=True).",
                False,
            ),
            (
                "oecd_nea_vattenfall_wall_ratio_baseline_compare_all",
                "Compare methods — truncated OECD similarity baseline",
                "Run all three remeshing methods against the same 70/50 mm wall-only STL (main half-length 210 mm; branch length 250 mm; source 10.5 mm; target 5.25 mm).",
                False,
            ),
            (
                "oecd_nea_vattenfall_wall_coarse",
                "OECD/NEA–Vattenfall wall — coarse (30 → 15 mm)",
                "70/50 mm radii and 1220/693 mm lengths; wall-only open STL from the same analytic intersection generator as the 10/8 mm series. Source max edge 30 mm, target 15 mm.",
                False,
            ),
            (
                "oecd_nea_vattenfall_wall_baseline",
                "OECD/NEA–Vattenfall wall — baseline (20 → 10 mm)",
                "Same analytic wall generator and 70/50 mm engineering geometry; source max edge 20 mm, target 10 mm.",
                False,
            ),
            (
                "oecd_nea_vattenfall_wall_fine",
                "OECD/NEA–Vattenfall wall — fine (15 → 7.5 mm)",
                "Same analytic wall generator and 70/50 mm engineering geometry; source max edge 15 mm, target 7.5 mm.",
                False,
            ),
            (
                "oecd_nea_vattenfall_length_similarity_210_250",
                "Similarity — main half-length 210 mm / branch 250 mm",
                "Lmain,half/Rmain = 3.00; Lbranch/Rbranch = 5.00. Seed geometry; both lengths grow together, preserving both ratios.",
                False,
            ),
            (
                "oecd_nea_vattenfall_length_similarity_420_500",
                "Similarity — main half-length 420 mm / branch 500 mm",
                "Lmain,half/Rmain = 6.00; Lbranch/Rbranch = 10.00. Both axial lengths doubled; dimensionless ratios remain 3.00 and 5.00 relative to the seed.",
                False,
            ),
            (
                "oecd_nea_vattenfall_length_similarity_840_1000",
                "Similarity — main half-length 840 mm / branch 1000 mm",
                "Lmain,half/Rmain = 12.00; Lbranch/Rbranch = 20.00. Both axial lengths quadrupled relative to the seed.",
                False,
            ),
            (
                "oecd_nea_vattenfall_length_similarity_1680_2000",
                "Similarity — main half-length 1680 mm / branch 2000 mm",
                "Lmain,half/Rmain = 24.00; Lbranch/Rbranch = 40.00. Large similar-geometry test.",
                False,
            ),
            (
                "oecd_nea_vattenfall_length_main_210_250",
                "Main-only — main half-length 210 mm / branch 250 mm",
                "Lmain,half/Rmain = 3.00; Lbranch/Rbranch = 5.00. Branch length held at 250 mm.",
                False,
            ),
            (
                "oecd_nea_vattenfall_length_main_420_250",
                "Main-only — main half-length 420 mm / branch 250 mm",
                "Lmain,half/Rmain = 6.00; Lbranch/Rbranch = 5.00. Only the main pipe is lengthened.",
                False,
            ),
            (
                "oecd_nea_vattenfall_length_main_840_250",
                "Main-only — main half-length 840 mm / branch 250 mm",
                "Lmain,half/Rmain = 12.00; Lbranch/Rbranch = 5.00. Only the main pipe is lengthened.",
                False,
            ),
            (
                "oecd_nea_vattenfall_length_main_1220_250",
                "Main-only — main half-length 1220 mm / branch 250 mm",
                "Lmain,half/Rmain = 17.43; Lbranch/Rbranch = 5.00. OECD main half-length with the branch held at the similarity seed.",
                False,
            ),
            (
                "oecd_nea_vattenfall_length_main_1680_250",
                "Main-only — main half-length 1680 mm / branch 250 mm",
                "Lmain,half/Rmain = 24.00; Lbranch/Rbranch = 5.00. Extended main-pipe test.",
                False,
            ),
            (
                "oecd_nea_vattenfall_length_main_2440_250",
                "Main-only — main half-length 2440 mm / branch 250 mm",
                "Lmain,half/Rmain = 34.86; Lbranch/Rbranch = 5.00. Long main-pipe stress test.",
                False,
            ),
            (
                "oecd_nea_vattenfall_length_branch_1220_250",
                "Branch-only — main half-length 1220 mm / branch 250 mm",
                "Lmain,half/Rmain = 17.43; Lbranch/Rbranch = 5.00. Main half-length held at the OECD value.",
                False,
            ),
            (
                "oecd_nea_vattenfall_length_branch_1220_500",
                "Branch-only — main half-length 1220 mm / branch 500 mm",
                "Lmain,half/Rmain = 17.43; Lbranch/Rbranch = 10.00. Only the branch is lengthened.",
                False,
            ),
            (
                "oecd_nea_vattenfall_length_branch_1220_693",
                "Branch-only — main half-length 1220 mm / branch 693 mm",
                "Lmain,half/Rmain = 17.43; Lbranch/Rbranch = 13.86. OECD/NEA–Vattenfall branch length.",
                False,
            ),
            (
                "oecd_nea_vattenfall_length_branch_1220_1000",
                "Branch-only — main half-length 1220 mm / branch 1000 mm",
                "Lmain,half/Rmain = 17.43; Lbranch/Rbranch = 20.00. Only the branch is lengthened.",
                False,
            ),
            (
                "oecd_nea_vattenfall_length_branch_1220_1386",
                "Branch-only — main half-length 1220 mm / branch 1386 mm",
                "Lmain,half/Rmain = 17.43; Lbranch/Rbranch = 27.72. Twice the OECD branch length.",
                False,
            ),
            (
                "oecd_nea_vattenfall_length_branch_1220_2000",
                "Branch-only — main half-length 1220 mm / branch 2000 mm",
                "Lmain,half/Rmain = 17.43; Lbranch/Rbranch = 40.00. Long branch stress test.",
                False,
            ),
            (
                "oecd_nea_vattenfall_length_engineering_1220_693",
                "Engineering reference — main half-length 1220 mm / branch 693 mm",
                "Lmain,half/Rmain = 17.43; Lbranch/Rbranch = 13.86. Actual OECD/NEA–Vattenfall axial dimensions; compare against the independent length sweeps.",
                False,
            ),
        )
        for case_id, title, description, checked in series_choices:
            if case_id == "circular_tee_historical_known_good_baseline":
                parent_group = historical_group
            elif case_id.startswith("oecd_nea_vattenfall_wall_ratio_baseline_"):
                parent_group = oecd_ratio_group
            elif case_id.startswith("oecd_nea_vattenfall_length_similarity_"):
                parent_group = oecd_similarity_group
            elif case_id.startswith("oecd_nea_vattenfall_length_main_"):
                parent_group = oecd_main_length_group
            elif case_id.startswith("oecd_nea_vattenfall_length_branch_"):
                parent_group = oecd_branch_length_group
            elif case_id.startswith("oecd_nea_vattenfall_length_engineering_"):
                parent_group = oecd_engineering_length_group
            elif case_id.startswith("oecd_nea_vattenfall_wall_"):
                parent_group = oecd_engineering_group
            else:
                parent_group = circular_study_group
            item = QTreeWidgetItem(parent_group)
            item.setText(0, title)
            item.setToolTip(0, description)
            if case_id.startswith("oecd_nea_vattenfall_length_"):
                length_values = {
                    "oecd_nea_vattenfall_length_similarity_210_250": (210.0, 250.0),
                    "oecd_nea_vattenfall_length_similarity_420_500": (420.0, 500.0),
                    "oecd_nea_vattenfall_length_similarity_840_1000": (840.0, 1000.0),
                    "oecd_nea_vattenfall_length_similarity_1680_2000": (1680.0, 2000.0),
                    "oecd_nea_vattenfall_length_main_210_250": (210.0, 250.0),
                    "oecd_nea_vattenfall_length_main_420_250": (420.0, 250.0),
                    "oecd_nea_vattenfall_length_main_840_250": (840.0, 250.0),
                    "oecd_nea_vattenfall_length_main_1220_250": (1220.0, 250.0),
                    "oecd_nea_vattenfall_length_main_1680_250": (1680.0, 250.0),
                    "oecd_nea_vattenfall_length_main_2440_250": (2440.0, 250.0),
                    "oecd_nea_vattenfall_length_branch_1220_250": (1220.0, 250.0),
                    "oecd_nea_vattenfall_length_branch_1220_500": (1220.0, 500.0),
                    "oecd_nea_vattenfall_length_branch_1220_693": (1220.0, 693.0),
                    "oecd_nea_vattenfall_length_branch_1220_1000": (1220.0, 1000.0),
                    "oecd_nea_vattenfall_length_branch_1220_1386": (1220.0, 1386.0),
                    "oecd_nea_vattenfall_length_branch_1220_2000": (1220.0, 2000.0),
                    "oecd_nea_vattenfall_length_engineering_1220_693": (1220.0, 693.0),
                }
                main_half, branch_length = length_values[case_id]
                item.setText(1, f"{main_half:g} / {branch_length:g}")
                item.setText(
                    2,
                    f"{main_half / 70.0:.2f} / {branch_length / 50.0:.2f}",
                )
            item.setData(0, Qt.ItemDataRole.UserRole, case_id)
            item.setFlags(item.flags() | Qt.ItemFlag.ItemIsUserCheckable)
            item.setCheckState(
                0, Qt.CheckState.Checked if checked else Qt.CheckState.Unchecked
            )
            self.case_items[case_id] = item
        planar_group.setExpanded(True)
        tee_group.setExpanded(True)
        historical_group.setExpanded(True)
        circular_study_group.setExpanded(True)
        oecd_group.setExpanded(True)
        oecd_ratio_group.setExpanded(True)
        oecd_engineering_group.setExpanded(True)
        oecd_length_group.setExpanded(True)
        oecd_similarity_group.setExpanded(True)
        oecd_main_length_group.setExpanded(True)
        oecd_branch_length_group.setExpanded(True)
        oecd_engineering_length_group.setExpanded(True)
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
        self.gmsh_path.setToolTip(
            "Used by generic STL remeshing tasks. The Circular T-junction method series uses the Gmsh Python API available to the current Python interpreter."
        )
        form.addRow("Gmsh executable:", self.gmsh_path)
        self.mesh_size = QLineEdit("0.75")
        self.mesh_size.setObjectName("surfaceRemeshMeshSize")
        form.addRow("Target mesh size (mm for current T-junction):", self.mesh_size)
        self.source_mesh_size = QLineEdit("1.5")
        self.source_mesh_size.setObjectName("circularTeeSourceMeshSize")
        form.addRow("Small-scale T-junction source STL max edge length (mm):", self.source_mesh_size)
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

    def _comparison_arguments(self, case_id: str) -> list[str]:
        import math

        experiments = {
            "circular_tee_historical_known_good_baseline": {
                "geometry": "historical_equal_radius",
                "source_size": 0.12,
                "target_size": 0.03,
                "routes": ("force_parametrizable_patches",),
            },
            "circular_tee_current_baseline": {
                "geometry": "current_unequal_radius",
                "source_size": float(self.source_mesh_size.text()),
                "target_size": float(self.mesh_size.text()),
                "routes": ("force_parametrizable_patches",),
            },
            "circular_tee_classifier_default": {
                "geometry": "current_unequal_radius",
                "source_size": float(self.source_mesh_size.text()),
                "target_size": float(self.mesh_size.text()),
                "routes": ("classifier_default",),
            },
            "circular_tee_simply_connected": {
                "geometry": "current_unequal_radius",
                "source_size": float(self.source_mesh_size.text()),
                "target_size": float(self.mesh_size.text()),
                "routes": ("make_simply_connected_topology",),
            },
            "circular_tee_compare_all": {
                "geometry": "current_unequal_radius",
                "source_size": float(self.source_mesh_size.text()),
                "target_size": float(self.mesh_size.text()),
                "routes": (
                    "force_parametrizable_patches",
                    "classifier_default",
                    "make_simply_connected_topology",
                ),
            },
            "circular_tee_radius_10_9": {
                "geometry": "near_equal_radius_9",
                "source_size": float(self.source_mesh_size.text()),
                "target_size": float(self.mesh_size.text()),
                "routes": (
                    "force_parametrizable_patches",
                    "classifier_default",
                    "make_simply_connected_topology",
                ),
            },
            "circular_tee_radius_10_9_9": {
                "geometry": "near_equal_radius_9_9",
                "source_size": float(self.source_mesh_size.text()),
                "target_size": float(self.mesh_size.text()),
                "routes": (
                    "force_parametrizable_patches",
                    "classifier_default",
                    "make_simply_connected_topology",
                ),
            },
            "circular_tee_radius_10_10": {
                "geometry": "current_equal_radius_small_scale",
                "source_size": float(self.source_mesh_size.text()),
                "target_size": float(self.mesh_size.text()),
                "routes": (
                    "force_parametrizable_patches",
                    "classifier_default",
                    "make_simply_connected_topology",
                ),
            },
            "circular_tee_density_coarse": {
                "geometry": "current_unequal_radius",
                "source_size": 2.0,
                "target_size": 1.0,
                "routes": (
                    "force_parametrizable_patches",
                    "classifier_default",
                    "make_simply_connected_topology",
                ),
            },
            "circular_tee_density_baseline": {
                "geometry": "current_unequal_radius",
                "source_size": 1.5,
                "target_size": 0.75,
                "routes": (
                    "force_parametrizable_patches",
                    "classifier_default",
                    "make_simply_connected_topology",
                ),
            },
            "circular_tee_density_fine": {
                "geometry": "current_unequal_radius",
                "source_size": 1.0,
                "target_size": 0.5,
                "routes": (
                    "force_parametrizable_patches",
                    "classifier_default",
                    "make_simply_connected_topology",
                ),
            },
            "oecd_nea_vattenfall_wall_ratio_baseline_force": {
                "geometry": "oecd_nea_vattenfall_70_50_ratio_baseline",
                "source_size": 10.5,
                "target_size": 5.25,
                "routes": ("force_parametrizable_patches",),
            },
            "oecd_nea_vattenfall_wall_ratio_baseline_classifier": {
                "geometry": "oecd_nea_vattenfall_70_50_ratio_baseline",
                "source_size": 10.5,
                "target_size": 5.25,
                "routes": ("classifier_default",),
            },
            "oecd_nea_vattenfall_wall_ratio_baseline_simply_connected": {
                "geometry": "oecd_nea_vattenfall_70_50_ratio_baseline",
                "source_size": 10.5,
                "target_size": 5.25,
                "routes": ("make_simply_connected_topology",),
            },
            "oecd_nea_vattenfall_wall_ratio_baseline_compare_all": {
                "geometry": "oecd_nea_vattenfall_70_50_ratio_baseline",
                "source_size": 10.5,
                "target_size": 5.25,
                "routes": (
                    "force_parametrizable_patches",
                    "classifier_default",
                    "make_simply_connected_topology",
                ),
            },
            "oecd_nea_vattenfall_wall_coarse": {
                "geometry": "oecd_nea_vattenfall_70_50",
                "source_size": 30.0,
                "target_size": 15.0,
                "routes": (
                    "force_parametrizable_patches",
                    "classifier_default",
                    "make_simply_connected_topology",
                ),
            },
            "oecd_nea_vattenfall_wall_baseline": {
                "geometry": "oecd_nea_vattenfall_70_50",
                "source_size": 20.0,
                "target_size": 10.0,
                "routes": (
                    "force_parametrizable_patches",
                    "classifier_default",
                    "make_simply_connected_topology",
                ),
            },
            "oecd_nea_vattenfall_wall_fine": {
                "geometry": "oecd_nea_vattenfall_70_50",
                "source_size": 15.0,
                "target_size": 7.5,
                "routes": (
                    "force_parametrizable_patches",
                    "classifier_default",
                    "make_simply_connected_topology",
                ),
            },
            "oecd_nea_vattenfall_length_similarity_210_250": {
                "geometry": "oecd_nea_vattenfall_70_50_ratio_baseline",
                "main_half_length": 210.0,
                "branch_length": 250.0,
                "source_size": 10.5,
                "target_size": 5.25,
                "routes": (
                    "force_parametrizable_patches",
                    "classifier_default",
                    "make_simply_connected_topology",
                ),
            },
            "oecd_nea_vattenfall_length_similarity_420_500": {
                "geometry": "oecd_nea_vattenfall_70_50_ratio_baseline",
                "main_half_length": 420.0,
                "branch_length": 500.0,
                "source_size": 10.5,
                "target_size": 5.25,
                "routes": (
                    "force_parametrizable_patches",
                    "classifier_default",
                    "make_simply_connected_topology",
                ),
            },
            "oecd_nea_vattenfall_length_similarity_840_1000": {
                "geometry": "oecd_nea_vattenfall_70_50_ratio_baseline",
                "main_half_length": 840.0,
                "branch_length": 1000.0,
                "source_size": 10.5,
                "target_size": 5.25,
                "routes": (
                    "force_parametrizable_patches",
                    "classifier_default",
                    "make_simply_connected_topology",
                ),
            },
            "oecd_nea_vattenfall_length_similarity_1680_2000": {
                "geometry": "oecd_nea_vattenfall_70_50_ratio_baseline",
                "main_half_length": 1680.0,
                "branch_length": 2000.0,
                "source_size": 10.5,
                "target_size": 5.25,
                "routes": (
                    "force_parametrizable_patches",
                    "classifier_default",
                    "make_simply_connected_topology",
                ),
            },
            "oecd_nea_vattenfall_length_main_210_250": {
                "geometry": "oecd_nea_vattenfall_70_50_ratio_baseline",
                "main_half_length": 210.0,
                "branch_length": 250.0,
                "source_size": 10.5,
                "target_size": 5.25,
                "routes": (
                    "force_parametrizable_patches",
                    "classifier_default",
                    "make_simply_connected_topology",
                ),
            },
            "oecd_nea_vattenfall_length_main_420_250": {
                "geometry": "oecd_nea_vattenfall_70_50_ratio_baseline",
                "main_half_length": 420.0,
                "branch_length": 250.0,
                "source_size": 10.5,
                "target_size": 5.25,
                "routes": (
                    "force_parametrizable_patches",
                    "classifier_default",
                    "make_simply_connected_topology",
                ),
            },
            "oecd_nea_vattenfall_length_main_840_250": {
                "geometry": "oecd_nea_vattenfall_70_50_ratio_baseline",
                "main_half_length": 840.0,
                "branch_length": 250.0,
                "source_size": 10.5,
                "target_size": 5.25,
                "routes": (
                    "force_parametrizable_patches",
                    "classifier_default",
                    "make_simply_connected_topology",
                ),
            },
            "oecd_nea_vattenfall_length_main_1220_250": {
                "geometry": "oecd_nea_vattenfall_70_50_ratio_baseline",
                "main_half_length": 1220.0,
                "branch_length": 250.0,
                "source_size": 10.5,
                "target_size": 5.25,
                "routes": (
                    "force_parametrizable_patches",
                    "classifier_default",
                    "make_simply_connected_topology",
                ),
            },
            "oecd_nea_vattenfall_length_main_1680_250": {
                "geometry": "oecd_nea_vattenfall_70_50_ratio_baseline",
                "main_half_length": 1680.0,
                "branch_length": 250.0,
                "source_size": 10.5,
                "target_size": 5.25,
                "routes": (
                    "force_parametrizable_patches",
                    "classifier_default",
                    "make_simply_connected_topology",
                ),
            },
            "oecd_nea_vattenfall_length_main_2440_250": {
                "geometry": "oecd_nea_vattenfall_70_50_ratio_baseline",
                "main_half_length": 2440.0,
                "branch_length": 250.0,
                "source_size": 10.5,
                "target_size": 5.25,
                "routes": (
                    "force_parametrizable_patches",
                    "classifier_default",
                    "make_simply_connected_topology",
                ),
            },
            "oecd_nea_vattenfall_length_branch_1220_250": {
                "geometry": "oecd_nea_vattenfall_70_50_ratio_baseline",
                "main_half_length": 1220.0,
                "branch_length": 250.0,
                "source_size": 10.5,
                "target_size": 5.25,
                "routes": (
                    "force_parametrizable_patches",
                    "classifier_default",
                    "make_simply_connected_topology",
                ),
            },
            "oecd_nea_vattenfall_length_branch_1220_500": {
                "geometry": "oecd_nea_vattenfall_70_50_ratio_baseline",
                "main_half_length": 1220.0,
                "branch_length": 500.0,
                "source_size": 10.5,
                "target_size": 5.25,
                "routes": (
                    "force_parametrizable_patches",
                    "classifier_default",
                    "make_simply_connected_topology",
                ),
            },
            "oecd_nea_vattenfall_length_branch_1220_693": {
                "geometry": "oecd_nea_vattenfall_70_50_ratio_baseline",
                "main_half_length": 1220.0,
                "branch_length": 693.0,
                "source_size": 10.5,
                "target_size": 5.25,
                "routes": (
                    "force_parametrizable_patches",
                    "classifier_default",
                    "make_simply_connected_topology",
                ),
            },
            "oecd_nea_vattenfall_length_branch_1220_1000": {
                "geometry": "oecd_nea_vattenfall_70_50_ratio_baseline",
                "main_half_length": 1220.0,
                "branch_length": 1000.0,
                "source_size": 10.5,
                "target_size": 5.25,
                "routes": (
                    "force_parametrizable_patches",
                    "classifier_default",
                    "make_simply_connected_topology",
                ),
            },
            "oecd_nea_vattenfall_length_branch_1220_1386": {
                "geometry": "oecd_nea_vattenfall_70_50_ratio_baseline",
                "main_half_length": 1220.0,
                "branch_length": 1386.0,
                "source_size": 10.5,
                "target_size": 5.25,
                "routes": (
                    "force_parametrizable_patches",
                    "classifier_default",
                    "make_simply_connected_topology",
                ),
            },
            "oecd_nea_vattenfall_length_branch_1220_2000": {
                "geometry": "oecd_nea_vattenfall_70_50_ratio_baseline",
                "main_half_length": 1220.0,
                "branch_length": 2000.0,
                "source_size": 10.5,
                "target_size": 5.25,
                "routes": (
                    "force_parametrizable_patches",
                    "classifier_default",
                    "make_simply_connected_topology",
                ),
            },
            "oecd_nea_vattenfall_length_engineering_1220_693": {
                "geometry": "oecd_nea_vattenfall_70_50_ratio_baseline",
                "main_half_length": 1220.0,
                "branch_length": 693.0,
                "source_size": 10.5,
                "target_size": 5.25,
                "routes": (
                    "force_parametrizable_patches",
                    "classifier_default",
                    "make_simply_connected_topology",
                ),
            },
        }
        if case_id not in experiments:
            raise ValueError(f"Unknown Circular T-junction experiment: {case_id}")
        settings = experiments[case_id]
        target_size = settings["target_size"]
        source_size = settings["source_size"]
        if not math.isfinite(target_size) or target_size <= 0.0:
            raise ValueError("Circular T-junction target mesh size must be finite and positive.")
        if not math.isfinite(source_size) or source_size <= 0.0:
            raise ValueError("Circular T-junction source STL edge length must be finite and positive.")
        series_root = (
            "oecd_nea_vattenfall_circular_tee_wall"
            if case_id.startswith("oecd_nea_vattenfall_")
            else "circular_tee_intersection_wall"
        )
        output = Path(self.output_dir.text()).expanduser() / series_root / case_id
        script = (
            self.repository_root / "grid" / "stl_to_gmsh" / "3d"
            / "pipe_tee" / "circular_duct" / "parametrization"
            / "compare_cylinder_intersection.py"
        )
        args = [
            str(script), "--output-directory", str(output),
            "--geometry-variant", settings["geometry"],
            "--source-edge-lengths", str(source_size),
            "--target-mesh-size", str(target_size),
        ]
        if "main_half_length" in settings:
            args += ["--main-half-length", str(settings["main_half_length"])]
        if "branch_length" in settings:
            args += ["--branch-length", str(settings["branch_length"])]
        args += ["--routes", *settings["routes"]]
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
            current_series_ids = {
                "circular_tee_current_baseline",
                "circular_tee_classifier_default",
                "circular_tee_simply_connected",
                "circular_tee_compare_all",
                "circular_tee_radius_10_9",
                "circular_tee_radius_10_9_9",
                "circular_tee_radius_10_10",
                "circular_tee_density_coarse",
                "circular_tee_density_baseline",
                "circular_tee_density_fine",
                "oecd_nea_vattenfall_wall_coarse",
                "oecd_nea_vattenfall_wall_baseline",
                "oecd_nea_vattenfall_wall_fine",
                "oecd_nea_vattenfall_wall_ratio_baseline_force",
                "oecd_nea_vattenfall_wall_ratio_baseline_classifier",
                "oecd_nea_vattenfall_wall_ratio_baseline_simply_connected",
                "oecd_nea_vattenfall_wall_ratio_baseline_compare_all",
            }
            if "circular_tee_compare_all" in selected:
                selected = [
                    case_id for case_id in selected
                    if case_id not in current_series_ids
                    or case_id == "circular_tee_compare_all"
                ]
            tasks: list[tuple[str, list[str]]] = []
            if self.input_stl.text().strip():
                tasks.append(("custom_stl", self._arguments()))
            elif selected:
                for case_id in selected:
                    if (
                        (case_id.startswith("circular_tee_") and case_id != "circular_tee_intersection_wall")
                        or case_id.startswith("oecd_nea_vattenfall_wall_")
                    or case_id.startswith("oecd_nea_vattenfall_length_")
                    ):
                        args = self._comparison_arguments(case_id)
                    else:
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
        if self._current_task in {
            "circular_tee_compare_all",
            "oecd_nea_vattenfall_wall_ratio_baseline_compare_all",
        } and exit_code == 0:
            result = "BASELINE PASS (candidate outcomes are listed above and in comparison.summary.md)"
        else:
            result = "PASS" if exit_code == 0 else f"FAILED (exit {exit_code})"
        self.output.appendPlainText(f"{self._current_task}: {result}")
        self._start_next_task()
