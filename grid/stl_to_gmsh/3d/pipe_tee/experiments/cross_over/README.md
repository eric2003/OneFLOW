# Pipe-tee full-route cross-over experiment

**Status: isolated experiment; not a production Case or benchmark result.**

This experiment asks whether the complete Circular OCC-to-STL generation method works on the OECD/NEA geometry, and whether the complete OECD/NEA OCC-to-STL method works on the circular comparison geometry.

## 2 × 2 matrix

| Target geometry (fixed) | Circular method | OECD/NEA method |
| --- | --- | --- |
| `circular_duct` | Existing-method control | Cross-over A |
| `oecd_nea_vattenfall` | Cross-over B | Existing-method control |

The geometry provider is held fixed within each row. The method column selects the OCC surface-mesh conventions, Physical Group naming contract, STL surface exporter, refinement/orientation behavior, region manifest generation, and shared STL-to-volume-mesh handoff as one route. The methods are not mixed step-by-step.

The geometry is never scaled or replaced by the other geometry. Its own benchmark dimensions and port planes remain authoritative. The mesh target is scaled by the target main-pipe diameter (0.35 D) for similar relative resolution. The Circular method retains its surface-size cap (min(volume size, 0.25 m)); the OECD method uses the same surface and volume target size. OCC port-selector tolerance is adapted to the target mesh scale: the Circular method original absolute 1e-7 m slab was too small on the 0.14 m OECD main pipe and selected no port faces. The cross-over adapter therefore uses max(1e-7 m, 1e-3 x target surface mesh size) for that selector. This changes only the experiment OCC face-selection tolerance; it does not change geometry dimensions or the Circular STL refinement/orientation algorithm.

## Isolation guarantees

- The experiment runner and its method adapter live under this `experiments/cross_over/` directory; the optional Workbench dialog and its tests live under `tools/oneflow_gui/`.
- No existing Case runner, benchmark JSON, production Case Catalog, or production converter is modified. The Workbench change is limited to a separate experimental dialog entry.
- `--output-root` is mandatory and must resolve outside the repository. The GUI uses the stable `%USERPROFILE%/.oneflow/mesh-validation/pipe_tee/cross_over` directory directly; it does not add timestamped `run_*` folders.
- Each matrix cell writes to its own `geometry/method/input` and `geometry/method/results` directory.
- The experiment writes checksums and an experiment-specific provenance sidecar.
- Use the stable `mesh-validation/pipe_tee/cross_over/` root. Matrix cells have fixed geometry/method subdirectories; rerunning a selected cell replaces that cell's prior generated artifacts after the GUI asks for confirmation.

## Run

From the repository root:

```bash
python grid/stl_to_gmsh/3d/pipe_tee/experiments/cross_over/run_cross_over.py \
  --gmsh gmsh \
  --output-root "$HOME/.oneflow/mesh-validation/pipe_tee/cross_over"
```

Windows PowerShell:

```powershell
python grid/stl_to_gmsh/3d/pipe_tee/experiments/cross_over/run_cross_over.py `
  --gmsh "C:\path\to\gmsh.exe" `
  --output-root "$env:USERPROFILE\.oneflow\mesh-validation\pipe_tee\cross_over"
```

A single row or method can be run independently with `--geometry` and `--strategy`. The full matrix is the default.

The isolated geometry and method-contract tests are in `grid/tests/python/stl_to_gmsh/test_pipe_tee_cross_over_experiment.py` and run as part of the Python tooling test suite.

## Interpretation and limitations

The harness records process completion, generated MSH summary, converter geometry report, and source/asset hashes. A failed matrix cell is recorded as `PROCESS_FAIL` and does not prevent the remaining cells from running, so the matrix report preserves all available control/cross-over evidence. `PROCESS_PASS` means only that the existing STL converter completed its current checks. It does not prove tetrahedra lie inside the intended fluid domain, that the independent fluid volume is correct, or that mesh quality is acceptable. The generic report marks tetrahedron quality as `NOT_CHECKED`.

This first experiment can identify whether a complete route is sensitive to the target geometry, but `PROCESS_PASS` is not geometry acceptance. Before drawing a final conclusion, inspect all four artifacts consistently for surface closure, port cap areas, boundary coverage, tetrahedron centroid containment, independent domain volume, and tetrahedron quality. Do not use CFD as a substitute for these checks.

The experiment fixes one operating mode (`main_left_branch_inlets`) to avoid adding boundary-role changes as another variable. It is not a physical OECD/NEA benchmark validation.


## Workbench GUI

The OneFLOW Workbench home page provides **Pipe Tee Cross-over Experiment...** as a separate experimental entry. It invokes this harness directly and stores each run below the user data root at `mesh-validation/pipe_tee/cross_over/` (under `%USERPROFILE%\.oneflow` by default, or the configured `ONEFLOW_HOME` root).

The dialog supports the full 2 × 2 matrix or an individual geometry/method selection, displays process status and available tetrahedron counts, and preserves `NOT_REPORTED` / `NOT_CHECKED` states for volume and quality metrics that the current converter does not calculate. It does not add these experimental cells to the production Mesh-to-CFD Case catalog.
