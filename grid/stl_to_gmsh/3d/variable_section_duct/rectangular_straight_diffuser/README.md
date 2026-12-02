# Rectangular straight diffuser mesh-generation cases

Two configurations share one geometry implementation:

- Generic Rectangular Straight Diffuser: simple symmetric dimensions for readable parameter changes and mesh-pipeline development. It is not an experimental benchmark.
- Cherry et al. (2008), Diffuser 1: a literature-derived initial geometry configuration. Reported inlet/outlet dimensions and length are recorded with provenance. The linear wall interpolation is provisional until wall orientation and the exact experimental insert are checked against the paper.

## Reuse boundary

The common geometry adapter is geometry/python/rectangular_diffuser.py. It reads station-based configuration and generates a closed named-region STL shell (wall, inflow, outflow), checksum-bound manifests, and an inspectable Gmsh GEO loft from the same sampled sections.

Each station describes x, y_min, y_max, z_min, and z_max. The four boundaries can move independently, so symmetric expansion is a configuration choice rather than a hard-coded assumption. divisions_to_next controls axial sampling for the following segment. The first implementation uses piecewise-linear wall interpolation. The Cherry configuration is a mesh-development geometry candidate, not a validated reproduction of the experimental insert: the precise wall orientation, corner treatment, and any non-linear/rounded transitions must be checked against the paper before benchmark claims or experimental comparisons.

The implementation reuses grid/stl_to_gmsh/swept_surface.py for indexed polygon sweeping, shell closure, region labels, and topology inspection. It does not introduce another rectangular-surface triangulator.

## Scope

This commit establishes the common geometry kernel and both configurations. Four independent routes (OCC Native, OCC to STL, Manual STL, Generic Planar Cut), Mesh-to-CFD registration, and two-step CFD Smoke are the next integration milestone. CFD Smoke will verify workflow connectivity only, not physical accuracy.

## Generate a surface independently

From the repository root:

    python grid/stl_to_gmsh/3d/variable_section_duct/rectangular_straight_diffuser/geometry/python/rectangular_diffuser.py --config grid/stl_to_gmsh/3d/variable_section_duct/rectangular_straight_diffuser/geometry/configs/generic.json --output "$env:USERPROFILE/.oneflow/mesh-generation/rectangular_straight_diffuser/generic/rectangular_straight_diffuser.stl"

Replace generic.json with cherry_2008_diffuser_1.json for the literature-derived configuration. Generated outputs must remain outside the source tree.
