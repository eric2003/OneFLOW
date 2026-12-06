# Pipe Tee Mesh Benchmarks

The pipe-tee suite separates geometry family, geometry-generation route, and
validation scope. It contains **ten independent mesh-generation Cases**:
three geometry families; circular duct has four routes and the other two families have three each.

## Directory structure

```text
grid/stl_to_gmsh/3d/pipe_tee/
├── square_duct/
│   └── automatic_tetrahedra/
│       ├── occ_native/
│       ├── occ_to_stl/
│       └── manual_stl/
├── circular_duct/
│   ├── geometry/
│   │   └── python/
│   └── automatic_tetrahedra/
│       ├── occ_native/
│       ├── occ_to_stl/
│       ├── manual_stl/
│       └── generic_planar_cut/
└── oecd_nea_vattenfall/
    ├── geometry/
    └── automatic_tetrahedra/
        ├── occ_native/
        ├── occ_to_stl/
        └── manual_stl/
```

The geometry-source routes have distinct meanings:

- **OCC Native**: construct the fluid volume with OpenCASCADE and mesh it directly.
- **OCC → STL**: construct the geometry with OCC, export a closed faceted surface, then re-import it through the generic STL mesher.
- **Manual STL**: construct an independent surface without using OCC geometry construction, then use the same generic STL mesher.
- **Generic Planar Cut** (circular comparison only): start from a separate blind-input STL shell extended 0.12 m beyond its terminals, cut the three ports at the exact benchmark end planes with the shared geometry-agnostic multi-plane cutter, then use the same region-aware STL mesher.

## Geometry families

### Square-duct comparison reference

- Main duct: 4.0 m long, 1.0 × 1.0 m cross-section, axis +X.
- Branch: 1.0 × 1.0 m cross-section, 2.0 m extension above the main duct, axis +Z.
- Initial target volume mesh size: **0.75 m**.

All three square-duct routes are the established reference implementations. Their
geometry, meshing settings, and expected behavior must not be changed to work
around circular-duct defects.

### Circular-duct comparison geometry

The circular comparison geometry matches the square case's overall envelope
and port positions while changing only the cross-section shape:

| Parameter | Square reference | Circular comparison |
| --- | ---: | ---: |
| Main duct length | 4.0 m | 4.0 m |
| Main cross-section | 1.0 × 1.0 m | diameter 1.0 m |
| Branch extension above main duct | 2.0 m | 2.0 m |
| Branch cross-section | 1.0 × 1.0 m | diameter 1.0 m |
| Main axis | +X | +X |
| Branch axis | +Z | +Z |
| Initial target volume mesh size | 0.75 m | **0.75 m** |

The main circular cylinder spans x=-2.0 to x=+2.0 m and is centered at y=z=0.
The branch cylinder spans z=0.0 to z=+2.5 m and is centered at x=y=0, so its lower cap is fully internal to the main bore.
Its upper cap therefore matches the square reference's z=+2.5 m endpoint.
The Manual STL surface approximation is controlled independently from the
0.75 m target volume-mesh size; the surface grid must not silently redefine
the requested tetrahedral size.

This geometry is a numerical comparison/debugging case. It is **not** the
OECD/NEA–Vattenfall experimental geometry.

### OECD/NEA–Vattenfall experimental geometry

This is a separate real-geometry family, retaining its own source dimensions
and validation roadmap:

- Main pipe inner diameter: 0.140 m.
- Branch pipe inner diameter: 0.100 m.
- Main inlet and outlet lengths: 1.220 m each.
- Branch inlet length: 0.693 m.

Do not scale, overwrite, or rename this geometry to make it resemble the
same-scale circular comparison case. Experimental validation remains a
separate future task.

## Shared operating modes

All three geometry families use the same port identities and operating modes:

- `main_left_branch_inlets`: main-left and branch are inlets; main-right is outlet.
- `main_inlets`: both main ends are inlets; branch is outlet.
- `branch_inlet`: branch is inlet; both main ends are outlets.

For OCC-native meshes, mode-specific port Physical Groups are retained directly
in MSH. For STL-reimport routes, MSH uses aggregate `wall`, `inflow`, and
`outflow` groups; stable port identities remain in the checksum-bound region
manifest.

## Validation and refinement policy

Each geometry family has independent Case IDs and separate workspaces: three for square duct, four for circular duct and three for OECD/NEA–Vattenfall.
The validation sequence is:

1. Surface closure, connectedness, orientation, and port-plane checks.
2. No degenerate TRI_3 elements.
3. Valid TETRA_4 volume mesh and expected Physical Groups.
4. Gmsh-to-CGNS conversion and OneFLOW mesh ingestion.
5. Bounded two-step CFD smoke test.

The first circular comparison target is the same coarse **0.75 m volume mesh
size** as the square reference. Do not refine the circular mesh to conceal a
surface or topology defect. Once all four circular routes pass at coarse
resolution, medium/fine refinement can be introduced as a separate study.

A two-step CFD smoke test checks execution and data handoff only; it does not
establish mesh-quality acceptance or physical CFD accuracy.
