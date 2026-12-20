# Pipe Tee Mesh Benchmarks

The pipe-tee suite separates geometry family, geometry-generation route, and
validation scope. It contains **eleven independent mesh-generation Cases**:
three geometry families; circular duct and OECD/NEA–Vattenfall each have four
routes, while square duct has three.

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
        ├── manual_stl/
        └── generic_planar_cut/
```

The geometry-source routes have distinct meanings:

- **OCC Native**: construct the fluid volume with OpenCASCADE and mesh it directly.
- **OCC → STL**: construct the geometry with OCC, export a closed faceted surface, then re-import it through the region-aware STL mesher.
- **Manual STL**: independently construct the analytic cylinder-wall surface without OCC. For the circular case, Gmsh explicitly creates parametrizable wall patches and remeshes the wall before the original named port caps are reattached.
- **Generic Planar Cut**: start from an OCC-generated source shell extended slightly beyond its terminals, cut the three ports at their exact nominal end planes with the shared geometry-agnostic multi-plane cutter, then use the region-aware STL mesher. The circular comparison route uses its canonical millimetre geometry; the OECD/NEA–Vattenfall route uses the benchmark's 140/100 mm bores and 1.220/1.220/0.693 m terminal locations.

## Geometry families

### Square-duct comparison reference

- Main duct: 4.0 m long, 1.0 × 1.0 m cross-section, axis +X.
- Branch: 1.0 × 1.0 m cross-section, 2.0 m extension above the main duct, axis +Z.
- Initial target volume mesh size: **0.75 m**.

All three square-duct routes are the established reference implementations. Their
geometry, meshing settings, and expected behavior must not be changed to work
around circular-duct defects.

### Circular-duct canonical geometry

The circular case uses the canonical unequal-radius two-cylinder T-junction
shared by OCC Native and OCC → STL. All dimensions are in millimetres:

| Parameter | Canonical circular geometry |
| --- | ---: |
| Main duct radius | 10 mm |
| Main duct length | 60 mm |
| Main duct x range | -30 to +30 mm |
| Branch duct radius | 8 mm |
| Branch axis range | z=0 to z=40 mm |
| Branch exposed length above main cylinder | 30 mm |
| Initial target volume mesh size | **3 mm** |

The branch cylinder starts at the main-cylinder axis and its lower end is
embedded in the main bore. The three terminal ports are main-left, main-right
and branch. This geometry is a numerical comparison/debugging case; it is
not the OECD/NEA–Vattenfall experimental geometry and is not the former
same-scale square-duct comparison geometry.

The Manual STL source wall uses a 1.5 mm maximum edge length. Its dedicated
Gmsh parametrizable-patch wall remesh targets 0.75 mm. The tetrahedral volume
mesh uses the same selected size range as OCC-to-STL (half the selected size
to the selected size), with a 3 mm maximum cap.

### OECD/NEA–Vattenfall experimental geometry

This is a separate real-geometry family, retaining its own source dimensions
and validation roadmap:

- Main pipe inner diameter: 0.140 m.
- Branch pipe inner diameter: 0.100 m.
- Main inlet and outlet lengths: 1.220 m each.
- Branch inlet length: 0.693 m.

Do not scale, overwrite, or rename this geometry to make it resemble the
canonical circular comparison case. Experimental validation remains a
separate future task.

## Current native C++ T-junction refactoring stage

The active migration stage is to converge case-specific T-junction surface
routes on one shared export contract before broadening the work to unrelated
geometries. The Square-duct Manual STL and OCC → STL C++ front ends now both
adapt their route-specific source surfaces to
`oneflow.tjunction-surface-export-request` v1 and use the common
`ExportTjunctionSurfaceRequest()` implementation for region artifacts.
Square retains its own analytic surface construction, MSH ingestion and
geometry-specific validation; the common exporter owns region/port mapping,
STL writing, checksums and the region manifest.

This integration is deliberately scoped: it does not imply that Circular or
OECD/NEA–Vattenfall adapters have already migrated to the same request path.
The next steps are to verify Square's actual generated artifacts and complete
its downstream mesh-to-CFD handoff, then inspect the Circular and OECD
adapters and migrate only their duplicated export-boundary logic. Their
geometry dimensions, source-generation algorithms and case-specific
validation remain separate. The Python implementations remain independent
reference routes.

Acceptance is evidence-based: a successful compile/unit test is necessary
but not sufficient. Each claimed route must also produce the expected closed
surface, named port subregions, checksum-bound manifest, valid MSH 4.1
Physical Groups, CGNS handoff, OneFLOW mesh ingestion and bounded CFD smoke
result. A CFD smoke run is an execution/handoff check, not proof of physical
accuracy.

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

Each geometry family has independent Case IDs and separate workspaces: three
for square duct, four for circular duct and four for OECD/NEA–Vattenfall.

The validation sequence is:

1. Surface closure, connectedness, orientation, and port-plane checks.
2. No degenerate TRI_3 elements.
3. Valid TETRA_4 volume mesh and expected Physical Groups.
4. Gmsh-to-CGNS conversion and OneFLOW mesh ingestion.
5. Bounded two-step CFD smoke test.

The circular comparison target is the canonical 3 mm volume-mesh size from
the OCC benchmark. Do not refine the circular mesh to conceal a surface or
topology defect. Once all four circular routes pass at the reference
resolution, medium/fine refinement can be introduced as a separate study.

A two-step CFD smoke test checks execution and data handoff only; it does not
establish mesh-quality acceptance or physical CFD accuracy.
