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
- **Manual STL**: the Python reference may construct an independent analytic surface. Native C++ route policy is case-specific: Square retains its named analytic triangle construction, while Circular and OECD/NEA–Vattenfall explicitly reuse their native OCC → STL source route as a Manual STL alias. The alias must be reported as such; it is not evidence of an independent manual geometry implementation.
- **Generic Planar Cut**: generate a source shell, then cut the requested terminal planes with the shared geometry-agnostic multi-plane cutter and remesh the resulting closed surface. Plane count and plane definitions are request data; two-, three-, and multi-plane cases use the same cutting implementation. No fixed terminal-extension method is required. The circular comparison route uses its canonical millimetre geometry; the OECD/NEA–Vattenfall route uses the benchmark's 140/100 mm bores and 1.220/1.220/0.693 m terminal locations.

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

The active stage is to keep all three T-junction geometry families on one
native C++ surface-export contract before broadening the work to unrelated
geometries. The common C++ writer owns operating-mode role mapping, closed
STL serialization, aggregate wall/inflow/outflow regions, named port
subregions, checksums, and `region_manifest.json`.

The provider adapters are intentionally different only at the geometry/data
boundary:

- **Square Manual STL** constructs its named analytic triangle patches,
  performs Square-specific shell checks, and builds Request v1 directly.
- **Square OCC → STL** reads and validates the source MSH, then uses
  `ExportTjunctionSurfaceMesh()`. That function adapts Physical Surface groups
  into Request v1 and delegates to `ExportTjunctionSurfaceRequest()`.
- **OECD/NEA–Vattenfall native C++** performs its benchmark-specific OCC/MSH
  and analytic validation, constructs Request v1, and calls the same native
  request processor.
- **Circular native C++ OCC → STL** uses the MSH adapter, which normalizes
  mode-specific Physical Surface names to the stable port identities before
  invoking the common request processor.
- **Circular and OECD/NEA–Vattenfall native C++ Manual STL** are explicit
  OCC → STL aliases at this stage. They must not be described as independent
  analytic Manual STL implementations.
- **Generic Planar Cut** first obtains its source surface through the shared
  T-junction exporter, then uses the separate
  `oneflow.generic-multi-plane-cut-request` contract. The common cutter
  accepts a parameterized plane set; the geometry must not fork into separate
  two-plane and three-plane algorithms.

The Python implementations remain independent reference routes. OCC Native
routes mesh the volume directly and do not need the STL surface exporter.
The exporter integration therefore does not collapse distinct geometry
construction algorithms or force every route through STL.

The Windows CI suite includes a native C++ Square four-route Gmsh test, and
the native C++ exporter has focused request, MSH-adapter, operating-mode,
and artifact tests. These tests establish code-level and route-level evidence
only. The remaining acceptance record must separately verify the generated
STL and checksum-bound manifest, MSH Physical Groups, CGNS handoff, OneFLOW
mesh ingestion, and bounded CFD smoke result. Do not infer downstream
acceptance from a successful exporter test or compile.

The current priority remains completion of the Square route evidence and
downstream handoff, followed by checking the corresponding Circular and
OECD/NEA–Vattenfall route evidence. Keep geometry parameters, source
generation, and case-specific validation at their provider boundaries. Do
not broaden this refactor to unrelated geometry families until the three
T-junction families have consistent evidence.

Acceptance is evidence-based: a successful compile/unit test is necessary
but not sufficient. A CFD smoke run checks execution and data handoff; it is
not proof of physical accuracy.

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
