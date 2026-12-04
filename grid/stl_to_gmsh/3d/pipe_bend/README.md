# Pipe-bend geometry family

This directory is the shared geometry family for circular-section pipe bends.
The family name is written once as `pipe_bend`; concrete shapes are variants
such as `90_degree` and `s_bend`. Do not add a repeated `pipe_bend/pipe_bend`
level or use implementation language as the first classification.

## Canonical case and workspace layout

The canonical hierarchy is:

```text
pipe_bend/
├── 90_degree/
│   ├── generic_circular_cut/
│   ├── manual_stl/
│   ├── occ_native/
│   └── occ_to_stl/
└── s_bend/
    ├── generic_circular_cut/
    ├── manual_stl/
    ├── occ_native/
    └── occ_to_stl/
```

Each generation route has the same volume-meshing and implementation levels:

```text
<variant>/<generation_method>/automatic_tetrahedra/
├── cpp/
└── python/
```

The matching user-data workspace adds the operating mode before the
implementation directory:

```text
.oneflow/mesh-validation/pipe_bend/<variant>/<generation_method>/
    automatic_tetrahedra/<operating_mode>/<implementation>/
```

The four generation methods have distinct meanings:

- `generic_circular_cut`: generate an independent closed source surface and
  use the geometry-independent plane-cut algorithm to create fresh ports.
- `manual_stl`: construct the triangulated surface directly from parameters,
  without an OCC intermediate.
- `occ_native`: construct and mesh the OCC solid directly, without an STL
  intermediate.
- `occ_to_stl`: construct the OCC solid, export its triangulated boundary,
  then use the shared STL volume-meshing pipeline.

## Current executable coverage

| Geometry variant | Generic Circular Cut | Manual STL | OCC Native | OCC → STL |
|---|---|---|---|---|
| `90_degree` | C++ and Python | C++ and Python | Python (Gmsh OCC) | Python (Gmsh OCC) |
| `s_bend` | Python | C++ and Python | Python | Python |

This is an implementation-status table, not a target limitation. C++ options
are added only after the corresponding production path is executable and
tested; no placeholder C++ entry is exposed in the GUI. The older
`generated_stl` profiles remain compatibility entries while route-specific
Cases are migrated.

## Implementation rules

- `cpp` and `python` are implementations of the same route, not different
  geometry methods.
- Both implementations must consume the same declared parameter contract and
  produce equivalent geometry, boundary identities, and provenance evidence.
- Geometry-independent algorithms belong in the shared OneFLOW geometry
  libraries under `codes/geometry`; shape-specific constructors provide
  parameters and station definitions.
- C++ geometry is built once through the CMake target `OneFLOWGeometry`.
  Python runners locate and invoke the prebuilt executable; they must never
  compile geometry sources at run time.
- All routes use the shared Gmsh volume mesher and the same required Physical
  Groups: `wall`, `inflow`, `outflow`, and `fluid_domain`.
- A route or language implementation is selectable only when its executable
  implementation exists. Planned combinations must not be represented by
  placeholder scripts or reported as passing.

The 90-degree OCC routes currently expose the Python/Gmsh OpenCASCADE
implementation only. A C++ implementation is not advertised until a native
Gmsh OCC production path exists; the shared C++ STL constructor is not
mislabelled as an OCC route.

Legacy source paths and historical result directories are retained during
migration. New registrations and workspaces should follow this contract;
existing evidence is not moved or deleted as part of a path refactor.
