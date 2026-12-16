# Geometry module layout

The Geometry source tree is organized by responsibility. The application still exposes one
shared `OneFLOW_Geometry` library and one `OneFLOW_Geometry_CLI`; these directories are
not separate executables or independently versioned libraries.

```text
codes/geometry/
├── core/
│   ├── include/
│   └── src/
├── constructors/
│   ├── include/
│   └── src/
├── stl/
│   ├── include/
│   └── src/
└── gmsh/
    ├── include/
    └── src/
```

## Responsibilities

- **core** — OneFLOW's general grid, mesh, topology, boundary, and grid-workflow
  implementation. The existing `GridConversion` entry point remains here for now because
  it is still the application's cross-format integration point; it currently coordinates
  STL, Gmsh, SU2, Plot3D, and CGNS code. It is therefore not yet a dependency-free kernel.
- **constructors** — reusable analytic geometry builders for pipes, bends, tees, ducts,
  and diffusers. Current surface-producing builders use the shared STL surface-sweep
  contract.
- **stl** — STL input/output, inspection, topology, surface cutting and sweeping,
  vertex welding, region manifests, and T-junction surface export.
- **gmsh** — native MSH parsing and the native Gmsh volume-mesh generation/validation
  pipeline. These adapters must not use transient Gmsh entity numbers as persistent
  region identity.

An `occ/` directory is intentionally not created yet. It will be introduced when a
real, independently implemented OpenCASCADE backend has source files and a clear public
interface; an empty directory would only imply a capability that does not exist.

## Build ownership

- Recursive module source discovery continues to find Geometry implementation files under
  `codes/`; moving a file does not require adding it to a second hand-maintained source list.
- The shared `OneFLOW_Geometry` target explicitly owns the reusable STL/Gmsh kernel and
  analytic constructors. Those constructor translation units are excluded from
  `OneFLOW_RuntimeObjects` to prevent compiling the same implementation twice.
- Geometry unit tests retain their existing focused source set, with paths and include
  roots updated to the module layout. This is not a second production library.
- The module folders describe ownership; they do not change public C++ include names or
  OneFLOW runtime behavior.
