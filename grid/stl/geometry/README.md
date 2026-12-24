# OneFLOW Geometry Assets

This directory defines the reusable geometry asset registry for the STL-to-Gmsh workflow. It is not a runnable Case catalog. Mesh Layout geometry and topology are maintained separately and are outside this registry.

- `asset.schema.json` defines the metadata contract for one geometry asset.
- `catalog.json` registers the initial analytic/parametric reference assets.

## Asset versus representation

A geometry asset is the identity, design intent and provenance of a geometric object. A representation is one concrete way to express or store it. One asset may have multiple representations, for example:

- analytic equations and parameter values;
- a parametric or procedural source definition;
- exact CAD boundary representation (B-rep), such as STEP or native CAD;
- tessellated surface data, such as STL, OBJ, PLY or 3MF;
- volume meshes, such as Gmsh MSH, CGNS, VTU or solver-specific formats;
- point clouds or implicit fields.

The catalog describes geometry identities and representations used by the STL-to-Gmsh workflow. It must not imply that every format is currently readable, writable, or supported by every OneFLOW workflow. Format capability belongs to the specific importer/exporter or application adapter.

## Provenance and derivation

Every representation should be traceable to its asset definition and, where applicable, to a generator, tutorial/example, source revision and parent representation. Generated artifacts should record their parameters, units, generator version and content checksum in a sidecar manifest or equivalent metadata. Geometry-defining dimensions belong in `definition.parameters`; tessellation and sampling controls belong in the separate `generation.surface_mesh.parameters` object. Changing a surface division count must not create a new geometry identity. A derived mesh must retain a link to the exact geometry representation from which it was created.

Historical fixtures with unknown original authorship or generator must remain marked as unknown; a newer reproducible generator must not be retroactively claimed as their source.

## Case references

`grid/stl/geometry/catalog.json` is the registry of reusable geometry identities used by `grid/stl_to_gmsh/`. `grid/case_catalog.json` remains the registry of runnable Cases and STL-to-Gmsh Cases reference these identities through `geometry_asset_ids`. The reference is an array so a Case can legitimately depend on more than one asset; each current STL-to-Gmsh geometry Case has one reference. Mesh Layout Cases do not reference this registry.

The current registry contains 19 assets: 15 three-dimensional definitions and 4 two-dimensional definitions. All 82 catalog Cases under `grid/stl_to_gmsh/2d/` and `grid/stl_to_gmsh/3d/` reference these identities. A mesh-topology variant, implementation language, OCC route, STL export, planar cut, or volume mesh does not create a new geometry asset by itself. These counts describe current STL-to-Gmsh catalog coverage; the registries remain authoritative.

Case-level fields retain their distinct responsibilities:

- `geometry_asset_ids` is the canonical link to reusable geometry identity.
- `geometry_source` describes how that Case obtains or constructs its geometry (for example, `manual_stl` or `occ_native`); it is not an asset ID.
- `geometry_variant` is retained as a legacy descriptive label during migration and is not the authoritative identity.
- `geometry_provenance` describes the route-specific source/generation evidence and must not be mistaken for the asset's complete provenance.
- `geometry_stl_filename` describes a route input/output filename, not a distinct geometry asset.

Asset-level provenance supports both the existing singular `provenance.generator` field and `provenance.generators` for multiple known generator implementations. Unknown historical fixture origins remain explicitly unknown.

## Boundaries

- `grid/case_catalog.json` remains the catalog of runnable development Cases.
- `grid/stl/geometry/catalog.json` is the catalog of reusable geometric assets for the STL-to-Gmsh workflow.
- `grid/stl_to_gmsh/` remains the mesh-generation workflow and its examples; it consumes and produces representations registered in the geometry catalog.
- `grid/mesh-layout/geometry/` owns Mesh Layout domain definitions and parameter sets; `grid/mesh-layout/` Cases own their blocks, interfaces, boundary labels, node counts and spacing distributions. They do not reference `grid/stl/geometry/catalog.json`.
- Runtime artifacts belong in the user's OneFLOW workspace, not in this source-controlled registry.

The repository catalog is read-only reference metadata. User-imported assets are stored separately under ``~/.oneflow/geometry-library/assets/`` (or ``ONEFLOW_HOME``), with content-derived IDs and SHA-256 checksums. The current non-STL importer registers STEP/STP, IGES/IGS, BREP, OBJ, PLY, XYZ, PTS, PCD and OneFLOW ``.implicit.json`` files without parsing them. A successful registration is not proof of geometric validity, preview support, or meshing support. Those capabilities require explicit format adapters and per-format verification.


## Native C++ build targets

The native geometry implementation has one library boundary and one command-line frontend:

| CMake target | Artifact | Responsibility |
| --- | --- | --- |
| `OneFLOW_Geometry` | Static library (`OneFLOW_Geometry.lib` / `libOneFLOW_Geometry.a`) | Reusable geometry algorithms: STL I/O, topology, cutting, sweeping and analytic constructors |
| `OneFLOW_Geometry_CLI` | Executable (`OneFLOW_Geometry_CLI.exe` / `OneFLOW_Geometry_CLI`) | Shared command-line frontend that dispatches geometry-generation and cutting commands |

The CFD application remains `OneFLOW`. Its internal object collection remains
`OneFLOW_RuntimeObjects`; it is a build implementation detail, not another
geometry application.

All geometry cases must reuse the same `OneFLOW_Geometry` library and
`OneFLOW_Geometry_CLI` executable. Adding a geometry case should add or
register an algorithm/command adapter, not create a case-specific executable.
Python runners locate the prebuilt CLI through
`ONEFLOW_GEOMETRY_EXECUTABLE` or the standard CMake output directories.
They must never compile geometry sources during a case run.

Build the shared geometry frontend with:

```powershell
cmake --build build --config Debug --target OneFLOW_Geometry_CLI
```

Build only the reusable algorithm library with:

```powershell
cmake --build build --config Debug --target OneFLOW_Geometry
```

The former target name `OneFLOWGeometry` is retired. CMake target names,
binary names, runner discovery and tests use the same `OneFLOW_Geometry_CLI`
name.


## Geometry parameters versus representation generation

`definition.parameters` contains only values that change the physical shape or domain (for example, radius, length, section dimensions and centreline profile). `generation.surface_mesh.parameters` contains defaults that control how that shape is sampled into a surface representation (for example, circumferential, axial or arc divisions). A change to the latter produces a different representation, not a different Geometry Asset. Mesh size and volume-mesh settings remain in the relevant Case/route contracts.


## Named parameter sets

A parametric Geometry Asset may represent a reusable geometry family with multiple named configurations. `parameter_sets` links each configuration to its versioned source document instead of duplicating the geometry or registering each configuration as a new asset. The configuration remains authoritative for its instance dimensions and provenance; representation-only controls embedded in a legacy configuration must not be interpreted as geometry identity. For example, the straight rectangular diffuser has one generic development profile and one literature-inspired Cherry et al. profile under the same parametric family. The latter is not claimed as an exact experimental reconstruction until its geometry is confirmed against the paper.


## Mesh Layout and format-test boundaries

`grid/mesh-layout/` is deliberately outside this STL geometry registry. Its computational domains, block topology, internal interfaces, boundary labels, node counts and spacing distributions belong to its own layout contract. Similar or identical coordinates do not make a Mesh Layout definition the same kind of asset as an STL-to-Gmsh geometry input. Mesh Layout Cases must not declare `geometry_asset_ids` from this catalog.

A Case is not an STL geometry asset merely because it contains coordinates or a mesh file. In particular, `grid/stl_import/` examples test STL parsing, numeric formatting, vertex welding and surface diagnostics. Their tiny triangle/square fixtures are test inputs for file-format and topology behavior, not reusable physical geometry identities, so they do not receive Geometry Asset IDs.
