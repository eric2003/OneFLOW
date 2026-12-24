# 3-D STL-to-Gmsh Four-Layer Workflow Architecture

Date: 2026-12-25  
Branch: `hexin`  
Status: Architecture baseline; implementation proceeds in verified vertical slices.

## Decision

Organize the 3-D STL-to-Gmsh generation workflow into four collaborating layers:

1. **Case Configuration** — case-owned data only.
2. **Geometry Family Provider** — geometry-family construction and geometry semantics.
3. **Route Strategy** — the selected path from geometry to a meshing surface or native volume.
4. **Shared Mesh Workflow** — common execution lifecycle, mesh generation, validation, evidence, and reporting.

Do not create one universal `run_case.py`, one giant runner class, or a parallel configuration catalog. Each case keeps its own identity and geometry contract. Reuse belongs at the lowest layer where behavior is genuinely common.

## Layer contracts

### 1. Case Configuration

A case configuration describes data, not execution:

- Geometry dimensions and parameters, including units.
- Source-surface and volume-mesh sizing controls.
- Named boundary regions and optional subregions.
- Route-specific cut planes and keep-side semantics.
- Geometry/mesh validation tolerances and expected invariants.
- Output artifact names and report schema identifiers.

Circular Tee and OECD/NEA–Vattenfall Tee are both pipe tees, but their dimensions, port locations, operating modes, cut offsets, and validation contracts remain separate case data.

Configuration must be versioned and validated at its boundary. Do not duplicate `grid/case_catalog.json`: that file remains the case/GUI/execution registration catalog. Reuse existing case configuration files (for example, the rectangular straight diffuser's JSON configurations) where they already express the required data.

### 2. Geometry Family Provider

A provider owns geometry-family knowledge and exposes the geometry operations required by route strategies:

- `PipeBendProvider`
- `PipeTeeProvider`
- `StraightDuctProvider`
- `VariableSectionDuctProvider`

Provider responsibilities may include constructing OCC geometry descriptions, generating a Manual STL, deriving family-specific terminal planes, and producing geometry metadata/manifests. A provider must not own generic workspace lifecycle, generic Gmsh process execution, generic MSH parsing, or generic event/report plumbing.

A provider may expose family-specific validation hooks where geometry semantics require them. Such hooks must not be forced into a generic algorithm merely to make providers look uniform.

### 3. Route Strategy

A route strategy describes how geometry enters the mesh workflow:

- `manual_stl`
- `occ_native`
- `occ_to_stl`
- `generic_planar_cut`

The strategy selects and sequences geometry-provider operations and surface transformations. It does not redefine shared volume meshing, MSH validation, workspace management, or event lifecycle.

Not every catalog case is required to expose every route or every implementation language. The Catalog and actual route registrations remain authoritative; do not manufacture empty routes for symmetry.

Generic Planar Cut remains a blind-input surface operation: it consumes the source STL and explicit cut request, not hidden analytic geometry metadata. The case/provider may prepare the source and plane data, but the cutter's contract stays geometry-independent.

### 4. Shared Mesh Workflow

This layer owns behavior common across route and geometry families:

- Workspace creation, stale-output handling, and input/output path management.
- Gmsh command construction/execution, timeout, and failure diagnostics.
- Shared STL handoff and generic surface checks where contracts match.
- Volume mesh generation through the established shared Python or native C++ pipeline.
- MSH 4.1 validation, required Physical Groups, and element checks.
- Implementation stage START/END evidence, including failed/interrupted stages.
- Common route-report lifecycle and normalized failure handling.

The workflow must use the existing shared capabilities before introducing new ones. Relevant existing interfaces include:

- `grid.stl_to_gmsh.generate_volume_mesh`
- `grid.stl_to_gmsh.converter.inspect_msh4`
- `grid.stl_to_gmsh.mesh_validation.validate_msh4_mesh`
- `grid.stl_to_gmsh.native_cpp_stl_volume_mesh`
- `tools.verification.implementation_events`
- The shared native C++ STL/volume-mesh and MSH validation pipelines documented in `3d-stl-to-gmsh-shared-core-adoption.md`.

MSH 4.1 is the default contract. MSH 2.2 remains compatibility-only; this architecture work must not reintroduce independent MSH readers or make the Gmsh CLI a mandatory dependency for ordinary MSH reading.

## Dependency direction

The intended dependency direction is:

```text
Case Configuration
       |
       v
Geometry Family Provider <---- Route Strategy
       |                            |
       +-------------+--------------+
                     v
             Shared Mesh Workflow
                     |
          Gmsh / MSH 4.1 / Events
```

The diagram describes responsibility, not a requirement that every layer be a class. Prefer small typed data contracts and composable functions/protocols. Avoid a framework with lifecycle hooks that merely wraps existing functions without reducing duplication.

The Shared Mesh Workflow must not import individual case modules. Geometry providers and route strategies may depend on shared workflow contracts; shared workflow code must not depend on a specific tee, bend, duct, or diffuser.

## Case-specific semantics that must remain explicit

The following are not generic workflow behavior and must not be erased during consolidation:

- Circular Tee's remeshed wall, reconstructed port caps, boundary-loop matching, and shell orientation checks.
- OECD/NEA–Vattenfall Tee's benchmark dimensions, port-plane definitions, optional cut inset, and analytic geometry containment checks.
- Pipe Bend and S-Bend centerline/sweep definitions and their distinct geometric constraints.
- Rectangular and hexagonal duct cross-section definitions and their patch/region semantics.
- C-bend and straight diffuser section laws, station sampling, and family-specific terminal-plane definitions.
- Any route alias explicitly recorded by the Catalog or case contract (for example, a benchmark Manual STL route that intentionally reuses another source route).

A shared workflow may call a case-specific validation hook, but it must not contain case-name branches or geometry dimensions.

## Current repository baseline and audit observations

The baseline is `hexin` at commit `e9abc647de59871c41187c712ae750420dc6e372`.

A static Catalog/tree inventory of the ten requested geometry cases found 42 route/baseline Catalog entries:

| Geometry family / case | Catalog entries |
|---|---:|
| Pipe Bend / 90 Degree | 5 |
| Pipe Bend / S-Bend | 5 |
| Pipe Tee / Circular Duct | 4 |
| Pipe Tee / Square Duct | 4 |
| Pipe Tee / OECD–NEA Vattenfall | 4 |
| Straight Duct / Rectangular | 4 |
| Straight Duct / Hexagonal | 4 |
| Variable Section / Rectangular C-Bend Diffuser | 4 |
| Variable Section / Rectangular Straight Diffuser | 4 |
| Variable Section / Straight Circular Diffuser | 4 |
| **Total** | **42** |

This count is a Catalog inventory, not a claim that every row has four routes or identical Python/Hybrid/CPP implementations.

The initial source inspection confirms that the four layers are partly present but distributed inconsistently:

- Circular Tee has a shared route dispatcher, but its 796-line route module also contains substantial tee-specific remeshing and port-cap reconstruction. Those geometry operations must stay with the tee provider; only truly common lifecycle code is a candidate for extraction.
- OECD Generic Planar Cut is a separate case-specific workflow with benchmark-owned planes, cut insets, and containment validation. It must not be collapsed into the Circular Tee implementation by sharing a case-specific runner.
- 90-degree Pipe Bend and S-Bend have separate large route runners (358 and 723 lines in the inspected baseline). Their sweep/centerline and cut semantics differ; common process, event, mesh, and report behavior is the extraction candidate.
- Rectangular and hexagonal straight-duct runners are similarly structured but retain distinct geometry and patch logic. They are a strong early candidate for a shared straight-duct workflow with separate providers.
- The C-bend diffuser already has a four-route shared dispatcher. Its route flow is a useful reference, but its family-specific cut planes and geometry contract must remain provider-owned.
- Rectangular Straight Diffuser already uses JSON geometry configurations and has separate route modules. The OCC, OCC-to-STL, Manual STL, and Generic Planar Cut paths repeat workspace, group validation, and report lifecycle patterns.
- Straight Circular Diffuser has its own geometry/provider modules and route implementations; it must not be treated as interchangeable with the rectangular diffuser.

These are source-inspection findings only. They do not assert runtime success or CPP completion.

## Implementation sequence

### Phase 0 — Baseline and inventory

- Work only on `hexin`.
- Re-read the Catalog and the current implementation-audit rules before changing route registrations.
- Trace each concrete route through its launcher to the actual Python/C++ CORE calls.
- Keep route existence, target implementation, and observed stage language separate.
- Record current MSH 4.1 and event contracts as acceptance constraints.

### Phase 1 — Shared Mesh Workflow

Extract common lifecycle primitives from the most structurally similar route families first. The first vertical slice should use Rectangular and Hexagonal Straight Duct, while preserving each provider's cross-section, source generation, patch mapping, and cut-plane behavior.

The shared API should be small and explicit: workspace/artifact paths, Gmsh invocation, stage event context, common MSH 4.1 checks, and route-report writing. Do not introduce a generic class hierarchy unless it materially simplifies call sites.

### Phase 2 — Geometry Family Providers

Normalize the provider boundary family by family. Providers return typed geometry artifacts and manifests; they do not manage the entire route lifecycle. Keep independent geometry constructors and case-specific parameters intact.

### Phase 3 — Route Strategies

Consolidate repeated route sequencing around the four route strategies. Route strategy code should orchestrate provider outputs and shared workflow operations, not duplicate the shared workflow itself.

### Phase 4 — Migrate remaining families

Apply the same contracts to variable-section diffusers, pipe bends, and pipe tees. Preserve exceptional geometry behavior through explicit provider/validation hooks, not case-name branches in shared code.

### Phase 5 — Verification and migration ledger

For every changed route:

- Run focused Python unit tests and static architecture/audit tests.
- Run the Python Reference route where applicable.
- Run Hybrid/CPP routes only where their Catalog registrations and built executables support them.
- Verify event START/END pairs and actual CORE language by stage.
- Verify MSH 4.1, Physical Groups, non-empty regions, element types, and route-specific invariants.
- Compare semantic geometry/mesh outputs; do not require byte-identical STL/MSH output.
- Update the Catalog, tests, and C++ migration ledger together when registrations or implementation ownership change.

Do not weaken audits with broad allowlists, fixed event counts, or case-specific path lists. Derive expectations from the Catalog and actual route structure.

## Acceptance boundary

A refactor is accepted only when it reduces duplicated shared behavior, preserves case-owned geometry semantics, keeps Python Reference independent, and passes the relevant route and architecture tests. A shorter launcher or a shared filename alone is not evidence of architectural reuse.
