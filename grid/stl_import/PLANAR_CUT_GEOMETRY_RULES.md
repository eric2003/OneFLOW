# Generic STL Plane-Cutting Geometry Rules

## Status and scope

This document defines the geometry contract for blind-input STL plane cutting,
including the OECD/NEA–Vattenfall T-junction route. It is a design and
validation contract; numerical thresholds must be calibrated against
representative STL cases before they become universal defaults.

The cutter receives triangle coordinates and explicit cutting planes. It must
not infer CAD geometry, extend the source geometry, or silently move a
requested cutting plane.

## 1. Keep plane placement separate from tolerance

A cutting plane is a geometric request, not a tolerance-based suggestion.

- A case may place a plane on an existing terminal face or deliberately
  inside the source geometry. The case must state the intended offset explicitly;
  benchmark/demo cases may use an inset to make the generated section visible.
- The case owns the plane point, normal, retained side, and semantic region.
- The cutter uses the supplied plane as-is. It must not extend the source,
  shift the plane to an interval midpoint, or snap it to a nearby ring. Any
  intentional inset is computed by the case before invoking the generic cutter.
- Tolerance controls numerical classification around that plane; it does not
  define or change the intended cut location.
- If the requested plane is outside the source or creates an invalid/empty
  section, report the geometric failure. Do not repair it by moving the plane.

## 2. Derive tolerance from the input mesh

Do not use an arbitrary universal absolute tolerance such as 1e-7 or
1e-8 model units.

Before cutting, inspect the source mesh and derive a scale description from:

1. the bounding-box diagonal and coordinate magnitude;
2. the distribution of unique source-edge lengths, including robust lower,
   central, and upper quantiles;
3. the local edge lengths and triangle altitudes near each cutting plane;
4. the precision of the source representation (for example, float32
   coordinates in binary STL).

The effective classification tolerance must account for coordinate
representation error and floating-point arithmetic, while remaining safely
smaller than the geometric features that must be preserved. It must be
validated against both global and local scales. A single global scale alone
is insufficient for meshes with strongly nonuniform resolution.

The implementation must expose the derived tolerance and its contributing
scale measurements in the cut report. An explicit user override may be
provided, but it must pass the same admissibility checks and be reported.

If no tolerance can simultaneously accommodate representation noise and
preserve the smallest protected feature near the cut, fail with a diagnostic
rather than silently selecting an unsafe value.

## 3. Distinguish natural short edges from cut-induced degeneracy

A short edge is not automatically invalid.

Classify short edges using their provenance and local topology:

- Pre-existing source edge: preserve it when it is part of a valid source
  feature and is not a degenerate or duplicate facet.
- Cut-created edge: assess it against the local edge scale, triangle
  area/altitude, and the tolerance band. Remove or reject only when the
  resulting triangle is numerically degenerate or topologically invalid.
- Coincident source vertex/edge: reuse the original coordinate and
  connectivity where possible; do not create a second nearly coincident
  vertex.
- Near-coincident but distinct features: do not weld them merely because
  their separation is below a global average edge length. Preserve them or
  report that the requested tolerance cannot distinguish them safely.

The report should distinguish source degeneracies from degeneracies introduced
by clipping. Counts must not combine these two causes.

## 4. Enforce both minimum and maximum edge constraints

A valid cut must not be judged only by its shortest edge.

- The minimum-edge check detects collapsed or numerically unstable features.
  It must consider edge length together with triangle area and altitude.
- The maximum-edge check detects excessively large triangles relative to the
  local target resolution and the neighboring surface mesh.
- Edge-length checks must be performed on the resulting surface, with
  separate statistics for unchanged source edges and newly created cut edges.
- A maximum-edge violation is a mesh-quality issue; it must not be hidden by
  increasing the geometric classification tolerance.
- The cutter must not indiscriminately split every naturally short source
  edge. Refinement, if required, belongs to an explicit remeshing stage with
  its own target size and quality contract.

The acceptable minimum and maximum ratios are case/algorithm parameters to be
calibrated from known-good meshes. They must not be replaced by unexplained
absolute constants.

## 5. Topological and geometric acceptance

After clipping and cap generation, validate at least:

- finite coordinates and nonzero triangle areas;
- no newly introduced duplicate or degenerate facets;
- edge incidence and consistent orientation;
- expected boundary-loop count and loop connectivity per plane;
- closedness when a closed volume-mesh input is requested;
- cap orientation and cap-to-side boundary agreement;
- preservation of source geometry away from the cut neighborhood;
- per-plane cut statistics, including source/cut-created short edges and
  minimum/maximum edge lengths.

A plane coincident with a complete valid source cap may reuse that cap. It
must not append a duplicate cap. Partial, branched, multiply connected, or
wrongly oriented coplanar patches must be rejected rather than silently
relabelled.

## 6. Failure policy

Fail with a specific diagnostic when:

- the tolerance required by source-coordinate precision would erase a
  protected local feature;
- the cut produces collapsed triangles or invalid boundary loops;
- the result violates the configured minimum/maximum edge criteria;
- a requested cap cannot be generated as a supported simple loop;
- the resulting surface does not satisfy the requested open/closed contract.

Do not compensate for these failures by extending the geometry, moving the
cutting plane, or globally loosening the tolerance.

## 7. Required report fields

The cut report should eventually record:

- source bounding-box diagonal and coordinate magnitude;
- unique source-edge length statistics and local near-plane statistics;
- source coordinate precision/format;
- derived and effective tolerance, including derivation components;
- minimum/maximum edge lengths before and after cutting;
- source short-edge count and cut-created short-edge count;
- degenerate/removed facet counts split by source and clipping provenance;
- per-plane loop, cap, and closure diagnostics.

## 8. Implementation sequence

1. Keep case-owned plane placement explicit and preserve the cutter no-extension/no-auto-shift behavior.
2. Add source-mesh scale and edge-distribution diagnostics.
3. Implement tolerance derivation and admissibility checks without changing
   clipping topology.
4. Add regression cases for uniformly scaled copies, nonuniform edge
   distributions, float32 STL quantization, natural short edges, and cuts
   through existing vertices/edges.
5. Add post-cut minimum/maximum edge and topology validation.
6. Only after those tests pass, remove case-specific absolute tolerance
   constants and update the case contract.

This staged sequence prevents a tolerance redesign from being confused with
plane-placement or topology changes.

## 9. Surface remeshing after cutting

A valid closed cap is not automatically a suitable surface mesh for volume
meshing. Ear-clipped caps and voxelized oblique ports can have triangles
concentrated around a small set of boundary vertices. The volume mesher must
rebuild these patches using the requested target size rather than propagating
irregular source vertices into the new surface mesh.

- `preserve` retains discrete patch topology and does not promise uniform remeshing.
- `reparametrize_uniform` reconstructs individual named patches as geometric
  surfaces, disables point- and boundary-size propagation, and remeshes from
  the requested target size. It supports oblique planar ports while preserving
  named region identities.
- `classify_reparametrize` rebuilds a whole shell and recovers cap groups by
  axis-aligned bounding-box selectors. Use it only for axis-aligned cap planes.

Crawford Y-Junction Manual STL and Generic Planar Cut use
`reparametrize_uniform` and Gmsh 3-D algorithm 10. Runtime acceptance must
inspect cap-face element distribution as well as closedness, Physical Groups,
and tetrahedron presence.
