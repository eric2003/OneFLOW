# Geometry Architecture Contract

## Purpose

This contract records the architectural boundaries for parameterized duct and pipe geometry. It is deliberately broader than the features implemented in the current iteration, but it does not authorize speculative implementation. The immediate objective is to support current single-segment circular and rectangular ducts without making those shapes permanent limits on the model.

## Core concepts

- **Geometry definition** describes dimensions, units, path, section data, placement, variation, ports, and boundary-region intent. It is independent of the selected construction backend.
- **Path** describes the spatial trajectory of a geometry segment. A path is not itself a complete swept frame; frame orientation and transport are separate concerns.
- **Section geometry** describes the actual boundary shape. Circular and rectangular sections are current contract-level types. The lower-level sweep kernel accepts a simple ordered polygon, including concave polygons. The polygon representation is the extension seam for hexagons and other polygonal profiles; it must not be confused with a promise that every geometry adapter already supports them.
- **Section topology** describes boundary rings, edges, and their incidence. It is distinct from coordinates and dimensions.
- **Placement** defines where a section is located and oriented relative to its path. A frame origin is a placement reference, not an assumed centroid or point inside the section.
- **Variation** describes how section geometry changes along a segment. Parameter changes that preserve topology are distinct from topology changes.
- **Connections and composition** describe relationships between separate geometry components. They are not the same as constructing a transition between components.

## Current implementation boundary

The current version supports one pipe geometry with one centerline and one cross-section definition. Contract-level sections are circular and rectangular; profiles may be constant or piecewise linear where documented. The swept-surface kernel accepts simple polygon perimeters, but requires the same perimeter vertex count and consistent winding at every station. It rejects self-intersections and collapsed sections. It supports one boundary ring only; holes and multiple rings are not represented.

Base geometry-construction methods are `occ_native`, `occ_to_stl`, and `manual_stl`. `generic_planar_cut` is a reusable blind-input surface operation; a geometry case may register it as a peer route when it supplies an independent source shell and its own route workspace, runner and validation report. The cutter remains geometry-agnostic and never claims the source shell's geometry provenance. Backends must consume the same geometry intent where their capabilities overlap; backend-specific restrictions must be reported at the adapter boundary rather than silently promoted into global geometry rules.

## Explicitly deferred capabilities

The following are architectural extension points, not current deliverables:

1. Polygonal contract profiles such as hexagons and arbitrary simple polygons.
2. A composed model containing multiple geometry segments, each with its own path, section, placement, and variation.
3. Connections between segments with compatible or differing end sections.
4. Explicit transition construction between different section types, such as rectangle-to-circle-to-hexagon.
5. Boundary correspondence for changing perimeter discretizations or topology, such as hexagon-to-triangle.
6. Multiple boundary rings, holes, branching, splitting, and merging.
7. General-purpose 3-D geometry composition beyond swept ducts.

A future composed model may express `Segment A -> Connection -> Segment B`. That connection records intended adjacency and constraints; it does not imply that a valid transition surface can be generated automatically. Transition construction is a separate operation with its own validation and evidence.

## Invariants for future changes

- Do not make the global geometry model depend on a backend's current tessellation or fixed-vertex-count requirements.
- Do not add shape-specific branches throughout shared construction code. Shape-specific parsing belongs in section definitions/adapters; shared algorithms operate on normalized geometric data.
- Do not equate geometry coordinates, topology, and correspondence.
- Do not infer a section centroid from its vertex average.
- Do not assume a path tangent uniquely determines section rotation.
- Do not silently invent boundary correspondence when it is ambiguous.
- Do not claim multi-segment composition or topology-changing transitions are supported until there are explicit contracts, algorithms, and tests.
- Preserve one shared geometry definition across OCC and STL routes wherever the requested operation is supported.
- Keep mesh quality and downstream CFD smoke evidence separate from geometric definition and construction success.

## Completion criteria for the current phase

The current phase is complete when the circular and rectangular single-segment paths remain covered by focused tests, the swept polygon kernel's documented constraints match its tests, the geometry contract and architecture notes do not overstate support, and the Windows/Linux CI checks pass. The next feature work can then add a straight rectangular duct using the existing section and sweep capabilities rather than reopening the architecture.
