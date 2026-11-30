# Straight circular diffuser geometry

This case defines a straight, axis-aligned circular diffuser with a smooth
cosine radius transition. The default geometry uses a 1.0 inlet diameter,
2.0 outlet diameter, 2.0 inlet straight, 4.0 expansion and 2.0 outlet
straight. The radius law over the expansion is

\[
r(x)=r_0+(r_1-r_0)\frac{1-\cos(\pi x/L)}{2}, \qquad 0\le x\le L.
\]

The endpoint slopes are zero, avoiding a slope discontinuity where the
expansion joins either straight section. Dimensions are in the declared
geometry units (default metres); no implicit unit conversion is performed.

The Python geometry producer builds centerline stations and section radii,
then delegates ring construction, shell topology and binary STL serialization
to the reusable \`grid/stl_to_gmsh/swept_surface.py\` kernel. It writes a
closed STL, separate wall/inflow/outflow patch STLs, a region manifest and a
checksum-bound geometry sidecar. The analytic volume is evaluated from the
integral of the squared cosine radius profile and compared with the
triangulated shell volume.

This is the geometry-generation milestone only. OCC Native, OCC-to-STL,
independent Manual STL and Generic Planar Cut routes, Gmsh volume meshing,
CGNS conversion, OneFLOW ingestion and CFD smoke are separate milestones and
must not be inferred from a successful STL generation test.
