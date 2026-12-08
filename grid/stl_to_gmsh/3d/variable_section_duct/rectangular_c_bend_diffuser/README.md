# 90-degree rectangular C-bend diffuser

This case is based on *Development of Flow within a Diffusing C-Duct —
Experimental Investigation and Numerical Validation*, Nirmal K. Das,
B. Halder, P. Ray and B. Majumdar, IJERA, Vol. 3, Issue 3 (2013), pp. 711–716.
Paper: https://www.ijera.com/papers/Vol3_issue3/DR33711716.pdf

## Geometry equations

The current mesh domain is the curved diffuser only. Straight test-rig
extensions are excluded until their lengths are verified from Figure 2.

Let \(R=0.382\,\mathrm{m}\), \(\theta\in[0,\pi/2]\), and \(s=R\theta\).
The centreline and transported frame are

\[
\mathbf c(\theta)=(R\sin\theta,\ R(1-\cos\theta),\ 0),\quad
\mathbf t=(\cos\theta,\sin\theta,0),\quad
\mathbf n=(-\sin\theta,\cos\theta,0),\quad
\mathbf b=(0,0,1).
\]

The rectangular section has linearly expanding radial width and constant
height:

\[
w(s)=0.05+0.05s/L,\qquad h(s)=0.10,\qquad L=R\pi/2=0.6000441968\ \mathrm m.
\]

A local section point maps to world coordinates by
\(\mathbf x=\mathbf c+u\mathbf n+v\mathbf b\), with
\(u\in[-w/2,w/2]\) and \(v\in[-h/2,h/2]\). Its exact volume is

\[
V=\int_0^L w(s)h\,ds
=hL(w_\mathrm{in}+w_\mathrm{out})/2
=0.0045003315\ \mathrm{m^3}.
\]

The geometry contract is consumed by both the Python reference generator and the native C++ geometry kernel. Both use the same centreline, piecewise-linear section stations and analytic volume integral. The C++ constructor exposes the shared station builder for OCC GEO generation and calls the shared `BuildStlSweptSurface` kernel for STL generation; it does not maintain a second triangulation implementation. Native C++ is registered for all four routes: the OCC routes emit inspectable GEO, while the STL routes use the shared sweep kernel. Every route then uses the same Gmsh meshing and validation pipeline as its Python reference.

## Four independent routes

| Route | Geometry construction | Surface treatment |
|---|---|---|
| occ_native | Native OpenCASCADE loft of rectangular section wires | Direct OCC boundary meshing; no STL intermediary |
| occ_to_stl | Same OCC solid exported as named-region STL | Region-aware STL reparametrization and remeshing |
| manual_stl | Independent analytic sweep to a closed triangulated shell | Region-aware STL reparametrization and remeshing |
| generic_planar_cut | Its own blind-input source shell, processed by the generic two-plane cutter | Welded cut STL follows the same region-aware STL remeshing and volume-meshing pipeline as Manual STL |

OCC Native remains CAD-native. STL routes preserve wall, inflow and outflow
through a checksum-bound region_manifest.json; entity numbers are not a
boundary contract.

## Surface remeshing and robustness

For STL routes, generate_volume_mesh.py uses Gmsh Coherence Mesh, CreateTopology and CreateGeometry to reconstruct the
region-aware discrete surfaces. The subsequent Gmsh -3 run remeshes those
boundary surfaces at the requested target size before tetrahedralization. Reports must record target
size, source surface, remeshing method and named-region counts. Remeshing
does not repair holes, self-intersections, non-manifold edges or incorrect
normals; detect and report those before volume meshing. Geometry deviation
and small-feature preservation remain validation concerns.

The four routes are peers, not a sequence of operations: each has its own
route runner, input artifacts, output directory and validation report. The
Generic Planar Cut runner creates its own source-shell artifact and invokes the
blind-input cutter; it never consumes the Manual STL route's output. The
C-bend-specific plane adapter computes only the two cutting planes. The shared
cutter knows only those planes and the input surface, not the diffuser formula.
All routes share the parameter contract, target mesh size, Physical Group
checks and comparable validation-report fields.

## Acceptance scope

1. Centreline radius, turn angle, bounds and section dimensions match the
   parameter contract.
2. Every route produces a valid surface and tetrahedral volume mesh.
3. Inflow and outflow are distinct from the four wall faces.
4. All routes contain non-empty wall, inflow, outflow and fluid_domain groups.
5. Reports expose comparable surface/volume counts and remeshing inputs.
6. CGNS import verifies regions, boundary conditions and data structures;
   a few solver iterations verify that the solver workflow starts and exits.

The CFD checks are Smoke Tests only: workflow connectivity, not physical
accuracy or experimental validation. Published experimental values are
reference metadata, not current acceptance thresholds.

## Experimental reference

Inlet hydraulic diameter 0.0666 m; inlet mass-averaged velocity 60 m/s;
Reynolds number 2.35e5. Six measurement sections are at 0, 11.25, 33.75,
56.25, 78.75 and 90 degrees. Experimental static-pressure recovery is
52.48% and total-pressure loss is 15.5%. Raw machine-readable tables are not
provided; digitized data must retain figure references, axis calibration
and uncertainty.


## Workbench integration

The geometry is registered as a Geometry preset in **Mesh Generation → STL to Gmsh**.
Selecting it generates the parameterized closed STL under the user-owned
`~/.oneflow/mesh-generation/generated_stl/` workspace and hands it to the
standard generic STL-to-Gmsh project workflow.

The four route runners are separately registered in **Mesh-to-CFD Validation**.
Each route has its own case identity, workspace, expected MSH contract and
execution script. The downstream MSH-to-CGNS, CGNS-to-OneFLOW and CFD Smoke
stages are shared; route-specific geometry generation remains isolated.
The Smoke run checks workflow connectivity only, not physical validation.
