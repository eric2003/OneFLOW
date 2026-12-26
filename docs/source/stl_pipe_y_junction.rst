Crawford (2005) Circular Y-Junction Benchmark
=============================================

This benchmark records the 60-degree circular Y-junction studied by Naomi
Crawford at Queen's University Belfast. It is a symmetric three-leg junction:
one common leg and two equal branches. The two branch axes form a 60-degree
included angle.

Benchmark geometry
------------------

The thesis specifies all three legs with a 25.4 mm internal diameter. The
branches meet the common leg symmetrically, with a 60-degree included angle
(30 degrees on either side of the symmetry bisector). The junction has sharp
intersections; no fillet radius is reported, so the reference geometry uses
a zero-radius intersection.

The machine-readable source of truth is
:file:`../../grid/stl_to_gmsh/3d/pipe_y_junction/crawford_2005/automatic_tetrahedra/benchmark.json`.
The junction geometry and experimental rig must be kept distinct. The rig's
interchangeable straight pipes are 2540 mm and 3050 mm long. CFD domain
extensions in OneFLOW are independent modelling choices. Pressure-tap
stations are experimental observation locations, not mesh-domain end planes.

Flow configurations and port identity
--------------------------------------

The experiments include both dividing and combining flow:

* Dividing: the common leg is the inlet and the two branches are outlets.
* Combining: the two branches are inlets and the common leg is the outlet.

OneFLOW's geometric port identities are ``leg_1``, ``leg_2`` and ``leg_3``.
The OCC model retains these identities in its geometry model and report, then
assigns the Gmsh Physical Groups from the selected flow configuration:

* Dividing: ``leg_3`` contributes to ``inflow``; ``leg_1`` and
  ``leg_2`` contribute to ``outflow``.
* Combining: ``leg_1`` and ``leg_2`` contribute to ``inflow``;
  ``leg_3`` contributes to ``outflow``.

The converter recognizes these semantic group names and writes CGNS
``BCInflow``, ``BCOutflow`` and ``BCWall`` boundary types. The
geometric port identities are not emitted as CFD boundary types, because
``leg_1`` etc. do not themselves specify inlet or outlet semantics.

The thesis also specifies the CFD domain extension lengths in Section 4.6:\neach upstream leg is 50D (1270 mm) and each downstream leg is 70D\n(1778 mm). These lengths are assigned by operating configuration, not by\nfixed geometric port identity. Thus Dividing has ``leg_3`` at 50D and\n``leg_1``/``leg_2`` at 70D; Combining has ``leg_1``/``leg_2`` at 50D and\n``leg_3`` at 70D. The OCC implementation separates the invariant junction\ngeometry model from this benchmark-specific flow-domain resolution. It\ngenerates separate meshes for the two configurations: sharing the junction\ngeometry core does not mean reusing one finite-domain mesh or changing the\ndocumented 50D/70D extents.\n\nThe thesis reports Reynolds numbers from approximately 19,800 to 126,200.
It includes symmetrical configurations and branch-flow-ratio cases
``Q1/Q3 = 0.1, 0.3, 0.5, 0.7, 0.9``, with the latter investigated at
mass flow rates of 0.0123 and 0.0360 kg/s. Pressure-loss results are reported
using equivalent length and loss-coefficient forms, with static pressure
distributions around the junction.

Experimental evidence and limitations
--------------------------------------

The source reports 15 pressure taps on the Y-junction, pressure measurements
in the straight test pipes, and CFD comparisons using several turbulence
models. It concludes that combining-flow CFD predictions correlated
substantially better with experiments than dividing-flow predictions.
Successful mesh generation is not evidence that OneFLOW reproduces measured
pressure losses.

This initial registration records geometry, provenance, flow configurations,
Reynolds-number range, measurement stations and validation quantities.
Digitized point-by-point experimental curves and numerical tables have not
yet been added. They must be transcribed with figure/table, axis, unit and
uncertainty provenance before use in quantitative regression tests. The
thesis is copyrighted; this repository records its bibliographic details and
does not reproduce its figures or raw data.

OneFLOW implementation layout
-----------------------------

The intended implementation order is Python, Hybrid, then Native C++. Each
implementation contains the same four route slots:

* ``occ_native`` — construct and mesh the fluid volume directly with OCC.
* ``occ_to_stl`` — generate the OCC surface, export named regions, then
  reconstruct the volume from STL.
* ``manual_stl`` — independently generate a source STL; it must not alias
  OCC-to-STL.
* ``generic_planar_cut`` — apply the geometry-neutral plane-set cutter to a
  blind source STL and preserve all three port regions.

The directory scaffold exists for all 12 route/implementation pairs. The
Python OCC Native route is registered as one runnable GUI Case; one GUI
invocation generates both dividing and combining meshes. The other three
Python routes and all Hybrid/C++ slots remain unregistered until their own
CORE, tests, event logs and MSH 4.1 evidence exist. A Python launcher that
merely invokes a C++ core is not Hybrid.
The implementation ledger is
:file:`../../grid/stl_to_gmsh/3d/pipe_y_junction/crawford_2005/IMPLEMENTATION_STATUS.md`.

Mesh and CFD validation
-----------------------

Geometry acceptance must check a closed fluid boundary, three independently
identified port patches, consistent surface orientation and correct volume
topology. Every route must produce MSH 4.1 by default. The Y-junction CFD
Physical Groups are ``wall``, ``inflow`` and ``outflow``; geometric
port-to-role provenance is retained in the geometry model/report. Dividing
must yield one inlet port and two outlet ports; combining must yield two inlet
ports and one outlet port. MSH 2.2 is compatibility only.

Physical validation should compare pressure distributions and pressure-loss
quantities against digitized experimental data at matching stations and flow
ratios. It must document fluid properties, inlet profiles, turbulence model,
near-wall treatment, mesh refinement and uncertainty. Keep dividing and
combining configurations as separate validation cases.

References
----------

* Crawford, N. (2005). *Pressure Losses at Bends and Junctions*. PhD thesis,
  Queen's University Belfast, School of Mechanical and Manufacturing
  Engineering, September 2005.
  <https://pure.qub.ac.uk/en/studentTheses/pressure-losses-at-bends-and-junctions/>
  Full text:
  <https://pureadmin.qub.ac.uk/ws/portalfiles/portal/706313660/Pressure_losses_at_bends_and_junctions.pdf>

* Russ (1970), Y-junction experiments discussed in Crawford (2005), Section
  2.3. Verify the original bibliography entry before registering it as an
  independent reference.

* Miller, D. S., *Internal Flow Systems*. Referenced by Crawford for
  junction-loss comparisons. Verify edition and publication details against
  the thesis bibliography before using its charts as a numerical reference.
