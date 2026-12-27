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
assigns one Gmsh Physical Surface to each port using its selected flow role:

* Dividing: ``leg_3_inflow``, ``leg_1_outflow`` and
  ``leg_2_outflow``.
* Combining: ``leg_1_inflow``, ``leg_2_inflow`` and
  ``leg_3_outflow``.

The converter maps the role suffix to CGNS ``BCInflow`` or
``BCOutflow`` while preserving the port-specific BC_t names. The
``wall`` Physical Surface remains separate and maps to ``BCWall``.
This keeps both the BC type and the individual port region available to
OneFLOW, so different ports can later receive different boundary states.

The thesis also specifies the CFD domain extension lengths in Section 4.6:
each upstream leg is 50D (1270 mm) and each downstream leg is 70D
(1778 mm). These lengths are assigned by operating configuration, not by
fixed geometric port identity. Thus Dividing has ``leg_3`` at 50D and
``leg_1``/``leg_2`` at 70D; Combining has ``leg_1``/``leg_2`` at 50D and
``leg_3`` at 70D. The OCC implementation separates the invariant junction
geometry model from this benchmark-specific flow-domain resolution. It
generates separate meshes for the two configurations: sharing the junction
geometry core does not mean reusing one finite-domain mesh or changing the
documented 50D/70D extents.

The thesis reports Reynolds numbers from approximately 19,800 to 126,200.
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

The directory scaffold exists for all 12 route/implementation pairs, and all
four route variants are registered in the GUI catalog. Python OCC Native is
implemented and verified with real Gmsh on Linux and Windows. Python OCC-to-STL
and Generic Planar Cut have independent runners and focused tests, but real
Gmsh acceptance is pending. Python Manual STL now has an independent
Cartesian-grid source-STL generator and region-aware volume-mesh runner. Its
faceted source grid is an approximation; real Gmsh acceptance, source-grid
sensitivity and mesh-quality checks remain pending. Hybrid and Native C++
slots remain scaffolds until substantive CORE implementations and their tests
exist. A Python launcher that merely invokes a C++ core is not Hybrid.
The implementation ledger is
:file:`../../grid/stl_to_gmsh/3d/pipe_y_junction/crawford_2005/IMPLEMENTATION_STATUS.md`.

Mesh and CFD validation
-----------------------

Geometry acceptance must check a closed fluid boundary, three independently
identified port patches, consistent surface orientation and correct volume
topology. Every route must produce MSH 4.1 by default. The Y-junction CFD
Physical Groups are ``wall`` plus one role-suffixed Physical Group per port.
Dividing must yield one ``BCInflow`` port region and two distinct
``BCOutflow`` port regions; Combining must yield two distinct
``BCInflow`` regions and one ``BCOutflow`` region. MSH 2.2 is
compatibility only.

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
