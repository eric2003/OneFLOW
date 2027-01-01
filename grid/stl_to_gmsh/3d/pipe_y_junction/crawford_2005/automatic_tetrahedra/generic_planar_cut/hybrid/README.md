# generic_planar_cut — hybrid

The Hybrid route is not implemented yet. It must orchestrate the Python
reference workflow and the native C++ `cut-request` core against the same
source STL and canonical three-plane request, then compare the resulting
closed surfaces, port boundary loops, cap areas, and region assignments.

The geometric port identities are `leg_1`, `leg_2`, and `leg_3`.
Flow-dependent `inflow` / `outflow` roles belong in each port's boundary
assignment and must be derived from the selected Crawford benchmark
configuration, not hard-coded from spatial orientation.

Required end-to-end output is Gmsh MSH 4.1 with `wall`, all three
flow-specific port Physical Groups, and `fluid_domain`.

Status: **Not Implemented.** Do not enable this implementation in the GUI
until both real cores execute, their cut results pass parity checks, and the
complete route passes both `dividing` and `combining` validation.
