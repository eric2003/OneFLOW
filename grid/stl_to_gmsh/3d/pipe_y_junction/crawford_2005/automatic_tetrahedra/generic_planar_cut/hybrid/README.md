# Generic Planar Cut — Hybrid

The Crawford (2005) Y-junction Hybrid route runs the Python reference CORE and
native C++ CORE independently against byte-identical source STL and canonical
three-plane requests. It compares cut reports, region-manifest semantics,
named surface geometry, and the final MSH 4.1 route outputs for both dividing
and combining flow configurations.

The geometric port identities are `leg_1`, `leg_2`, and `leg_3`.
Flow-dependent `inflow` / `outflow` roles are derived from the selected
Crawford benchmark configuration, not from spatial orientation.

## Runtime workspace

The published Hybrid runtime workspace follows the same structure as the
standalone Y-junction Python/C++ routes and the OECD/NEA–Vattenfall case:

- `events/`: merged Python and C++ CORE event evidence.
- `input/`: one canonical source geometry, surface mesh/STL, plane request,
  and cut-artifact tree under the selected flow configuration.
- `results/`: the final MSH 4.1 mesh and route reports.

Each CORE runs in its own complete temporary `stl_to_gmsh` workspace. The
two workspaces are compared before one canonical input/results set is
published. Temporary CORE workspaces are removed after successful validation.
The published workspace has exactly three top-level directories and no
per-language subdirectories.

Status: **Implemented and Verified** for the GUI-dispatched Generic Planar Cut
route. Both dividing and combining configurations have passed Windows and
Linux integration checks. This status covers the geometry/cutting/mesh route
and does not claim downstream CFD physical validation.
