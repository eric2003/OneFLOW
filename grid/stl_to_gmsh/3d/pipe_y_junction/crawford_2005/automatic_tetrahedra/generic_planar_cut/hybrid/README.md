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

The Hybrid invocation follows the same three-directory layout as the Python
and C++ routes and the OECD/NEA–Vattenfall Hybrid implementation:

- `events/`: merged Python and C++ CORE event evidence.
- `input/`: independent `python/` and `cpp/` CORE workspaces, including
  each CORE's own inputs, intermediate cut artifacts, reports, and local events.
- `results/`: the selected Hybrid MSH 4.1 mesh and final route reports.

There is no top-level `hybrid/`, `python/`, or `cpp/` directory. The Python
and C++ CORE workspaces remain isolated below `input/`, and the final
Hybrid result is published in the shared top-level `results/` directory.

Status: **Implemented and Verified** for the GUI-dispatched Generic Planar Cut
route. Both dividing and combining configurations have passed Windows and
Linux integration checks. This status covers the geometry/cutting/mesh route
and does not claim downstream CFD physical validation.
