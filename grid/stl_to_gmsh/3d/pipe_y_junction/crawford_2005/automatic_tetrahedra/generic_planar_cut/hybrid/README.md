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

The selected implementation workspace has exactly three top-level output
directories:

- `events/`: combined Python and C++ CORE event evidence.
- `hybrid/`: independent `python/` and `cpp/` CORE workspaces and their
  intermediate inputs, cut surfaces, meshes, and reports.
- `results/`: the selected Hybrid MSH 4.1 mesh and final route reports.

The Python and C++ CORE workspaces remain isolated and writable independently.
They are intentionally nested below `hybrid/`; they must not appear as
top-level siblings of `hybrid/`.

Status: **Implemented and Verified** for the GUI-dispatched Generic Planar Cut
route. Both dividing and combining configurations have passed Windows and
Linux integration checks. This status covers the geometry/cutting/mesh route
and does not claim downstream CFD physical validation.
