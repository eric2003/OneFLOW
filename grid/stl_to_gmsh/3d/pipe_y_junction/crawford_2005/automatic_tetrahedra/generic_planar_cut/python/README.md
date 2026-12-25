# generic_planar_cut — python

Apply the geometry-neutral multi-plane cutter to blind source STL and preserve three terminal port regions.

Implementation language: `python`.

Status: scaffold only; no runnable implementation is registered yet.

Required port identities: `inlet`, `outlet_1`, `outlet_2`. Keep them as separate geometric regions; assign flow roles in the CFD boundary adapter.

Required output: Gmsh MSH 4.1 with `wall`, the three port Physical Groups and `fluid_domain`. Add route-specific stage events and tests before marking this implementation complete.
