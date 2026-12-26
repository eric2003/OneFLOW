# 60-degree circular Y-junction — Crawford (2005)

OneFLOW geometry case for the experimental 60-degree Y-junction reported by
Naomi Crawford (Queen's University Belfast, 2005).

- Three equal circular legs, 25.4 mm internal diameter.
- Branch included angle 60 degrees; symmetric half-angle 30 degrees.
- Sharp junction intersections (zero fillet radius).
- CFD domain lengths from Crawford (2005), Chapter 4, §4.6: 50D upstream
  (1270 mm) and 70D downstream (1778 mm), assigned by each flow configuration.
- Dividing flow: one inlet, two outlets; combining flow reverses the roles.
- MSH keeps each port as its own ``leg_<n>_inflow`` or ``leg_<n>_outflow`` Physical Group, plus ``wall``.
- Benchmark data: `automatic_tetrahedra/benchmark.json`.
- Documentation: `docs/source/stl_pipe_y_junction.rst`.

The implementation layout is route-first, with sibling `python/`,
`hybrid/`, and `cpp/` directories under each route. The four Python route slots and their Hybrid/C++ counterparts are tracked separately.
Python OCC Native is implemented, verified with real Gmsh on Linux and Windows, and registered
in `grid/case_catalog.json`; the other three Python routes and all Hybrid/C++ slots
remain scaffold-only.
