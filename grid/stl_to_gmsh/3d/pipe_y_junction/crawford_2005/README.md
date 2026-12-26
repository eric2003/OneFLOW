# 60-degree circular Y-junction — Crawford (2005)

OneFLOW geometry case for the experimental 60-degree Y-junction reported by
Naomi Crawford (Queen's University Belfast, 2005).

- Three equal circular legs, 25.4 mm internal diameter.
- Branch included angle 60 degrees; symmetric half-angle 30 degrees.
- Sharp junction intersections (zero fillet radius).
- CFD domain lengths from Crawford (2005), Chapter 4, §4.6: 50D upstream
  (1270 mm) and 70D downstream (1778 mm), assigned by each flow configuration.
- Dividing flow: one inlet, two outlets; combining flow reverses the roles.
- Benchmark data: `automatic_tetrahedra/benchmark.json`.
- Documentation: `docs/source/stl_pipe_y_junction.rst`.

The implementation layout is route-first, with sibling `python/`,
`hybrid/`, and `cpp/` directories under each route. All 12 directories
currently contain contracts only. They are not runnable and are not registered
in `grid/case_catalog.json`. Do not mark them implemented until real CORE
execution, tests and stage evidence exist.
