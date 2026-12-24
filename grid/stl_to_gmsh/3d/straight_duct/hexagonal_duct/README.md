# Straight hexagonal duct

## Engineering basis

A regular hexagonal flow passage is an established engineering geometry:

- Experiments on hexagonal ducts with smooth and dimpled walls measured Nusselt-number distributions and pressure-drop coefficients over Reynolds numbers 900–30,000: J. C. Han et al., “Heat transfer and pressure drop in hexagonal ducts with surface dimples,” Experimental Thermal and Fluid Science, 34(8), 1172–1181 (2010), DOI: https://doi.org/10.1016/j.expthermflusci.2010.04.006.
- Short hexagonal channels have been manufactured and tested, with CFD used to investigate entrance effects and heat transfer: A. Gancarczyk et al., “Entrance effects on forced convective heat transfer in laminar flow through short hexagonal channels: Experimental and CFD study,” Chemical Engineering Journal (2021), https://iich.gliwice.pl/en/publication/p-p-entrance-effects-on-forced-convective-heat-transfer-in-laminar-flow-through-short-hexagonal-channels-experimental-and-cfd-study.
- Hexagonal cross-section microchannels have been compared numerically with rectangular microchannels for pressure drop and heat transfer: Sajjad et al., “Comparison of Heat Transfer & Fluid Flow in the Micro-Channel with Rectangular and Hexagonal Cross Section,” DOI: https://doi.org/10.7251/afts.2019.1121.001E.
- A different, larger-scale application is the hexagonal wrapper duct around fuel-pin bundles in sodium-cooled fast reactors. JAEA describes the wrapper, internal fuel rods, wire spacers, and thermal-hydraulic analysis: https://rdreview.jaea.go.jp/review_en/2020/e2020_7_3.html.

These examples establish real use of hexagonal channels and ducts. They do not imply that this simple empty duct reproduces a fuel assembly, a wire-wrapped pin bundle, or any cited test article.

## OneFLOW geometry contract

This case is deliberately the simplest useful geometry: a constant regular hexagonal internal-flow passage swept along the X axis. It exercises polygonal cross-sections beyond rectangles while reusing the shared frame-aware polygon sweep kernel.

- length: axial length.
- across_flats: distance between opposite parallel faces, not vertex-to-vertex diameter.
- axial_divisions: number of surface sweep intervals.
- units: m, mm, cm, or in.

The generator writes a source STL, a .geometry.json provenance manifest, and separate wall, inflow, and outflow region STL files plus a checksum-bound region_manifest.json. The regular-hexagon area is checked analytically as sqrt(3) * across_flats^2 / 2; the closed-shell volume is checked against area times length.

The initial geometry preset is a neutral smoke-test geometry, not a paper-specific benchmark: length 4 m and across-flats 1 m. No published dimensions are claimed. Four independent Gmsh routes are implemented: OCC Native, OCC → STL, Manual STL, and Generic Planar Cut. Each route has separate Python Reference and Native C++ implementation choices. The C++ implementation uses the shared OneFLOWGeometry executable and the common polygonal swept-surface kernel; it does not compile a case-specific executable at run time. Both implementations read the same stage.json parameter contract, and the OCC and planar-cut paths derive their geometry from those parameters. The Manual STL Native C++ route generates its named-region STL in C++ and passes the STL plus checksum-bound region manifest to the shared `mesh-stl-volume` pipeline, which generates and validates MSH 4.1 and the four required Physical Groups in C++. Python Reference and Hybrid keep their existing Python volume-mesh path. The other route implementations retain their current stage ownership. CGNS conversion and OneFLOW ingestion remain separate follow-up stages.

## Scope boundary

This case is not the full sodium fast-reactor fuel assembly. Such a model would require a hexagonal wrapper plus many fuel pins, inter-pin subchannels, wire-wrap spacers, and potentially inter-assembly gaps. That is a separate, much more complex benchmark family. The current case isolates the regular hexagonal channel boundary and its meshing pipeline.

## Gmsh route comparison

- **OCC Native**: constructs a six-sided OCC wire and plane surface, then extrudes the fluid volume along the duct axis.
- **OCC → STL**: meshes the OCC boundary, exports named surface Physical Groups to STL, then remeshes through the shared region-aware STL volume mesher.
- **Manual STL**: generates the closed hexagonal shell independently with the polygonal sweep generator. The Native C++ implementation uses `mesh-stl-volume` for C++ volume generation and validation; Python Reference and Hybrid use the existing Python STL mesher.
- **Generic Planar Cut**: starts from a fresh, uncut Manual STL and invokes the generic two-plane cutter; it does not reuse a pre-cut or OCC-derived surface.

All routes must produce MSH 4.1, positive tetrahedron counts, and non-empty `wall`, `inflow`, `outflow`, and `fluid_domain` Physical Groups. Mesh quality is evidence, not a CFD-smoke blocking threshold. Runtime outputs belong in the external mesh-validation workspace.
