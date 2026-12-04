# Straight circular pipe

This Case validates the second analytic geometry constructor behind the shared
`OneFLOWGeometry` executable. It is intentionally a straight internal-flow
pipe, not a separate generator program.

The C++ `BuildCircularPipeSurface` constructor uses the same
`BuildStlSweptSurface` kernel as the 90-degree bend. Both outputs use the
same `wall`, `inflow`, and `outflow` semantic patches, closed-shell STL,
geometry manifest, and checksum-bound `region_manifest.json`.

Build the executable once:

```powershell
cmake --build build --config Debug --target OneFLOWGeometry
```

Then run the Case through the shared Gmsh volume-meshing adapter. The GUI/Case
runner invokes the prebuilt executable; it does not compile C++ on each run.
