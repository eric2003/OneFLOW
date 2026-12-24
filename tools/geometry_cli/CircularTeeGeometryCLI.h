#pragma once

// Generate and volume-mesh the canonical circular T-junction through the
// shared native geometry CLI and Gmsh OpenCASCADE backend.
int RunCircularTeeOccNativeCommand(int argc, char** argv);

// Generate a named OCC source surface MSH 4.1 for the shared T-junction STL exporter.
int RunCircularTeeOccSurfaceCommand(int argc, char** argv);
