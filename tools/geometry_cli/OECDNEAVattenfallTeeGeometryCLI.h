#pragma once

// Generate the OECD/NEA–Vattenfall T-junction surface through the shared
// OneFLOW_Geometry_CLI executable. The geometry source is compiled once by CMake.
int RunOECDNEAVattenfallTeeCommand(int argc, char** argv);
