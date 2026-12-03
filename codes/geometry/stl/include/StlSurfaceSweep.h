/*---------------------------------------------------------------------------*\\
    OneFLOW - LargeScale Multiphysics Scientific Simulation Environment
    Copyright (C) 2017-2026 He Xin and the OneFLOW contributors.
-------------------------------------------------------------------------------
License
    This file is part of OneFLOW and is distributed under the GNU General
    Public License, version 3 or (at your option) any later version.
\\*---------------------------------------------------------------------------*/

#pragma once

#include "StlMeshIO.h"

#include <array>
#include <string>
#include <vector>

namespace ONEFLOW {

struct StlSweepProfilePoint
{
    // Coordinates in the station's (normal, binormal) frame.
    double u{0.0};
    double v{0.0};
};

struct StlSweepStation
{
    std::array<double, 3> center{};
    std::array<double, 3> tangent{1.0, 0.0, 0.0};
    std::array<double, 3> normal{0.0, 1.0, 0.0};
    // Counter-clockwise, strictly convex profile when viewed along +tangent.
    // Corresponding vertices at every station are connected by loft triangles.
    std::vector<StlSweepProfilePoint> profile;
};

struct StlSurfaceSweepOptions
{
    bool capStart{true};
    bool capEnd{true};
    double tolerance{1.0e-10};
    std::string sideRegion{"wall"};
    std::string startRegion{"inflow"};
    std::string endRegion{"outflow"};
};

struct StlSurfaceSweepResult
{
    StlMesh mesh;
    // One semantic region name per triangle, in the same order as mesh.triangles.
    std::vector<std::string> triangleRegions;
};

// Loft corresponding 2-D profiles through a sequence of 3-D frames. Profile
// coordinates may vary by station (variable-section ducts), but each station
// must have the same number of corresponding, strictly convex CCW vertices.
// The result is a triangle surface; optional end caps use a centroid fan.
// This intentionally does not infer correspondence or repair profile topology.
StlSurfaceSweepResult BuildStlSweptSurface(
    const std::vector<StlSweepStation>& stations,
    const StlSurfaceSweepOptions& options = {});

} // namespace ONEFLOW
