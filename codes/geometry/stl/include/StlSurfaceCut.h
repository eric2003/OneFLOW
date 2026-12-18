/*---------------------------------------------------------------------------*\\
    OneFLOW - LargeScale Multiphysics Scientific Simulation Environment
    Copyright (C) 2017-2026 He Xin and the OneFLOW contributors.
-------------------------------------------------------------------------------
License
    This file is part of OneFLOW.

    OneFLOW is free software; you can redistribute it and/or modify it
    under the terms of the GNU General Public License as published by
    the Free Software Foundation, either version 3 of the License, or
    (at your option) any later version.

    OneFLOW is distributed in the hope that it will be useful, but WITHOUT
    ANY WARRANTY; without even the implied warranty of MERCHANTABILITY or
    FITNESS FOR A PARTICULAR PURPOSE.  See the GNU General Public License
    for more details.

    You should have received a copy of the GNU General Public License
    along with OneFLOW.  If not, see <http://www.gnu.org/licenses/>.
\\*---------------------------------------------------------------------------*/

#pragma once

#include "StlMeshIO.h"
#include "StlSurfaceTopology.h"

#include <array>
#include <map>
#include <string>
#include <string_view>
#include <vector>

namespace ONEFLOW {

struct StlCutPlane
{
    std::array<double, 3> point{};
    std::array<double, 3> normal{1.0, 0.0, 0.0};
    // Retain the positive signed-distance half-space when true.
    bool keepPositive{true};
    // Appended to preserve existing aggregate initializers.
    std::string name;
};

struct StlRegionAssignment
{
    std::string planeName;
    std::string subregionName;
    std::string parentRegion;
};

struct StlCutRequest
{
    std::vector<StlCutPlane> planes;
    std::vector<StlRegionAssignment> regionAssignments;
    // Legacy tolerance retained until the numerical policy is split into
    // separately named welding, classification and intersection tolerances.
    double tolerance{1.0e-8};
    bool generateCaps{true};

    void Validate() const;
};

// Read the versioned, source-independent generic-multi-plane-cut-request JSON
// contract. Geometry and region assignments are parsed separately into typed
// request fields; region semantics are never passed into the clipping kernel.
StlCutRequest ReadStlCutRequestJson(const std::string& fileName);

struct StlSurfaceCutOptions
{
    StlCutPlane inlet;
    StlCutPlane outlet{ {}, {1.0, 0.0, 0.0}, false };
    double tolerance{1.0e-8};
    bool capBoundaries{true};
};

struct StlSurfaceCutResult
{
    StlMesh wall;
    StlMesh inletCap;
    StlMesh outletCap;
    bool inletCapReusedFromSource{false};
    bool outletCapReusedFromSource{false};
    StlMesh closedSurface;
    std::vector<std::array<double, 3>> inletLoop;
    std::vector<std::array<double, 3>> outletLoop;
    StlSurfaceTopologyReport topology;
};

struct StlCutPlaneResult
{
    std::vector<std::array<double, 3>> boundaryLoop;
    StlMesh cap;
};

struct StlCutResult
{
    StlMesh wall;
    std::map<std::string, StlCutPlaneResult> planeResults;
    StlMesh closedSurface;
    StlSurfaceTopologyReport topology;
};

class IStlSurfaceCutter
{
public:
    virtual ~IStlSurfaceCutter() = default;

    virtual StlCutResult Execute(
        const StlMesh& source,
        const StlCutRequest& request) const = 0;

    virtual std::string_view Name() const noexcept = 0;
};

// Compatibility strategy. It adapts a named two-plane request to the proven
// legacy implementation. It deliberately rejects other plane counts until
// the generic multi-plane C++ kernel has passed parity tests.
StlCutResult CutStlSurfaceByPlanes(
    const StlMesh& source,
    const StlCutRequest& request);

class PlaneSetStlCutter final : public IStlSurfaceCutter
{
public:
    StlCutResult Execute(
        const StlMesh& source,
        const StlCutRequest& request) const override;

    std::string_view Name() const noexcept override
    {
        return "plane-set";
    }
};

class LegacyTwoPlaneStlCutter final : public IStlSurfaceCutter
{
public:
    StlCutResult Execute(
        const StlMesh& source,
        const StlCutRequest& request) const override;

    std::string_view Name() const noexcept override
    {
        return "legacy-two-plane";
    }
};

// Clip an arbitrary closed, connected, outward-oriented triangle shell by two
// planes. The source is treated only as triangles; no analytic primitive data
// is inspected. The current algorithm intentionally rejects branched or
// multiple cut loops rather than silently producing an invalid cap.
StlSurfaceCutResult CutStlSurfaceBetweenPlanes(
    const StlMesh& source,
    const StlSurfaceCutOptions& options);

} // namespace ONEFLOW
