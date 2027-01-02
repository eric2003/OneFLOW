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
#include <optional>
#include <string>
#include <string_view>
#include <utility>
#include <vector>

namespace ONEFLOW {

struct StlCutBoundary
{
    std::string subregionName;
    std::string parentRegion;
};

struct StlCutPlane
{
    std::array<double, 3> point{};
    std::array<double, 3> normal{1.0, 0.0, 0.0};
    bool keepPositive{true};
    std::string name;
    std::optional<StlCutBoundary> boundary;
};

// Compatibility projection for adapters that still consume plane-keyed records.
// It is not stored separately in StlCutRequest.
struct StlRegionAssignment
{
    std::string planeName;
    std::string subregionName;
    std::string parentRegion;
};

struct StlCutRequest
{
    std::vector<StlCutPlane> planes;
    // Legacy tolerance retained until the numerical policy is split into
    // separately named welding, classification and intersection tolerances.
    double tolerance{1.0e-8};
    bool generateCaps{true};
    // Matches the Python generic cutter request contract.
    std::string sourceVertexPolicy{"preserve"};
    bool regenerateCoincidentCaps{false};

    void Validate() const;
};
void SetStlCutRegionAssignments(StlCutRequest&, const std::vector<StlRegionAssignment>&);
std::vector<StlRegionAssignment> GetStlCutRegionAssignments(const StlCutRequest&);
// New JSON nests boundary semantics in each plane; the former parallel array remains readable.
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

struct StlCutBoundaryVertex;

struct StlCutVertexOrigin
{
    std::string kind;
    std::optional<std::pair<std::size_t, std::size_t>> sourceOccurrence;
    std::optional<std::size_t> sourceEdgeId;
    std::optional<std::size_t> intersectedEdgeId;
    std::optional<std::string> planeName;
    std::vector<StlCutBoundaryVertex> parents;
};

struct StlCutBoundaryVertex
{
    std::size_t vertexId{0};
    std::array<double, 3> point{};
    std::vector<StlCutVertexOrigin> origins;
};

struct StlCutPlaneResult
{
    std::vector<std::array<double, 3>> boundaryLoop;
    std::vector<std::size_t> boundaryVertexIds;
    std::vector<std::size_t> boundaryEdgeIds;
    std::vector<StlCutBoundaryVertex> boundaryVertexProvenance;
    StlMesh cap;
    bool capReusedFromSource{false};
};

struct StlCutSourceEdgeRecord
{
    std::size_t edgeId{0};
    std::array<std::size_t, 2> vertexIds{};
};

struct StlCutResult
{
    StlMesh wall;
    std::map<std::string, StlCutPlaneResult> planeResults;
    StlMesh closedSurface;
    StlSurfaceTopologyReport topology;
    std::size_t removedDegenerateTriangleCount{0};
    std::size_t weldedVertexCount{0};
    std::size_t sourceEdgeCount{0};
    std::vector<StlCutSourceEdgeRecord> sourceEdgeRecords;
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

// Compatibility entry point. All plane counts are handled by the same
// generic PlaneSet kernel; this function does not contain a separate cutter.
StlCutResult CutStlSurfaceByPlanes(
    const StlMesh& source,
    const StlCutRequest& request);

// Canonical C++ execution entry point for every case adapter, regardless
// of whether the request contains two, three, four, or more planes. Case code
// supplies only geometry-specific plane data and region assignments; plane
// count is request data, never an algorithm-selection decision. This function
// validates the request, executes the sole PlaneSet kernel, and enforces the
// closed-fluid shell contract whenever end caps are requested.
StlCutResult ExecuteStlCutRequest(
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

// Compatibility entry point only. Execute delegates directly to
// PlaneSetStlCutter; it is not a separate two-plane geometry algorithm.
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

// Compatibility adapter for callers that still provide inlet/outlet options.
// The implementation delegates to PlaneSetStlCutter, the sole clipping kernel.
StlSurfaceCutResult CutStlSurfaceBetweenPlanes(
    const StlMesh& source,
    const StlSurfaceCutOptions& options);

} // namespace ONEFLOW
