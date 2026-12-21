#pragma once

#include "StlMeshIO.h"
#include "StlSurfaceTopology.h"

#include <array>
#include <cstddef>
#include <cstdint>
#include <map>
#include <string>

namespace ONEFLOW {

// Numerical policy for diagnostics only. Inspection never modifies the mesh.
struct StlMeshInspectionOptions
{
    double areaTolerance{0.0};
    double normalMagnitudeTolerance{1.0e-6};
    double normalAlignmentCosine{0.999};
    double topologyWeldTolerance{1.0e-9};
};

struct StlMeshInspectionReport
{
    std::size_t triangleCount{0};
    bool hasBounds{false};
    std::array<double, 3> minimum{};
    std::array<double, 3> maximum{};
    double surfaceArea{0.0};
    std::size_t degenerateTriangleCount{0};
    std::size_t zeroNormalCount{0};
    std::size_t nonUnitNormalCount{0};
    std::size_t normalWindingMismatchCount{0};
    std::size_t nonzeroAttributeFacetCount{0};
    std::map<std::uint16_t, std::size_t> attributeValueCounts;

    // Geometry inspection remains useful even if topology analysis cannot run.
    bool topologyEvaluated{false};
    std::string topologyError;
    StlSurfaceTopologyReport topology;
};

// Reports file/facet geometry diagnostics and, independently, welded surface
// topology. The input mesh is never modified. Topology failure is reported
// without discarding the facet metrics. Neither report certifies CFD readiness.
StlMeshInspectionReport InspectStlMesh(
    const StlMesh& mesh,
    const StlMeshInspectionOptions& options = {});

} // namespace ONEFLOW
