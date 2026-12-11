#pragma once

#include "StlMeshIO.h"

#include <array>
#include <cstddef>
#include <cstdint>
#include <map>

namespace ONEFLOW {

// Numerical policy for diagnostics only. Inspection never modifies the mesh.
struct StlMeshInspectionOptions
{
    double areaTolerance{0.0};
    double normalMagnitudeTolerance{1.0e-6};
    double normalAlignmentCosine{0.999};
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
};

// Reports file/facet geometry diagnostics only. It does not weld vertices,
// inspect manifold topology, detect self-intersections, or certify CFD readiness.
StlMeshInspectionReport InspectStlMesh(
    const StlMesh& mesh,
    const StlMeshInspectionOptions& options = {});

} // namespace ONEFLOW
