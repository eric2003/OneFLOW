#pragma once

#include "GmshMeshReader.h"
#include "StlMeshIO.h"
#include "StlSurfaceRegionManifest.h"

#include <map>
#include <string>
#include <vector>

namespace ONEFLOW {

using TriangleRegionAssignments = std::map<std::size_t, std::string>;

// Map classified MSH surface entities to source STL regions by quantized,
// orientation-independent triangle coordinates. Requires exact coverage.
std::map<std::string, std::vector<long long>> MapClassifiedSurfaceRegions(
    const StlMesh& source,
    const TriangleRegionAssignments& assignments,
    const GmshMesh& classified,
    double coordinateTolerance = 1.0e-7);

TriangleRegionAssignments BuildTriangleRegionAssignments(
    const StlMesh& source,
    const StlSurfaceRegionManifest& manifest,
    double coordinateTolerance = 1.0e-7);

} // namespace ONEFLOW
