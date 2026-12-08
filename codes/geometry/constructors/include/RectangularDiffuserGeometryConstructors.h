#pragma once

#include "StlSurfaceSweep.h"

#include <vector>

namespace ONEFLOW {

struct RectangularDiffuserStation
{
    double x{0.0};
    double yMin{0.0};
    double yMax{0.0};
    double zMin{0.0};
    double zMax{0.0};
    int divisionsToNext{1};
};

struct RectangularDiffuserParameters
{
    std::vector<RectangularDiffuserStation> stations;
};

// Validate and linearly interpolate the configured rectangular sections.
void ValidateRectangularDiffuserParameters(
    const RectangularDiffuserParameters& parameters);

double ComputeRectangularDiffuserAnalyticVolume(
    const RectangularDiffuserParameters& parameters);

std::vector<RectangularDiffuserStation> InterpolateRectangularDiffuserStations(
    const RectangularDiffuserParameters& parameters);

// Build the closed shell through the shared variable-section sweep kernel.
// triangleRegions contains wall/inflow/outflow; wall side patches are
// recoverable from the deterministic profile-edge ordering.
StlSurfaceSweepResult BuildRectangularDiffuserSurface(
    const RectangularDiffuserParameters& parameters);

} // namespace ONEFLOW
