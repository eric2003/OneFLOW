#pragma once

#include "StlSurfaceSweep.h"

namespace ONEFLOW {

struct HexagonalDuctParameters
{
    double length{4.0};
    double acrossFlats{1.0};
    int axialDivisions{16};
};

void ValidateHexagonalDuctParameters(
    const HexagonalDuctParameters& parameters);

// Build a closed regular-hexagonal duct shell with named wall/inflow/outflow
// regions using the common polygonal swept-surface kernel.
StlSurfaceSweepResult BuildHexagonalDuctSurface(
    const HexagonalDuctParameters& parameters);

} // namespace ONEFLOW
