#pragma once

#include "StlSurfaceSweep.h"

namespace ONEFLOW {

struct RectangularDuctParameters
{
    double length{4.0};
    double width{1.0};
    double height{0.8};
    int axialDivisions{16};
};

// Validate the typed parameter contract shared by STL and OCC producers.
void ValidateRectangularDuctParameters(
    const RectangularDuctParameters& parameters);

// Build a closed fluid-domain shell with named wall/inflow/outflow regions.
// The implementation deliberately delegates all triangulation to the shared
// variable-section sweep kernel.
StlSurfaceSweepResult BuildRectangularDuctSurface(
    const RectangularDuctParameters& parameters);

} // namespace ONEFLOW
