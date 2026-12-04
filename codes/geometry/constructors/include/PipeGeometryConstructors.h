#pragma once
#include "StlSurfaceSweep.h"

namespace ONEFLOW {
struct PipeBendParameters {
    double radius{0.5}, bendRadius{1.0}, inletLength{1.5}, outletLength{1.5}, angleDegrees{90.0};
    int circumferentialDivisions{48}, bendDivisions{24}, inletDivisions{12}, outletDivisions{12};
};
struct CircularPipeParameters {
    double radius{0.5}, length{3.0};
    int circumferentialDivisions{48}, axialDivisions{24};
};
StlSurfaceSweepResult BuildPipeBendSurface(const PipeBendParameters& parameters);
StlSurfaceSweepResult BuildCircularPipeSurface(const CircularPipeParameters& parameters);
} // namespace ONEFLOW
