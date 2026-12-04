#pragma once

#include "StlSurfaceSweep.h"

namespace ONEFLOW {

struct PipeBendParameters {
    double radius{0.5};
    double bendRadius{1.0};
    double inletLength{1.5};
    double outletLength{1.5};
    double angleDegrees{90.0};
    int circumferentialDivisions{48};
    int bendDivisions{24};
    int inletDivisions{12};
    int outletDivisions{12};
};

struct SBendParameters {
    double radius{0.5};
    double centerlineRadius{5.0};
    double inletLength{3.0};
    double outletLength{3.0};
    double arcAngleDegrees{30.0};
    int circumferentialDivisions{48};
    int arcDivisions{24};
    int inletDivisions{12};
    int outletDivisions{12};
};

struct CircularPipeParameters {
    double radius{0.5};
    double length{3.0};
    int circumferentialDivisions{48};
    int axialDivisions{24};
};

StlSurfaceSweepResult BuildPipeBendSurface(const PipeBendParameters& parameters);
StlSurfaceSweepResult BuildSBendSurface(const SBendParameters& parameters);
StlSurfaceSweepResult BuildCircularPipeSurface(const CircularPipeParameters& parameters);

} // namespace ONEFLOW
