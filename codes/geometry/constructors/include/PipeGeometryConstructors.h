#pragma once

#include <array>
#include <vector>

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

// Shared geometric frame used by STL sweeps and native OCC route construction.
struct PipeCenterlineStation {
    std::array<double, 3> center{};
    std::array<double, 3> tangent{};
    std::array<double, 3> normal{};
};

struct CircularPipeParameters {
    double radius{0.5};
    double length{3.0};
    int circumferentialDivisions{48};
    int axialDivisions{24};
};

// Parameter contract shared with the straight circular diffuser Python reference.
struct VariableSectionPipeParameters
{
    double inletDiameter{1.0};
    double outletDiameter{2.0};
    double inletLength{2.0};
    double diffuserLength{4.0};
    double outletLength{2.0};
    int inletDivisions{8};
    int diffuserDivisions{32};
    int outletDivisions{8};
    int circumferentialDivisions{48};
};

struct VariableSectionPipeStation
{
    double x{0.0};
    double radius{0.5};
};

StlSurfaceSweepResult BuildPipeBendSurface(const PipeBendParameters& parameters);
std::vector<PipeCenterlineStation> BuildSBendCenterline(const SBendParameters& parameters);
StlSurfaceSweepResult BuildSBendSurface(const SBendParameters& parameters);
StlSurfaceSweepResult BuildCircularPipeSurface(const CircularPipeParameters& parameters);

void ValidateVariableSectionPipeParameters(
    const VariableSectionPipeParameters& parameters);
std::vector<VariableSectionPipeStation> InterpolateVariableSectionPipeStations(
    const VariableSectionPipeParameters& parameters);
double ComputeVariableSectionPipeAnalyticVolume(
    const VariableSectionPipeParameters& parameters);
StlSurfaceSweepResult BuildVariableSectionPipeSurface(
    const VariableSectionPipeParameters& parameters);

} // namespace ONEFLOW
