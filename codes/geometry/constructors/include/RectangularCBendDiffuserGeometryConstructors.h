#pragma once
#include "StlSurfaceSweep.h"
#include <vector>
namespace ONEFLOW {
struct RectangularCBendSectionStation { double arcLength{0.0}; double width{0.0}; double height{0.0}; };
struct RectangularCBendDiffuserParameters {
 double centerlineRadius{0.382};
 std::vector<double> arcAnglesDegrees{22.5,22.5,22.5,22.5};
 std::vector<RectangularCBendSectionStation> sectionStations;
 int arcDivisionsPerSegment{8};
};
void ValidateRectangularCBendDiffuserParameters(const RectangularCBendDiffuserParameters&);
double ComputeRectangularCBendDiffuserAnalyticVolume(const RectangularCBendDiffuserParameters&);
std::vector<StlSweepStation> BuildRectangularCBendDiffuserStations(const RectangularCBendDiffuserParameters&);
StlSurfaceSweepResult BuildRectangularCBendDiffuserSurface(const RectangularCBendDiffuserParameters&);
}
