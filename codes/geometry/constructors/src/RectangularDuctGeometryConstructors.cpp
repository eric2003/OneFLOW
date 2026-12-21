#include "RectangularDuctGeometryConstructors.h"

#include <cmath>
#include <stdexcept>
#include <utility>

namespace ONEFLOW {

void ValidateRectangularDuctParameters(const RectangularDuctParameters& p)
{
    if (!std::isfinite(p.length) || p.length <= 0.0 ||
        !std::isfinite(p.width) || p.width <= 0.0 ||
        !std::isfinite(p.height) || p.height <= 0.0)
    {
        throw std::invalid_argument(
            "Rectangular duct length, width and height must be positive and finite");
    }
    if (p.axialDivisions < 1)
        throw std::invalid_argument(
            "Rectangular duct requires at least one axial division");
}

StlSurfaceSweepResult BuildRectangularDuctSurface(
    const RectangularDuctParameters& p)
{
    ValidateRectangularDuctParameters(p);

    const std::vector<StlSweepProfilePoint> profile{
        {-0.5 * p.width, -0.5 * p.height},
        { 0.5 * p.width, -0.5 * p.height},
        { 0.5 * p.width,  0.5 * p.height},
        {-0.5 * p.width,  0.5 * p.height},
    };

    std::vector<StlSweepStation> stations;
    stations.reserve(static_cast<std::size_t>(p.axialDivisions + 1));
    for (int i = 0; i <= p.axialDivisions; ++i)
    {
        const double x = p.length * static_cast<double>(i) /
            static_cast<double>(p.axialDivisions);
        StlSweepStation station;
        station.center = {x, 0.0, 0.0};
        station.tangent = {1.0, 0.0, 0.0};
        station.normal = {0.0, 1.0, 0.0};
        station.profile = profile;
        stations.push_back(std::move(station));
    }

    StlSurfaceSweepOptions options;
    options.capStart = true;
    options.capEnd = true;
    options.sideRegion = "wall";
    options.startRegion = "inflow";
    options.endRegion = "outflow";
    return BuildStlSweptSurface(stations, options);
}

} // namespace ONEFLOW
