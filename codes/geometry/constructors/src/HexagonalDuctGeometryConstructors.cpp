#include "HexagonalDuctGeometryConstructors.h"

#include <cmath>
#include <stdexcept>
#include <utility>
#include <vector>

namespace ONEFLOW {

void ValidateHexagonalDuctParameters(const HexagonalDuctParameters& p)
{
    if (!std::isfinite(p.length) || p.length <= 0.0 ||
        !std::isfinite(p.acrossFlats) || p.acrossFlats <= 0.0)
        throw std::invalid_argument(
            "Hexagonal duct length and across_flats must be positive and finite");
    if (p.axialDivisions < 1)
        throw std::invalid_argument(
            "Hexagonal duct requires at least one axial division");
}

StlSurfaceSweepResult BuildHexagonalDuctSurface(
    const HexagonalDuctParameters& p)
{
    ValidateHexagonalDuctParameters(p);
    constexpr double pi = 3.1415926535897932384626433832795;
    const double radius = p.acrossFlats / std::sqrt(3.0);
    std::vector<StlSweepProfilePoint> profile;
    profile.reserve(6);
    for (int i = 0; i < 6; ++i)
    {
        const double angle = pi * static_cast<double>(i) / 3.0;
        profile.push_back({radius * std::cos(angle),
                           radius * std::sin(angle)});
    }

    std::vector<StlSweepStation> stations;
    stations.reserve(static_cast<std::size_t>(p.axialDivisions + 1));
    for (int i = 0; i <= p.axialDivisions; ++i)
    {
        StlSweepStation station;
        station.center = {
            p.length * static_cast<double>(i) /
                static_cast<double>(p.axialDivisions),
            0.0, 0.0};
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
