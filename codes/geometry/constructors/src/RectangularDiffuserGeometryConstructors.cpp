#include "RectangularDiffuserGeometryConstructors.h"

#include <cmath>
#include <stdexcept>
#include <utility>

namespace ONEFLOW {
namespace {
std::vector<StlSweepStation> SampleStations(
    const RectangularDiffuserParameters& parameters)
{
    const auto sections = InterpolateRectangularDiffuserStations(parameters);
    std::vector<StlSweepStation> result;
    result.reserve(sections.size());
    for (const auto& section : sections)
    {
        StlSweepStation station;
        station.center = {section.x, 0.0, 0.0};
        station.tangent = {1.0, 0.0, 0.0};
        station.normal = {0.0, 1.0, 0.0};
        station.profile = {
            {section.yMin, section.zMin}, {section.yMax, section.zMin},
            {section.yMax, section.zMax}, {section.yMin, section.zMax}};
        result.push_back(std::move(station));
    }
    return result;
}
} // namespace

void ValidateRectangularDiffuserParameters(
    const RectangularDiffuserParameters& p)
{
    if (p.stations.size() < 2)
        throw std::invalid_argument("A rectangular diffuser requires at least two stations");
    for (std::size_t i = 0; i < p.stations.size(); ++i)
    {
        const auto& s = p.stations[i];
        if (!std::isfinite(s.x) || !std::isfinite(s.yMin) ||
            !std::isfinite(s.yMax) || !std::isfinite(s.zMin) ||
            !std::isfinite(s.zMax) || s.yMax <= s.yMin ||
            s.zMax <= s.zMin)
            throw std::invalid_argument("Diffuser station coordinates must be finite with positive section dimensions");
        if (i && s.x <= p.stations[i - 1].x)
            throw std::invalid_argument("Diffuser station x coordinates must be strictly increasing");
        if (i + 1 < p.stations.size() && s.divisionsToNext < 1)
            throw std::invalid_argument("Diffuser divisions_to_next must be positive");
    }
}

std::vector<RectangularDiffuserStation> InterpolateRectangularDiffuserStations(
    const RectangularDiffuserParameters& parameters)
{
    ValidateRectangularDiffuserParameters(parameters);
    std::vector<RectangularDiffuserStation> result;
    for (std::size_t i = 0; i + 1 < parameters.stations.size(); ++i)
    {
        const auto& a = parameters.stations[i];
        const auto& b = parameters.stations[i + 1];
        for (int step = 0; step < a.divisionsToNext; ++step)
        {
            const double f = static_cast<double>(step) /
                static_cast<double>(a.divisionsToNext);
            const auto lerp = [f](double x, double y) { return x + f * (y - x); };
            result.push_back({
                lerp(a.x, b.x), lerp(a.yMin, b.yMin), lerp(a.yMax, b.yMax),
                lerp(a.zMin, b.zMin), lerp(a.zMax, b.zMax), 1});
        }
    }
    auto last = parameters.stations.back();
    last.divisionsToNext = 1;
    result.push_back(last);
    return result;
}

double ComputeRectangularDiffuserAnalyticVolume(
    const RectangularDiffuserParameters& parameters)
{
    ValidateRectangularDiffuserParameters(parameters);
    double volume = 0.0;
    for (std::size_t i = 0; i + 1 < parameters.stations.size(); ++i)
    {
        const auto& a = parameters.stations[i];
        const auto& b = parameters.stations[i + 1];
        const double dx = b.x - a.x;
        const double w0 = a.yMax - a.yMin;
        const double w1 = b.yMax - b.yMin;
        const double h0 = a.zMax - a.zMin;
        const double h1 = b.zMax - b.zMin;
        const double dw = w1 - w0;
        const double dh = h1 - h0;
        volume += dx * (w0 * h0 + (w0 * dh + h0 * dw) / 2.0 + dw * dh / 3.0);
    }
    return volume;
}

StlSurfaceSweepResult BuildRectangularDiffuserSurface(
    const RectangularDiffuserParameters& parameters)
{
    ValidateRectangularDiffuserParameters(parameters);
    StlSurfaceSweepOptions options;
    options.capStart = true;
    options.capEnd = true;
    options.sideRegion = "wall";
    options.startRegion = "inflow";
    options.endRegion = "outflow";
    return BuildStlSweptSurface(SampleStations(parameters), options);
}

} // namespace ONEFLOW
