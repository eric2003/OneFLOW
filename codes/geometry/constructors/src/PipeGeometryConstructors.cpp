#include "PipeGeometryConstructors.h"

#include <cmath>
#include <stdexcept>

namespace ONEFLOW {
namespace {

constexpr double Pi = 3.14159265358979323846;
using Vector = std::array<double, 3>;

void ValidateCircle(double radius, int divisions)
{
    if (!std::isfinite(radius) || radius <= 0.0)
        throw std::invalid_argument("Pipe radius must be positive and finite");
    if (divisions < 8)
        throw std::invalid_argument(
            "A circular pipe requires at least 8 circumferential divisions");
}

StlSweepStation MakeStation(
    const Vector& center,
    const Vector& tangent,
    const Vector& normal,
    double radius,
    int divisions)
{
    StlSweepStation station;
    station.center = center;
    station.tangent = tangent;
    station.normal = normal;
    station.profile.reserve(static_cast<std::size_t>(divisions));
    for (int i = 0; i < divisions; ++i)
    {
        const double angle = 2.0 * Pi * static_cast<double>(i) / divisions;
        station.profile.push_back(
            {radius * std::cos(angle), radius * std::sin(angle)});
    }
    return station;
}

StlSurfaceSweepOptions PipeOptions()
{
    StlSurfaceSweepOptions options;
    options.capStart = true;
    options.capEnd = true;
    options.sideRegion = "wall";
    options.startRegion = "inflow";
    options.endRegion = "outflow";
    return options;
}

} // namespace

StlSurfaceSweepResult BuildPipeBendSurface(const PipeBendParameters& p)
{
    ValidateCircle(p.radius, p.circumferentialDivisions);
    if (!std::isfinite(p.bendRadius) || p.bendRadius <= p.radius ||
        !std::isfinite(p.inletLength) || p.inletLength <= 0.0 ||
        !std::isfinite(p.outletLength) || p.outletLength <= 0.0 ||
        !std::isfinite(p.angleDegrees) || p.angleDegrees <= 0.0 ||
        p.angleDegrees > 180.0)
    {
        throw std::invalid_argument(
            "Pipe bend requires bend_radius > radius, positive straight lengths "
            "and angle in (0,180]");
    }
    if (p.bendDivisions < 2 || p.inletDivisions < 1 || p.outletDivisions < 1)
        throw std::invalid_argument("Pipe bend station divisions are insufficient");

    const double theta = p.angleDegrees * Pi / 180.0;
    std::vector<StlSweepStation> stations;
    stations.reserve(static_cast<std::size_t>(
        p.inletDivisions + p.bendDivisions + p.outletDivisions + 1));

    for (int i = 0; i <= p.inletDivisions; ++i)
    {
        const double x = -p.inletLength +
            p.inletLength * static_cast<double>(i) / p.inletDivisions;
        stations.push_back(MakeStation(
            {x, 0.0, 0.0}, {1.0, 0.0, 0.0}, {0.0, 1.0, 0.0},
            p.radius, p.circumferentialDivisions));
    }

    for (int i = 1; i <= p.bendDivisions; ++i)
    {
        const double angle = theta * static_cast<double>(i) / p.bendDivisions;
        stations.push_back(MakeStation(
            {p.bendRadius * std::sin(angle),
             p.bendRadius * (1.0 - std::cos(angle)), 0.0},
            {std::cos(angle), std::sin(angle), 0.0},
            {-std::sin(angle), std::cos(angle), 0.0},
            p.radius, p.circumferentialDivisions));
    }

    const Vector end{
        p.bendRadius * std::sin(theta),
        p.bendRadius * (1.0 - std::cos(theta)),
        0.0};
    const Vector tangent{std::cos(theta), std::sin(theta), 0.0};
    const Vector normal{-std::sin(theta), std::cos(theta), 0.0};
    for (int i = 1; i <= p.outletDivisions; ++i)
    {
        const double distance =
            p.outletLength * static_cast<double>(i) / p.outletDivisions;
        stations.push_back(MakeStation(
            {end[0] + tangent[0] * distance,
             end[1] + tangent[1] * distance,
             end[2] + tangent[2] * distance},
            tangent, normal, p.radius, p.circumferentialDivisions));
    }
    return BuildStlSweptSurface(stations, PipeOptions());
}

StlSurfaceSweepResult BuildSBendSurface(const SBendParameters& p)
{
    ValidateCircle(p.radius, p.circumferentialDivisions);
    if (!std::isfinite(p.centerlineRadius) || p.centerlineRadius <= p.radius ||
        !std::isfinite(p.inletLength) || p.inletLength <= 0.0 ||
        !std::isfinite(p.outletLength) || p.outletLength <= 0.0 ||
        !std::isfinite(p.arcAngleDegrees) || p.arcAngleDegrees <= 0.0 ||
        p.arcAngleDegrees >= 90.0)
    {
        throw std::invalid_argument(
            "S-bend requires centerline_radius > radius, positive straight lengths "
            "and arc_angle_degrees in (0,90)");
    }
    if (p.arcDivisions < 2 || p.inletDivisions < 1 || p.outletDivisions < 1)
        throw std::invalid_argument("S-bend station divisions are insufficient");

    const double angle = p.arcAngleDegrees * Pi / 180.0;
    const double firstEndX = p.centerlineRadius * std::sin(angle);
    const double firstEndY = p.centerlineRadius * (1.0 - std::cos(angle));
    const double finalX = 2.0 * firstEndX;
    const double finalY = 2.0 * firstEndY;

    std::vector<StlSweepStation> stations;
    stations.reserve(static_cast<std::size_t>(
        p.inletDivisions + 2 * p.arcDivisions + p.outletDivisions + 1));

    // Straight inlet, ending at the start of the first circular arc.
    for (int i = 0; i <= p.inletDivisions; ++i)
    {
        const double x = -p.inletLength +
            p.inletLength * static_cast<double>(i) / p.inletDivisions;
        stations.push_back(MakeStation(
            {x, 0.0, 0.0}, {1.0, 0.0, 0.0}, {0.0, 1.0, 0.0},
            p.radius, p.circumferentialDivisions));
    }

    // First arc turns the centerline by +angle.
    for (int i = 1; i <= p.arcDivisions; ++i)
    {
        const double localAngle = angle * static_cast<double>(i) / p.arcDivisions;
        stations.push_back(MakeStation(
            {p.centerlineRadius * std::sin(localAngle),
             p.centerlineRadius * (1.0 - std::cos(localAngle)), 0.0},
            {std::cos(localAngle), std::sin(localAngle), 0.0},
            {-std::sin(localAngle), std::cos(localAngle), 0.0},
            p.radius, p.circumferentialDivisions));
    }

    // Second arc has the opposite curvature and returns the outlet tangent
    // to +X. Its first station coincides with the end of the first arc.
    for (int i = 1; i <= p.arcDivisions; ++i)
    {
        const double localAngle = angle * static_cast<double>(i) / p.arcDivisions;
        const double heading = angle - localAngle;
        stations.push_back(MakeStation(
            {firstEndX + p.centerlineRadius *
                 (std::sin(angle) - std::sin(heading)),
             firstEndY + p.centerlineRadius *
                 (std::cos(heading) - std::cos(angle)),
             0.0},
            {std::cos(heading), std::sin(heading), 0.0},
            {-std::sin(heading), std::cos(heading), 0.0},
            p.radius, p.circumferentialDivisions));
    }

    // Parallel outlet extension.
    for (int i = 1; i <= p.outletDivisions; ++i)
    {
        const double distance =
            p.outletLength * static_cast<double>(i) / p.outletDivisions;
        stations.push_back(MakeStation(
            {finalX + distance, finalY, 0.0},
            {1.0, 0.0, 0.0}, {0.0, 1.0, 0.0},
            p.radius, p.circumferentialDivisions));
    }

    return BuildStlSweptSurface(stations, PipeOptions());
}

StlSurfaceSweepResult BuildCircularPipeSurface(const CircularPipeParameters& p)
{
    ValidateCircle(p.radius, p.circumferentialDivisions);
    if (!std::isfinite(p.length) || p.length <= 0.0)
        throw std::invalid_argument("Pipe length must be positive and finite");
    if (p.axialDivisions < 1)
        throw std::invalid_argument("Circular pipe requires at least one axial division");

    std::vector<StlSweepStation> stations;
    stations.reserve(static_cast<std::size_t>(p.axialDivisions + 1));
    for (int i = 0; i <= p.axialDivisions; ++i)
    {
        const double x = p.length * static_cast<double>(i) / p.axialDivisions;
        stations.push_back(MakeStation(
            {x, 0.0, 0.0}, {1.0, 0.0, 0.0}, {0.0, 1.0, 0.0},
            p.radius, p.circumferentialDivisions));
    }
    return BuildStlSweptSurface(stations, PipeOptions());
}

} // namespace ONEFLOW
