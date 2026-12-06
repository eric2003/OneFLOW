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

std::vector<PipeCenterlineStation> BuildSBendCenterline(const SBendParameters& p)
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

    std::vector<PipeCenterlineStation> stations;
    stations.reserve(static_cast<std::size_t>(
        p.inletDivisions + 2 * p.arcDivisions + p.outletDivisions + 1));

    for (int i = 0; i <= p.inletDivisions; ++i)
    {
        const double x = -p.inletLength +
            p.inletLength * static_cast<double>(i) / p.inletDivisions;
        stations.push_back({
            {x, 0.0, 0.0}, {1.0, 0.0, 0.0}, {0.0, 1.0, 0.0}});
    }

    for (int i = 1; i <= p.arcDivisions; ++i)
    {
        const double localAngle = angle * static_cast<double>(i) / p.arcDivisions;
        stations.push_back({
            {p.centerlineRadius * std::sin(localAngle),
             p.centerlineRadius * (1.0 - std::cos(localAngle)), 0.0},
            {std::cos(localAngle), std::sin(localAngle), 0.0},
            {-std::sin(localAngle), std::cos(localAngle), 0.0}});
    }

    for (int i = 1; i <= p.arcDivisions; ++i)
    {
        const double localAngle = angle * static_cast<double>(i) / p.arcDivisions;
        const double heading = angle - localAngle;
        stations.push_back({
            {firstEndX + p.centerlineRadius *
                 (std::sin(angle) - std::sin(heading)),
             firstEndY + p.centerlineRadius *
                 (std::cos(heading) - std::cos(angle)),
             0.0},
            {std::cos(heading), std::sin(heading), 0.0},
            {-std::sin(heading), std::cos(heading), 0.0}});
    }

    for (int i = 1; i <= p.outletDivisions; ++i)
    {
        const double distance =
            p.outletLength * static_cast<double>(i) / p.outletDivisions;
        stations.push_back({
            {finalX + distance, finalY, 0.0},
            {1.0, 0.0, 0.0}, {0.0, 1.0, 0.0}});
    }
    return stations;
}

StlSurfaceSweepResult BuildSBendSurface(const SBendParameters& p)
{
    const auto centerline = BuildSBendCenterline(p);
    std::vector<StlSweepStation> stations;
    stations.reserve(centerline.size());
    for (const auto& station : centerline)
    {
        stations.push_back(MakeStation(
            station.center, station.tangent, station.normal,
            p.radius, p.circumferentialDivisions));
    }
    return BuildStlSweptSurface(stations, PipeOptions());
}

void ValidateVariableSectionPipeParameters(
    const VariableSectionPipeParameters& p)
{
    const double dimensions[] = {
        p.inletDiameter, p.outletDiameter,
        p.inletLength, p.diffuserLength, p.outletLength};
    for (double value : dimensions)
        if (!std::isfinite(value) || value <= 0.0)
            throw std::invalid_argument(
                "Variable-section pipe diameters and section lengths must be positive and finite");
    if (p.inletDivisions < 1 || p.diffuserDivisions < 2 ||
        p.outletDivisions < 1)
        throw std::invalid_argument(
            "Variable-section pipe requires inlet/outlet divisions >= 1 and diffuser divisions >= 2");
    if (p.circumferentialDivisions < 8)
        throw std::invalid_argument(
            "A variable-section pipe requires at least 8 circumferential divisions");
}

std::vector<VariableSectionPipeStation>
InterpolateVariableSectionPipeStations(const VariableSectionPipeParameters& p)
{
    ValidateVariableSectionPipeParameters(p);
    const double inletRadius = p.inletDiameter / 2.0;
    const double outletRadius = p.outletDiameter / 2.0;
    std::vector<VariableSectionPipeStation> stations;
    stations.reserve(static_cast<std::size_t>(
        p.inletDivisions + p.diffuserDivisions + p.outletDivisions + 1));

    // Constant-radius inlet, from -inletLength to the diffuser junction.
    for (int i = 0; i <= p.inletDivisions; ++i)
    {
        const double x = -p.inletLength +
            p.inletLength * static_cast<double>(i) / p.inletDivisions;
        stations.push_back({x, inletRadius});
    }

    // Match generate_diffuser.py: cosine radius law with zero slope at both ends.
    for (int i = 1; i <= p.diffuserDivisions; ++i)
    {
        const double x = p.diffuserLength * static_cast<double>(i) /
            p.diffuserDivisions;
        const double radius = inletRadius + (outletRadius - inletRadius) *
            (1.0 - std::cos(Pi * x / p.diffuserLength)) / 2.0;
        stations.push_back({x, radius});
    }

    // Constant-radius outlet, continuing from the diffuser end.
    for (int i = 1; i <= p.outletDivisions; ++i)
    {
        const double x = p.diffuserLength + p.outletLength *
            static_cast<double>(i) / p.outletDivisions;
        stations.push_back({x, outletRadius});
    }
    return stations;
}

double ComputeVariableSectionPipeAnalyticVolume(
    const VariableSectionPipeParameters& p)
{
    ValidateVariableSectionPipeParameters(p);
    const double r0 = p.inletDiameter / 2.0;
    const double r1 = p.outletDiameter / 2.0;
    const double mean = (r0 + r1) / 2.0;
    const double amplitude = (r1 - r0) / 2.0;
    const double transition = p.diffuserLength *
        (mean * mean + amplitude * amplitude / 2.0);
    return Pi * (r0 * r0 * p.inletLength +
        transition + r1 * r1 * p.outletLength);
}

StlSurfaceSweepResult BuildVariableSectionPipeSurface(
    const VariableSectionPipeParameters& p)
{
    const auto sections = InterpolateVariableSectionPipeStations(p);
    std::vector<StlSweepStation> stations;
    stations.reserve(sections.size());
    for (const auto& section : sections)
    {
        stations.push_back(MakeStation(
            {section.x, 0.0, 0.0}, {1.0, 0.0, 0.0}, {0.0, 1.0, 0.0},
            section.radius, p.circumferentialDivisions));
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
