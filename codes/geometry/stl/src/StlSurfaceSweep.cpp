/*---------------------------------------------------------------------------*\
    OneFLOW - LargeScale Multiphysics Scientific Simulation Environment
    Copyright (C) 2017-2026 He Xin and the OneFLOW contributors.
-------------------------------------------------------------------------------
License
    This file is part of OneFLOW and is distributed under the GNU General
    Public License, version 3 or (at your option) any later version.
\*---------------------------------------------------------------------------*/

#include "StlSurfaceSweep.h"

#include <algorithm>
#include <cmath>
#include <stdexcept>
#include <utility>

namespace ONEFLOW {
namespace {

using Point = std::array<double, 3>;

Point Add(const Point& a, const Point& b)
{
    return {a[0] + b[0], a[1] + b[1], a[2] + b[2]};
}

Point Sub(const Point& a, const Point& b)
{
    return {a[0] - b[0], a[1] - b[1], a[2] - b[2]};
}

Point Mul(const Point& a, double value)
{
    return {a[0] * value, a[1] * value, a[2] * value};
}

double Dot(const Point& a, const Point& b)
{
    return a[0] * b[0] + a[1] * b[1] + a[2] * b[2];
}

Point Cross(const Point& a, const Point& b)
{
    return {
        a[1] * b[2] - a[2] * b[1],
        a[2] * b[0] - a[0] * b[2],
        a[0] * b[1] - a[1] * b[0]};
}

double Norm(const Point& point)
{
    return std::sqrt(Dot(point, point));
}

Point Unit(const Point& point, const char* label, double tolerance)
{
    const double length = Norm(point);
    if (!std::isfinite(length) || length <= tolerance)
        throw std::invalid_argument(std::string("Invalid sweep ") + label);
    return Mul(point, 1.0 / length);
}

void ValidateProfile(
    const std::vector<StlSweepProfilePoint>& profile,
    double tolerance)
{
    if (profile.size() < 3)
        throw std::invalid_argument("A sweep profile requires at least three vertices");

    double twiceArea = 0.0;
    for (std::size_t i = 0; i < profile.size(); ++i)
    {
        const auto& a = profile[i];
        const auto& b = profile[(i + 1) % profile.size()];
        if (!std::isfinite(a.u) || !std::isfinite(a.v))
            throw std::invalid_argument("Sweep profile contains a non-finite coordinate");
        twiceArea += a.u * b.v - b.u * a.v;
    }
    if (twiceArea <= tolerance)
        throw std::invalid_argument("Sweep profile must be counter-clockwise and have positive area");

    // A same-sign local turn test alone accepts star polygons. For a strictly
    // convex CCW profile, every non-edge vertex must lie strictly left of
    // every directed boundary edge.
    for (std::size_t i = 0; i < profile.size(); ++i)
    {
        const auto& a = profile[i];
        const auto& b = profile[(i + 1) % profile.size()];
        for (std::size_t j = 0; j < profile.size(); ++j)
        {
            if (j == i || j == (i + 1) % profile.size()) continue;
            const auto& point = profile[j];
            const double side =
                (b.u - a.u) * (point.v - a.v) -
                (b.v - a.v) * (point.u - a.u);
            if (side <= tolerance)
                throw std::invalid_argument(
                    "Sweep profile must be strictly convex and non-self-intersecting");
        }
    }
}

void AppendTriangle(
    StlSurfaceSweepResult& result,
    const Point& a,
    const Point& b,
    const Point& c,
    const std::string& region,
    double tolerance)
{
    const Point normal = Cross(Sub(b, a), Sub(c, a));
    const double length = Norm(normal);
    if (!std::isfinite(length) || length <= tolerance)
        throw std::invalid_argument("Sweep generated a degenerate triangle");
    StlTriangle triangle;
    triangle.vertices = {a, b, c};
    triangle.normal = Mul(normal, 1.0 / length);
    result.mesh.triangles.push_back(triangle);
    result.triangleRegions.push_back(region);
}

} // namespace

StlSurfaceSweepResult BuildStlSweptSurface(
    const std::vector<StlSweepStation>& stations,
    const StlSurfaceSweepOptions& options)
{
    if (stations.size() < 2)
        throw std::invalid_argument("A swept surface requires at least two stations");
    if (!std::isfinite(options.tolerance) || options.tolerance <= 0.0)
        throw std::invalid_argument("Sweep tolerance must be positive and finite");
    if (options.sideRegion.empty() ||
        (options.capStart && options.startRegion.empty()) ||
        (options.capEnd && options.endRegion.empty()))
        throw std::invalid_argument("Sweep region names must not be empty");

    const std::size_t profileCount = stations.front().profile.size();
    if (profileCount < 3)
        throw std::invalid_argument("A sweep profile requires at least three vertices");

    std::vector<std::vector<Point>> rings;
    rings.reserve(stations.size());
    for (const auto& station : stations)
    {
        if (station.profile.size() != profileCount)
            throw std::invalid_argument("Sweep stations must have matching profile vertex counts");
        ValidateProfile(station.profile, options.tolerance);

        for (double value : station.center)
            if (!std::isfinite(value))
                throw std::invalid_argument("Sweep station center must be finite");

        const Point tangent = Unit(station.tangent, "station tangent", options.tolerance);
        const Point projectedNormal = Sub(
            station.normal, Mul(tangent, Dot(station.normal, tangent)));
        const Point normal = Unit(
            projectedNormal, "station normal", options.tolerance);
        const Point binormal = Unit(
            Cross(tangent, normal), "station frame", options.tolerance);

        std::vector<Point> ring;
        ring.reserve(profileCount);
        for (const auto& point : station.profile)
            ring.push_back(Add(
                station.center,
                Add(Mul(normal, point.u), Mul(binormal, point.v))));
        rings.push_back(std::move(ring));
    }

    StlSurfaceSweepResult result;
    result.mesh.header = "oneflow_swept_surface";
    for (std::size_t station = 0; station + 1 < rings.size(); ++station)
    {
        for (std::size_t vertex = 0; vertex < profileCount; ++vertex)
        {
            const std::size_t next = (vertex + 1) % profileCount;
            const Point& a = rings[station][vertex];
            const Point& b = rings[station][next];
            const Point& c = rings[station + 1][next];
            const Point& d = rings[station + 1][vertex];
            AppendTriangle(result, a, b, c, options.sideRegion, options.tolerance);
            AppendTriangle(result, a, c, d, options.sideRegion, options.tolerance);
        }
    }

    if (options.capStart)
    {
        Point center{};
        for (const Point& point : rings.front()) center = Add(center, point);
        center = Mul(center, 1.0 / static_cast<double>(profileCount));
        for (std::size_t i = 0; i < profileCount; ++i)
        {
            const std::size_t next = (i + 1) % profileCount;
            AppendTriangle(
                result, center, rings.front()[next], rings.front()[i],
                options.startRegion, options.tolerance);
        }
    }
    if (options.capEnd)
    {
        Point center{};
        for (const Point& point : rings.back()) center = Add(center, point);
        center = Mul(center, 1.0 / static_cast<double>(profileCount));
        for (std::size_t i = 0; i < profileCount; ++i)
        {
            const std::size_t next = (i + 1) % profileCount;
            AppendTriangle(
                result, center, rings.back()[i], rings.back()[next],
                options.endRegion, options.tolerance);
        }
    }
    return result;
}

} // namespace ONEFLOW
