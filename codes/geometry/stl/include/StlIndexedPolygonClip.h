#pragma once

#include "StlIndexedSurface.h"

#include <algorithm>
#include <cmath>
#include <set>
#include <stdexcept>
#include <string>
#include <vector>

namespace ONEFLOW {

enum class StlIndexedSourceVertexPolicy
{
    Preserve,
    Snap
};

inline std::array<double, 3> StlProjectToPlane(
    const std::array<double, 3>& point,
    const std::array<double, 3>& origin,
    const std::array<double, 3>& unitNormal)
{
    const std::array<double, 3> delta{
        point[0] - origin[0], point[1] - origin[1], point[2] - origin[2]};
    const double distance = delta[0] * unitNormal[0] +
        delta[1] * unitNormal[1] + delta[2] * unitNormal[2];
    return {point[0] - distance * unitNormal[0],
            point[1] - distance * unitNormal[1],
            point[2] - distance * unitNormal[2]};
}

// Sutherland-Hodgman clipping over canonical vertex IDs. The plane normal
// must be unit length, matching the Python _clip_polygon_ids contract.
inline std::vector<std::size_t> ClipStlIndexedPolygon(
    const std::vector<std::size_t>& polygon,
    StlIndexedSurface& surface,
    const std::array<double, 3>& origin,
    const std::array<double, 3>& unitNormal,
    const std::string& planeName,
    bool keepPositive,
    double tolerance,
    StlEdgeIntersectionCache& intersectionCache,
    const std::set<std::size_t>* sourceVertexIds = nullptr,
    StlIndexedSourceVertexPolicy sourcePolicy =
        StlIndexedSourceVertexPolicy::Preserve)
{
    if (polygon.empty()) return {};
    if (planeName.empty())
        throw std::invalid_argument("indexed clipping plane name must be non-empty");
    if (!std::isfinite(tolerance) || tolerance <= 0.0)
        throw std::invalid_argument("indexed clipping tolerance must be positive and finite");
    double normalSquared = 0.0;
    for (std::size_t axis = 0; axis < 3; ++axis)
    {
        if (!std::isfinite(origin[axis]) || !std::isfinite(unitNormal[axis]))
            throw std::invalid_argument("indexed clipping plane must be finite");
        normalSquared += unitNormal[axis] * unitNormal[axis];
    }
    if (std::abs(normalSquared - 1.0) > 1.0e-10)
        throw std::invalid_argument("indexed clipping plane normal must be unit length");

    auto& registry = surface.Registry();
    auto signedDistance = [&](std::size_t id)
    {
        const auto& point = registry.PointAt(id);
        return (point[0] - origin[0]) * unitNormal[0] +
            (point[1] - origin[1]) * unitNormal[1] +
            (point[2] - origin[2]) * unitNormal[2];
    };
    auto inside = [&](double distance)
    {
        return keepPositive ? distance >= -tolerance : distance <= tolerance;
    };
    auto retained = [&](std::size_t id, double distance)
    {
        const bool isSource = sourceVertexIds == nullptr ||
            sourceVertexIds->count(id) != 0;
        if (sourcePolicy == StlIndexedSourceVertexPolicy::Snap &&
            isSource && std::abs(distance) <= tolerance)
        {
            const auto projected = StlProjectToPlane(
                registry.PointAt(id), origin, unitNormal);
            StlVertexProvenance provenance;
            provenance.kind = "plane_projection";
            provenance.planeName = planeName;
            surface.Registry().Project(id, projected, provenance);
        }
        else if (!isSource && std::abs(distance) <= tolerance)
        {
            const auto projected = StlProjectToPlane(
                registry.PointAt(id), origin, unitNormal);
            StlVertexProvenance provenance;
            provenance.kind = "plane_projection";
            provenance.planeName = planeName;
            surface.Registry().Project(id, projected, provenance);
        }
        return id;
    };

    std::vector<std::size_t> output;
    std::size_t previousId = polygon.back();
    double previousDistance = signedDistance(previousId);
    bool previousInside = inside(previousDistance);

    for (std::size_t currentId : polygon)
    {
        const double currentDistance = signedDistance(currentId);
        const bool currentInside = inside(currentDistance);
        if (currentInside != previousInside)
        {
            std::size_t intersectionId;
            if (std::abs(previousDistance) <= tolerance)
            {
                intersectionId = retained(previousId, previousDistance);
            }
            else if (std::abs(currentDistance) <= tolerance)
            {
                intersectionId = retained(currentId, currentDistance);
            }
            else
            {
                const std::size_t edgeId = surface.EdgeId(previousId, currentId);
                const auto endpoints = surface.Edges().at(edgeId);
                const auto& first = registry.PointAt(endpoints.first);
                const auto& second = registry.PointAt(endpoints.second);
                const double firstDistance = signedDistance(endpoints.first);
                const double secondDistance = signedDistance(endpoints.second);
                const double denominator = firstDistance - secondDistance;
                if (std::abs(denominator) <= 1.0e-30)
                    throw std::runtime_error(
                        "unstable indexed triangle-plane intersection");
                const double fraction = firstDistance / denominator;
                std::array<double, 3> point{};
                for (std::size_t axis = 0; axis < 3; ++axis)
                    point[axis] = first[axis] +
                        fraction * (second[axis] - first[axis]);
                point = StlProjectToPlane(point, origin, unitNormal);
                intersectionId = intersectionCache.GetOrAdd(
                    surface, edgeId, planeName, point);
            }
            output.push_back(intersectionId);
        }
        if (currentInside)
            output.push_back(retained(currentId, currentDistance));

        previousId = currentId;
        previousDistance = currentDistance;
        previousInside = currentInside;
    }

    std::vector<std::size_t> cleaned;
    cleaned.reserve(output.size());
    for (std::size_t id : output)
        if (cleaned.empty() || cleaned.back() != id)
            cleaned.push_back(id);
    if (cleaned.size() > 1 && cleaned.front() == cleaned.back())
        cleaned.pop_back();
    return cleaned;
}

} // namespace ONEFLOW
