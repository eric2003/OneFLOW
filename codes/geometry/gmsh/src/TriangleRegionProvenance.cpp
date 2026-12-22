#include "TriangleRegionProvenance.h"

#include <algorithm>
#include <cmath>
#include <limits>
#include <set>
#include <stdexcept>
#include <tuple>

namespace ONEFLOW {
namespace {
using VertexKey = std::array<long long, 3>;
using TriangleKey = std::array<VertexKey, 3>;

TriangleKey Key(const std::array<std::array<double, 3>, 3>& points, double tolerance)
{
    TriangleKey key{};
    for (std::size_t vertex = 0; vertex < 3; ++vertex) {
        for (std::size_t axis = 0; axis < 3; ++axis) {
            const double value = points[vertex][axis];
            if (!std::isfinite(value)) throw std::invalid_argument("triangle coordinate is not finite");
            const double quantized = std::round(value / tolerance);
            if (quantized < static_cast<double>(std::numeric_limits<long long>::min()) ||
                quantized > static_cast<double>(std::numeric_limits<long long>::max()))
                throw std::invalid_argument("triangle coordinate exceeds provenance key range");
            key[vertex][axis] = static_cast<long long>(quantized);
        }
    }
    std::sort(key.begin(), key.end());
    return key;
}
}

TriangleRegionAssignments BuildTriangleRegionAssignments(
    const StlMesh& source, const StlSurfaceRegionManifest& manifest,
    double coordinateTolerance)
{
    if (!std::isfinite(coordinateTolerance) || coordinateTolerance <= 0.0)
        throw std::invalid_argument("provenance coordinate tolerance must be positive and finite");
    std::map<TriangleKey, std::size_t> sourceIndices;
    for (std::size_t i = 0; i < source.triangles.size(); ++i)
        if (!sourceIndices.emplace(Key(source.triangles[i].vertices, coordinateTolerance), i).second)
            throw std::invalid_argument("duplicate source triangle geometry is ambiguous");
    TriangleRegionAssignments assignments;
    for (const auto& region : manifest.regions) {
        const StlMesh patch = StlMeshReader::Read(region.second.file.string());
        for (const StlTriangle& triangle : patch.triangles) {
            const auto found = sourceIndices.find(Key(triangle.vertices, coordinateTolerance));
            if (found == sourceIndices.end())
                throw std::runtime_error("region STL contains a triangle absent from the closed source shell");
            if (!assignments.emplace(found->second, region.first).second)
                throw std::runtime_error("source triangle is assigned to multiple manifest regions");
        }
    }
    if (assignments.size() != source.triangles.size())
        throw std::runtime_error("region manifest does not partition the closed source shell exactly");
    return assignments;
}

std::map<std::string, std::vector<long long>> MapClassifiedSurfaceRegions(
    const StlMesh& source, const TriangleRegionAssignments& assignments,
    const GmshMesh& classified, double coordinateTolerance)
{
    if (!std::isfinite(coordinateTolerance) || coordinateTolerance <= 0.0)
        throw std::invalid_argument("provenance coordinate tolerance must be positive and finite");
    if (assignments.size() != source.triangles.size())
        throw std::invalid_argument("source region assignments must cover every STL triangle exactly once");
    std::map<TriangleKey, std::pair<std::size_t, std::string>> sourceByKey;
    for (std::size_t i = 0; i < source.triangles.size(); ++i) {
        const auto assignment = assignments.find(i);
        if (assignment == assignments.end() || assignment->second.empty())
            throw std::invalid_argument("source triangle has no semantic region assignment");
        if (!sourceByKey.emplace(Key(source.triangles[i].vertices, coordinateTolerance),
                                 std::make_pair(i, assignment->second)).second)
            throw std::invalid_argument("duplicate source triangle geometry is ambiguous");
    }
    std::map<std::string, std::vector<long long>> result;
    std::set<std::size_t> seen;
    std::map<std::pair<int, long long>, std::set<std::string>> entityRegions;
    for (const auto& element : classified.elements) {
        if (element.entityDimension != 2) continue;
        if (element.type != 2 || element.nodeTags.size() != 3)
            throw std::runtime_error("classified surface contains a non-TRI_3 element");
        std::array<std::array<double, 3>, 3> points{};
        for (std::size_t i = 0; i < 3; ++i) {
            const auto node = classified.nodeTagToIndex.find(element.nodeTags[i]);
            if (node == classified.nodeTagToIndex.end()) throw std::runtime_error("classified triangle references a missing node");
            points[i] = classified.nodes.at(node->second).coordinates;
        }
        const auto sourceTriangle = sourceByKey.find(Key(points, coordinateTolerance));
        if (sourceTriangle == sourceByKey.end()) throw std::runtime_error("classified triangle has no source provenance");
        if (!seen.insert(sourceTriangle->second.first).second)
            throw std::runtime_error("source triangle appears in multiple classified entities");
        entityRegions[{2, element.entityTag}].insert(sourceTriangle->second.second);
    }
    if (seen.size() != source.triangles.size()) throw std::runtime_error("classified triangles do not cover the source shell exactly");
    for (const auto& entity : entityRegions) {
        if (entity.second.size() != 1) throw std::runtime_error("classified surface mixes semantic regions");
        result[*entity.second.begin()].push_back(entity.first.second);
    }
    for (const auto& assignment : assignments) result.try_emplace(assignment.second);
    for (const auto& region : result)
        if (region.second.empty()) throw std::runtime_error("classified region has no surface entities: " + region.first);
    return result;
}
} // namespace ONEFLOW
