#pragma once

#include "StlMeshIO.h"

#include <algorithm>
#include <array>
#include <cmath>
#include <climits>
#include <cstddef>
#include <map>
#include <optional>
#include <set>
#include <stdexcept>
#include <string>
#include <tuple>
#include <utility>
#include <vector>

namespace ONEFLOW {

// Identity-preserving indexed primitives mirroring grid/stl_import/indexed_surface.py.
// This layer is introduced independently before the production cutter is switched
// from coordinate clipping to indexed clipping.
struct StlVertexProvenance
{
    std::string kind;
    std::optional<std::pair<std::size_t, std::size_t>> sourceOccurrence;
    std::optional<std::size_t> sourceEdgeId;
    std::optional<std::size_t> intersectedEdgeId;
    std::optional<std::string> planeName;
    std::vector<std::size_t> parentVertexIds;

    bool operator==(const StlVertexProvenance& other) const
    {
        return kind == other.kind &&
            sourceOccurrence == other.sourceOccurrence &&
            sourceEdgeId == other.sourceEdgeId &&
            intersectedEdgeId == other.intersectedEdgeId &&
            planeName == other.planeName &&
            parentVertexIds == other.parentVertexIds;
    }
};

class StlVertexRegistry
{
public:
    using Point = std::array<double, 3>;
    using Cell = std::array<long long, 3>;

    explicit StlVertexRegistry(double tolerance) : tolerance_(tolerance)
    {
        if (!std::isfinite(tolerance_) || tolerance_ <= 0.0)
            throw std::invalid_argument(
                "vertex registry tolerance must be positive and finite");
    }

    std::size_t Add(
        const Point& point,
        std::optional<StlVertexProvenance> provenance = std::nullopt)
    {
        ValidatePoint(point, "registered vertex");
        if (!origin_) origin_ = point;
        const Cell key = MakeKey(point);
        std::vector<std::pair<double, std::size_t>> matches;

        for (std::size_t id : Nearby(key))
        {
            const auto& members = members_.at(id);
            std::size_t nearCount = 0;
            for (const Point& member : members)
                if (Distance(point, member) <= tolerance_) ++nearCount;
            if (nearCount == 0) continue;
            if (nearCount != members.size())
                throw std::invalid_argument(
                    "ambiguous tolerance chain: point matches only part of a welded vertex cluster");
            matches.emplace_back(Distance(point, points_.at(id)), id);
        }

        if (matches.size() > 1)
            throw std::invalid_argument(
                "ambiguous tolerance match: point bridges distinct vertex clusters");

        if (!matches.empty())
        {
            const std::size_t id = matches.front().second;
            members_[id].push_back(point);
            buckets_[key].insert(id);
            if (provenance && std::find(
                    provenance_[id].begin(), provenance_[id].end(), *provenance)
                    == provenance_[id].end())
                provenance_[id].push_back(*provenance);
            return id;
        }

        const std::size_t id = points_.size();
        points_.push_back(point);
        members_.push_back({point});
        provenance_.push_back({});
        if (provenance) provenance_.back().push_back(*provenance);
        buckets_[key].insert(id);
        return id;
    }

    std::size_t Project(
        std::size_t id,
        const Point& point,
        std::optional<StlVertexProvenance> provenance = std::nullopt)
    {
        if (id >= points_.size())
            throw std::invalid_argument("unknown vertex ID in registry projection");
        ValidatePoint(point, "projected vertex");
        const Cell key = MakeKey(point);
        for (std::size_t other : Nearby(key))
        {
            if (other == id) continue;
            std::size_t nearCount = 0;
            for (const Point& member : members_[other])
                if (Distance(point, member) <= tolerance_) ++nearCount;
            if (nearCount != 0 && nearCount != members_[other].size())
                throw std::invalid_argument(
                    "ambiguous tolerance chain while projecting an indexed vertex");
            if (nearCount != 0)
                throw std::invalid_argument(
                    "projected vertex would collide with a different indexed vertex");
        }
        points_[id] = point;
        members_[id] = {point};
        buckets_[key].insert(id); // Old bucket entries are checked against current members.
        if (provenance && std::find(
                provenance_[id].begin(), provenance_[id].end(), *provenance)
                == provenance_[id].end())
            provenance_[id].push_back(*provenance);
        return id;
    }

    const Point& PointAt(std::size_t id) const { return points_.at(id); }
    const std::vector<Point>& Points() const noexcept { return points_; }
    const std::vector<StlVertexProvenance>& Provenance(std::size_t id) const
    { return provenance_.at(id); }
    std::size_t Size() const noexcept { return points_.size(); }
    double Tolerance() const noexcept { return tolerance_; }

private:
    static double Distance(const Point& a, const Point& b)
    {
        const double x = a[0] - b[0], y = a[1] - b[1], z = a[2] - b[2];
        return std::sqrt(x*x + y*y + z*z);
    }

    static void ValidatePoint(const Point& point, const char* label)
    {
        for (double value : point)
            if (!std::isfinite(value))
                throw std::invalid_argument(
                    std::string(label) + " must contain finite coordinates");
    }

    Cell MakeKey(const Point& point) const
    {
        if (!origin_) throw std::logic_error("vertex registry has no coordinate origin");
        Cell key{};
        for (std::size_t axis = 0; axis < 3; ++axis)
        {
            const double relative = (point[axis] - (*origin_)[axis]) / tolerance_;
            if (!std::isfinite(relative) ||
                relative < static_cast<double>(LLONG_MIN + 2) ||
                relative > static_cast<double>(LLONG_MAX - 2))
                throw std::invalid_argument(
                    "coordinate range is too large for the vertex registry tolerance");
            key[axis] = static_cast<long long>(std::floor(relative));
        }
        return key;
    }

    std::set<std::size_t> Nearby(const Cell& key) const
    {
        std::set<std::size_t> found;
        for (long long dx = -1; dx <= 1; ++dx)
        for (long long dy = -1; dy <= 1; ++dy)
        for (long long dz = -1; dz <= 1; ++dz)
        {
            const Cell neighbor{key[0] + dx, key[1] + dy, key[2] + dz};
            const auto it = buckets_.find(neighbor);
            if (it != buckets_.end())
                found.insert(it->second.begin(), it->second.end());
        }
        return found;
    }

    double tolerance_;
    std::optional<Point> origin_;
    std::map<Cell, std::set<std::size_t>> buckets_;
    std::vector<Point> points_;
    std::vector<std::vector<Point>> members_;
    std::vector<std::vector<StlVertexProvenance>> provenance_;
};

class StlIndexedSurface
{
public:
    using TriangleIds = std::array<std::size_t, 3>;
    using Edge = std::pair<std::size_t, std::size_t>;

    static StlIndexedSurface FromTriangles(
        const std::vector<StlTriangle>& triangles, double tolerance)
    {
        if (triangles.empty())
            throw std::invalid_argument("cannot index an empty STL surface");

        struct Occurrence
        {
            StlVertexRegistry::Point point;
            std::size_t triangle;
            std::size_t corner;
        };
        std::vector<Occurrence> occurrences;
        occurrences.reserve(triangles.size() * 3);
        for (std::size_t t = 0; t < triangles.size(); ++t)
            for (std::size_t c = 0; c < 3; ++c)
                occurrences.push_back({triangles[t].vertices[c], t, c});

        std::sort(occurrences.begin(), occurrences.end(),
            [](const Occurrence& a, const Occurrence& b)
            { return std::tie(a.point, a.triangle, a.corner) <
                     std::tie(b.point, b.triangle, b.corner); });

        StlIndexedSurface surface(tolerance);
        std::vector<TriangleIds> indexed(triangles.size());
        for (const Occurrence& occurrence : occurrences)
        {
            StlVertexProvenance provenance;
            provenance.kind = "source_vertex";
            provenance.sourceOccurrence = std::make_pair(
                occurrence.triangle, occurrence.corner);
            indexed[occurrence.triangle][occurrence.corner] =
                surface.registry_.Add(occurrence.point, provenance);
        }

        std::set<Edge> uniqueEdges;
        for (const TriangleIds& triangle : indexed)
            for (std::size_t i = 0; i < 3; ++i)
                uniqueEdges.insert(std::minmax(
                    triangle[i], triangle[(i + 1) % 3]));

        surface.triangles_ = std::move(indexed);
        surface.edges_.assign(uniqueEdges.begin(), uniqueEdges.end());
        for (std::size_t id = 0; id < surface.edges_.size(); ++id)
            surface.edgeIds_.emplace(surface.edges_[id], id);
        surface.sourceEdgeCount_ = surface.edges_.size();
        return surface;
    }

    std::size_t EdgeId(std::size_t first, std::size_t second)
    {
        if (first >= registry_.Size() || second >= registry_.Size() || first == second)
            throw std::invalid_argument("indexed edge endpoints must be distinct registered vertices");
        const Edge edge = std::minmax(first, second);
        const auto found = edgeIds_.find(edge);
        if (found != edgeIds_.end()) return found->second;
        const std::size_t id = edges_.size();
        edges_.push_back(edge);
        edgeIds_.emplace(edge, id);
        return id;
    }

    StlVertexRegistry& Registry() noexcept { return registry_; }
    const StlVertexRegistry& Registry() const noexcept { return registry_; }
    const std::vector<TriangleIds>& Triangles() const noexcept { return triangles_; }
    const std::vector<Edge>& Edges() const noexcept { return edges_; }
    std::size_t SourceEdgeCount() const noexcept { return sourceEdgeCount_; }

private:
    explicit StlIndexedSurface(double tolerance) : registry_(tolerance) {}

    StlVertexRegistry registry_;
    std::vector<TriangleIds> triangles_;
    std::vector<Edge> edges_;
    std::map<Edge, std::size_t> edgeIds_;
    std::size_t sourceEdgeCount_{0};
};

class StlEdgeIntersectionCache
{
public:
    std::size_t GetOrAdd(
        StlIndexedSurface& surface,
        std::size_t edgeId,
        const std::string& planeName,
        const StlVertexRegistry::Point& point)
    {
        if (planeName.empty())
            throw std::invalid_argument("intersection plane name must be non-empty");
        if (edgeId >= surface.Edges().size())
            throw std::invalid_argument("unknown indexed surface edge ID");
        const auto key = std::make_pair(edgeId, planeName);
        const auto found = vertices_.find(key);
        if (found != vertices_.end())
        {
            const auto& existing = surface.Registry().PointAt(found->second);
            const double dx = point[0] - existing[0];
            const double dy = point[1] - existing[1];
            const double dz = point[2] - existing[2];
            if (std::sqrt(dx*dx + dy*dy + dz*dz) >
                surface.Registry().Tolerance())
                throw std::invalid_argument(
                    "one edge-plane intersection produced inconsistent coordinates");
            return found->second;
        }

        const auto endpoints = surface.Edges()[edgeId];
        StlVertexProvenance provenance;
        provenance.kind = "edge_plane_intersection";
        if (edgeId < surface.SourceEdgeCount()) provenance.sourceEdgeId = edgeId;
        provenance.intersectedEdgeId = edgeId;
        provenance.planeName = planeName;
        provenance.parentVertexIds = {endpoints.first, endpoints.second};
        const std::size_t id = surface.Registry().Add(point, provenance);
        vertices_.emplace(key, id);
        return id;
    }

private:
    std::map<std::pair<std::size_t, std::string>, std::size_t> vertices_;
};

} // namespace ONEFLOW
