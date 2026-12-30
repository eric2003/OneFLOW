#include "StlIndexedPolygonClip.h"

#include <gtest/gtest.h>

#include <algorithm>
#include <cmath>
#include <array>
#include <set>
#include <vector>

namespace {

ONEFLOW::StlTriangle MakeTriangle(
    const std::array<double, 3>& a,
    const std::array<double, 3>& b,
    const std::array<double, 3>& c)
{
    ONEFLOW::StlTriangle triangle;
    triangle.vertices = {{a, b, c}};
    return triangle;
}

} // namespace

TEST(StlIndexedPolygonClipTest, AdjacentFacetsReuseTheSharedEdgePlaneIntersection)
{
    const std::vector<ONEFLOW::StlTriangle> triangles{
        MakeTriangle({0,0,0}, {1,0,0}, {1,1,0}),
        MakeTriangle({0,0,0}, {1,1,0}, {0,1,0})};
    auto surface = ONEFLOW::StlIndexedSurface::FromTriangles(triangles, 1.0e-10);
    ONEFLOW::StlEdgeIntersectionCache cache;
    const auto& ids = surface.Triangles();

    const auto first = ONEFLOW::ClipStlIndexedPolygon(
        {ids[0][0], ids[0][1], ids[0][2]}, surface,
        {0.5,0,0}, {1,0,0}, "x_cut", true, 1.0e-10, cache);
    const auto second = ONEFLOW::ClipStlIndexedPolygon(
        {ids[1][0], ids[1][1], ids[1][2]}, surface,
        {0.5,0,0}, {1,0,0}, "x_cut", true, 1.0e-10, cache);

    std::vector<std::size_t> shared;
    for (std::size_t a : first)
        if (std::find(second.begin(), second.end(), a) != second.end())
            shared.push_back(a);

    bool foundDiagonalIntersection = false;
    for (std::size_t id : shared)
    {
        const auto& point = surface.Registry().PointAt(id);
        if (std::abs(point[0] - 0.5) < 1.0e-12 &&
            std::abs(point[1] - 0.5) < 1.0e-12)
            foundDiagonalIntersection = true;
    }
    EXPECT_TRUE(foundDiagonalIntersection);
}

TEST(StlIndexedPolygonClipTest, PreservePolicyDoesNotMoveSourceVertexInToleranceBand)
{
    const std::vector<ONEFLOW::StlTriangle> triangles{
        MakeTriangle({0.0005,0,0}, {-1,0,0}, {1,1,0})};
    auto surface = ONEFLOW::StlIndexedSurface::FromTriangles(triangles, 1.0e-9);
    const auto ids = surface.Triangles().front();
    const std::set<std::size_t> source(ids.begin(), ids.end());
    ONEFLOW::StlEdgeIntersectionCache cache;

    const auto clipped = ONEFLOW::ClipStlIndexedPolygon(
        {ids[0], ids[1], ids[2]}, surface,
        {0,0,0}, {1,0,0}, "zero_inset", true, 1.0e-3,
        cache, &source, ONEFLOW::StlIndexedSourceVertexPolicy::Preserve);
    ASSERT_FALSE(clipped.empty());
    EXPECT_DOUBLE_EQ(surface.Registry().PointAt(ids[0])[0], 0.0005);
}

TEST(StlIndexedPolygonClipTest, SnapPolicyProjectsSourceVertexWithoutChangingItsId)
{
    const std::vector<ONEFLOW::StlTriangle> triangles{
        MakeTriangle({0.0005,0,0}, {-1,0,0}, {1,1,0})};
    auto surface = ONEFLOW::StlIndexedSurface::FromTriangles(triangles, 1.0e-9);
    const auto ids = surface.Triangles().front();
    const std::set<std::size_t> source(ids.begin(), ids.end());
    ONEFLOW::StlEdgeIntersectionCache cache;

    const auto clipped = ONEFLOW::ClipStlIndexedPolygon(
        {ids[0], ids[1], ids[2]}, surface,
        {0,0,0}, {1,0,0}, "snap_zero_inset", true, 1.0e-3,
        cache, &source, ONEFLOW::StlIndexedSourceVertexPolicy::Snap);
    ASSERT_FALSE(clipped.empty());
    EXPECT_EQ(clipped.front(), ids[0]);
    EXPECT_DOUBLE_EQ(surface.Registry().PointAt(ids[0])[0], 0.0);
    ASSERT_EQ(surface.Registry().Provenance(ids[0]).size(), 2u);
    EXPECT_EQ(surface.Registry().Provenance(ids[0]).back().kind, "plane_projection");
}

TEST(StlIndexedPolygonClipTest, PlaneThroughExistingVertexReusesItsCanonicalId)
{
    const std::vector<ONEFLOW::StlTriangle> triangles{
        MakeTriangle({0,0,0}, {-1,0,0}, {1,1,0})};
    auto surface = ONEFLOW::StlIndexedSurface::FromTriangles(triangles, 1.0e-10);
    const auto ids = surface.Triangles().front();
    ONEFLOW::StlEdgeIntersectionCache cache;

    const auto clipped = ONEFLOW::ClipStlIndexedPolygon(
        {ids[0], ids[1], ids[2]}, surface,
        {0,0,0}, {1,0,0}, "through_vertex", true, 1.0e-10, cache);

    ASSERT_EQ(clipped.size(), 3u);
    EXPECT_NE(std::find(clipped.begin(), clipped.end(), ids[0]), clipped.end());
    // One additional vertex is expected on the opposite edge crossing;
    // the existing on-plane source vertex itself must not be duplicated.
    EXPECT_EQ(surface.Registry().Size(), 4u);
}

TEST(StlIndexedPolygonClipTest, PlaneCoincidentWithSourceEdgeDoesNotCreateNewVertices)
{
    const std::vector<ONEFLOW::StlTriangle> triangles{
        MakeTriangle({0,0,0}, {0,1,0}, {1,0.5,0})};
    auto surface = ONEFLOW::StlIndexedSurface::FromTriangles(triangles, 1.0e-10);
    const auto ids = surface.Triangles().front();
    ONEFLOW::StlEdgeIntersectionCache cache;

    const auto clipped = ONEFLOW::ClipStlIndexedPolygon(
        {ids[0], ids[1], ids[2]}, surface,
        {0,0,0}, {1,0,0}, "coincident_edge", false, 1.0e-10, cache);

    ASSERT_EQ(clipped.size(), 2u);
    EXPECT_EQ(surface.Registry().Size(), 3u);
    EXPECT_TRUE(std::find(clipped.begin(), clipped.end(), ids[0]) != clipped.end());
    EXPECT_TRUE(std::find(clipped.begin(), clipped.end(), ids[1]) != clipped.end());
}

TEST(StlIndexedPolygonClipTest, KeepNegativeUsesTheSameCanonicalIntersectionCache)
{
    const std::vector<ONEFLOW::StlTriangle> triangles{
        MakeTriangle({-1,0,0}, {1,0,0}, {1,1,0}),
        MakeTriangle({-1,0,0}, {1,1,0}, {-1,1,0})};
    auto surface = ONEFLOW::StlIndexedSurface::FromTriangles(triangles, 1.0e-10);
    ONEFLOW::StlEdgeIntersectionCache cache;
    const auto ids = surface.Triangles();

    const auto first = ONEFLOW::ClipStlIndexedPolygon(
        {ids[0][0], ids[0][1], ids[0][2]}, surface,
        {0,0,0}, {1,0,0}, "negative_half_space", false, 1.0e-10, cache);
    const auto second = ONEFLOW::ClipStlIndexedPolygon(
        {ids[1][0], ids[1][1], ids[1][2]}, surface,
        {0,0,0}, {1,0,0}, "negative_half_space", false, 1.0e-10, cache);

    std::vector<std::size_t> shared;
    for (std::size_t id : first)
        if (std::find(second.begin(), second.end(), id) != second.end())
            shared.push_back(id);
    bool foundSharedIntersection = false;
    for (std::size_t id : shared)
    {
        const auto& point = surface.Registry().PointAt(id);
        if (std::abs(point[0]) < 1.0e-12 && std::abs(point[1]-0.5) < 1.0e-12)
            foundSharedIntersection = true;
    }
    EXPECT_TRUE(foundSharedIntersection);
}

