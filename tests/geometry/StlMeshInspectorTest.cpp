#include "StlMeshInspector.h"

#include <gtest/gtest.h>

#include <array>
#include <limits>

#include <stdexcept>

namespace {

ONEFLOW::StlTriangle MakeTriangle()
{
    ONEFLOW::StlTriangle triangle;
    triangle.normal = {0.0, 0.0, 1.0};
    triangle.vertices = {{{0.0, 0.0, 0.0},
                          {3.0, 0.0, 0.0},
                          {0.0, 4.0, 0.0}}};
    return triangle;
}

TEST(StlMeshInspectorTest, ReportsBoundsAreaAndFacetCount)
{
    ONEFLOW::StlMesh mesh;
    mesh.triangles.push_back(MakeTriangle());

    const auto report = ONEFLOW::InspectStlMesh(mesh);
    EXPECT_EQ(report.triangleCount, 1u);
    ASSERT_TRUE(report.hasBounds);
    EXPECT_EQ(report.minimum, (std::array<double, 3>{0.0, 0.0, 0.0}));
    EXPECT_EQ(report.maximum, (std::array<double, 3>{3.0, 4.0, 0.0}));
    EXPECT_DOUBLE_EQ(report.surfaceArea, 6.0);
    EXPECT_EQ(report.degenerateTriangleCount, 0u);
    EXPECT_EQ(report.zeroNormalCount, 0u);
    EXPECT_EQ(report.nonUnitNormalCount, 0u);
    EXPECT_EQ(report.normalWindingMismatchCount, 0u);
}

TEST(StlMeshInspectorTest, ReportsDegenerateFacetAndInvalidStoredNormal)
{
    ONEFLOW::StlMesh mesh;
    auto triangle = MakeTriangle();
    triangle.normal = {0.0, 0.0, -2.0};
    triangle.attribute = 0x1234;
    mesh.triangles.push_back(triangle);

    auto degenerate = MakeTriangle();
    degenerate.vertices[2] = degenerate.vertices[1];
    degenerate.normal = {0.0, 0.0, 0.0};
    mesh.triangles.push_back(degenerate);

    const auto report = ONEFLOW::InspectStlMesh(mesh);
    EXPECT_EQ(report.triangleCount, 2u);
    EXPECT_EQ(report.degenerateTriangleCount, 1u);
    EXPECT_EQ(report.zeroNormalCount, 1u);
    EXPECT_EQ(report.nonUnitNormalCount, 1u);
    EXPECT_EQ(report.normalWindingMismatchCount, 1u);
    EXPECT_EQ(report.nonzeroAttributeFacetCount, 1u);
    ASSERT_EQ(report.attributeValueCounts.size(), 2u);
    EXPECT_EQ(report.attributeValueCounts.at(0x1234), 1u);
    EXPECT_EQ(report.attributeValueCounts.at(0), 1u);
}

TEST(StlMeshInspectorTest, EmptyMeshHasNoBoundsAndZeroMetrics)
{
    const auto report = ONEFLOW::InspectStlMesh(ONEFLOW::StlMesh{});
    EXPECT_EQ(report.triangleCount, 0u);
    EXPECT_FALSE(report.hasBounds);
    EXPECT_DOUBLE_EQ(report.surfaceArea, 0.0);
    EXPECT_FALSE(report.topologyEvaluated);
    EXPECT_FALSE(report.topologyError.empty());
}

ONEFLOW::StlMesh MakeOutwardTetrahedron()
{
    using Point = std::array<double, 3>;
    const Point v0{0.0, 0.0, 0.0};
    const Point v1{1.0, 0.0, 0.0};
    const Point v2{0.0, 1.0, 0.0};
    const Point v3{0.0, 0.0, 1.0};
    ONEFLOW::StlMesh mesh;
    for (const auto& vertices : {
        std::array<Point, 3>{v1, v2, v3},
        std::array<Point, 3>{v0, v1, v3},
        std::array<Point, 3>{v0, v3, v2},
        std::array<Point, 3>{v0, v2, v1}})
    {
        ONEFLOW::StlTriangle triangle;
        triangle.vertices = vertices;
        mesh.triangles.push_back(triangle);
    }
    return mesh;
}

TEST(StlMeshInspectorTest, ReportsClosedOutwardShellTopologyAlongsideFacetMetrics)
{
    const auto report = ONEFLOW::InspectStlMesh(MakeOutwardTetrahedron());
    EXPECT_EQ(report.triangleCount, 4u);
    ASSERT_TRUE(report.topologyEvaluated) << report.topologyError;
    EXPECT_TRUE(report.topology.IsClosedTwoManifold());
    EXPECT_TRUE(report.topology.IsClosedGenusZeroShell());
    EXPECT_TRUE(report.topology.HasConsistentOutwardOrientation());
    EXPECT_EQ(report.topology.boundaryEdgeCount, 0u);
    EXPECT_EQ(report.topology.nonManifoldEdgeCount, 0u);
    EXPECT_EQ(report.topology.connectedComponentCount, 1u);
    EXPECT_EQ(report.topology.eulerCharacteristic, 2);
    EXPECT_NEAR(report.topology.signedVolume, 1.0 / 6.0, 1.0e-12);
}

TEST(StlMeshInspectorTest, ReportsOpenSurfaceTopologyWithoutCallingItClosed)
{
    ONEFLOW::StlMesh mesh;
    mesh.triangles.push_back(MakeTriangle());
    const auto report = ONEFLOW::InspectStlMesh(mesh);
    ASSERT_TRUE(report.topologyEvaluated) << report.topologyError;
    EXPECT_EQ(report.topology.boundaryEdgeCount, 3u);
    EXPECT_FALSE(report.topology.IsClosedTwoManifold());
    EXPECT_FALSE(report.topology.IsClosedGenusZeroShell());
}

TEST(StlMeshInspectorTest, KeepsFacetMetricsWhenTopologyCannotAnalyzeDegenerateMesh)
{
    ONEFLOW::StlMesh mesh;
    auto triangle = MakeTriangle();
    triangle.vertices[2] = triangle.vertices[1];
    mesh.triangles.push_back(triangle);

    const auto report = ONEFLOW::InspectStlMesh(mesh);
    EXPECT_EQ(report.triangleCount, 1u);
    EXPECT_EQ(report.degenerateTriangleCount, 1u);
    EXPECT_DOUBLE_EQ(report.surfaceArea, 0.0);
    EXPECT_FALSE(report.topologyEvaluated);
    EXPECT_FALSE(report.topologyError.empty());
}

TEST(StlMeshInspectorTest, RejectsInvalidInspectionOptions)
{
    ONEFLOW::StlMesh mesh;
    mesh.triangles.push_back(MakeTriangle());

    ONEFLOW::StlMeshInspectionOptions options;
    options.areaTolerance = -1.0;
    EXPECT_THROW(ONEFLOW::InspectStlMesh(mesh, options), std::invalid_argument);

    options = {};
    options.normalAlignmentCosine = 1.5;
    EXPECT_THROW(ONEFLOW::InspectStlMesh(mesh, options), std::invalid_argument);

    options = {};
    options.topologyWeldTolerance = 0.0;
    EXPECT_THROW(ONEFLOW::InspectStlMesh(mesh, options), std::invalid_argument);
}

TEST(StlMeshInspectorTest, RejectsNonFiniteMeshData)
{
    ONEFLOW::StlMesh mesh;
    auto triangle = MakeTriangle();
    triangle.vertices[0][0] = std::numeric_limits<double>::infinity();
    mesh.triangles.push_back(triangle);
    EXPECT_THROW(ONEFLOW::InspectStlMesh(mesh), std::invalid_argument);
}

} // namespace
