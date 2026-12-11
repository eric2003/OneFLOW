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
