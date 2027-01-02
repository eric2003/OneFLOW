#include "StlSurfaceCut.h"
#include "StlIndexedSurface.h"
#include "StlSurfaceCutExport.h"
#include "GeometryHash.h"
#include "StlSurfaceRegionManifest.h"
#include "PipeGeometryConstructors.h"
#include "StlVertexWelding.h"

#include <limits>

#include <gtest/gtest.h>
#include <chrono>
#include <algorithm>
#include <cmath>
#include <filesystem>
#include <fstream>
#include <limits>
#include <stdexcept>
#include <set>

namespace {

ONEFLOW::StlMesh MakeOutwardTetrahedron()
{
    using Point = std::array<double, 3>;
    const Point v0{0.0, 0.0, 0.0};
    const Point v1{1.0, 0.0, 0.0};
    const Point v2{0.0, 1.0, 0.0};
    const Point v3{0.0, 0.0, 1.0};
    ONEFLOW::StlMesh mesh;
    mesh.header = "tetrahedron";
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

ONEFLOW::StlMesh MakeStationedRectangularPrism()
{
    using Point = std::array<double, 3>;
    const std::array<double, 4> xs{0.0, 1.0, 2.0, 3.0};
    std::array<std::array<Point, 4>, 4> rings{};
    for (std::size_t station = 0; station < xs.size(); ++station)
    {
        const double x = xs[station];
        rings[station] = {{
            Point{x, 0.0, 0.0}, Point{x, 2.0, 0.0},
            Point{x, 2.0, 1.0}, Point{x, 0.0, 1.0}}};
    }

    ONEFLOW::StlMesh mesh;
    mesh.header = "stationed_rectangular_prism";
    auto add = [&](const Point& a, const Point& b, const Point& c)
    {
        ONEFLOW::StlTriangle triangle;
        triangle.vertices = {a, b, c};
        mesh.triangles.push_back(triangle);
    };
    for (std::size_t station = 0; station + 1 < rings.size(); ++station)
    {
        const auto& left = rings[station];
        const auto& right = rings[station + 1];
        for (std::size_t edge = 0; edge < 4; ++edge)
        {
            const std::size_t next = (edge + 1) % 4;
            add(left[edge], left[next], right[next]);
            add(left[edge], right[next], right[edge]);
        }
    }
    const auto& inlet = rings.front();
    add(inlet[0], inlet[2], inlet[1]);
    add(inlet[0], inlet[3], inlet[2]);
    const auto& outlet = rings.back();
    add(outlet[0], outlet[1], outlet[2]);
    add(outlet[0], outlet[2], outlet[3]);
    return mesh;
}

std::set<std::array<double, 3>> PointSet(
    const std::vector<std::array<double, 3>>& points)
{
    return {points.begin(), points.end()};
}

} // namespace

TEST(StlSurfaceCutTest, SharedVertexWelderUsesStableRepresentativeIdsAcrossCells)
{
    ONEFLOW::StlVertexWelder welder(0.1);
    const auto first = welder.Insert({0.099, 0.0, 0.0});
    const auto merged = welder.Insert({0.101, 0.0, 0.0});
    const auto separate = welder.Insert({0.201, 0.0, 0.0});
    EXPECT_EQ(first, merged);
    EXPECT_NE(first, separate);
    EXPECT_EQ(welder.Size(), 2u);
}

TEST(StlSurfaceCutTest, SharedVertexWelderUsesStrictToleranceComparison)
{
    ONEFLOW::StlVertexWelder welder(1.0);
    const auto first = welder.Insert({0.0, 0.0, 0.0});
    const auto atTolerance = welder.Insert({1.0, 0.0, 0.0});
    EXPECT_NE(first, atTolerance);
    EXPECT_EQ(welder.Size(), 2u);
}

TEST(StlSurfaceCutTest, SharedVertexWelderRejectsInvalidCoordinates)
{
    ONEFLOW::StlVertexWelder welder(1.0);
    EXPECT_THROW(
        welder.Insert({std::numeric_limits<double>::infinity(), 0.0, 0.0}),
        std::invalid_argument);
}

TEST(StlSurfaceCutTest, ReportsClosedOutwardInputTopology)
{
    const auto report = ONEFLOW::AnalyzeStlSurface(MakeOutwardTetrahedron());
    EXPECT_EQ(report.connectedComponentCount, 1u);
    EXPECT_EQ(report.eulerCharacteristic, 2);
    EXPECT_EQ(report.duplicateTriangleCount, 0u);
    EXPECT_TRUE(report.IsClosedGenusZeroShell());
    EXPECT_EQ(report.boundaryEdgeCount, 0u);
    EXPECT_EQ(report.nonManifoldEdgeCount, 0u);
    EXPECT_TRUE(report.HasConsistentOutwardOrientation());
    EXPECT_NEAR(report.signedVolume, 1.0 / 6.0, 1.0e-12);
}

TEST(StlSurfaceCutTest, DetectsDuplicateFacesInTopologyReport)
{
    auto mesh = MakeOutwardTetrahedron();
    mesh.triangles.push_back(mesh.triangles.front());
    const auto report = ONEFLOW::AnalyzeStlSurface(mesh);
    EXPECT_EQ(report.duplicateTriangleCount, 1u);
    EXPECT_FALSE(report.IsClosedGenusZeroShell());
}

TEST(StlSurfaceCutTest, DistinguishesMultipleClosedComponents)
{
    auto mesh = MakeOutwardTetrahedron();
    auto second = MakeOutwardTetrahedron();
    for (auto& triangle : second.triangles)
        for (auto& point : triangle.vertices)
            point[0] += 3.0;
    mesh.triangles.insert(
        mesh.triangles.end(), second.triangles.begin(), second.triangles.end());
    const auto report = ONEFLOW::AnalyzeStlSurface(mesh);
    EXPECT_EQ(report.connectedComponentCount, 2u);
    EXPECT_EQ(report.eulerCharacteristic, 4);
    EXPECT_FALSE(report.IsClosedGenusZeroShell());
}

TEST(StlSurfaceCutTest, ClipsAndCapsBetweenTwoPlanes)
{
    const auto source = MakeOutwardTetrahedron();
    ONEFLOW::StlSurfaceCutOptions options;
    options.inlet.point = {0.2, 0.0, 0.0};
    options.inlet.normal = {1.0, 0.0, 0.0};
    options.inlet.keepPositive = true;
    options.outlet.point = {0.6, 0.0, 0.0};
    options.outlet.normal = {1.0, 0.0, 0.0};
    options.outlet.keepPositive = false;

    const auto result = ONEFLOW::CutStlSurfaceBetweenPlanes(source, options);
    EXPECT_FALSE(result.wall.triangles.empty());
    EXPECT_EQ(result.inletLoop.size(), 3u);
    EXPECT_EQ(result.outletLoop.size(), 3u);
    EXPECT_EQ(result.inletCap.triangles.size(), 1u);
    EXPECT_EQ(result.outletCap.triangles.size(), 1u);
    EXPECT_TRUE(result.topology.IsClosedTwoManifold());
    EXPECT_EQ(result.topology.connectedComponentCount, 1u);
    EXPECT_GT(result.topology.signedVolume, 0.0);
}

TEST(StlSurfaceCutTest, CutsWhenPlanePassesThroughAnExistingVertex)
{
    const auto source = MakeStationedRectangularPrism();
    ONEFLOW::StlSurfaceCutOptions options;
    options.inlet.point = {1.0, 0.0, 0.0};
    options.inlet.normal = {1.0, 0.7, 0.3};
    options.inlet.keepPositive = true;
    options.outlet.point = {2.5, 0.0, 0.0};
    options.outlet.normal = {1.0, 0.0, 0.0};
    options.outlet.keepPositive = false;

    const auto result = ONEFLOW::CutStlSurfaceBetweenPlanes(source, options);
    EXPECT_GE(result.inletLoop.size(), 3u);
    EXPECT_GE(result.outletLoop.size(), 3u);
    EXPECT_TRUE(result.topology.IsClosedTwoManifold());
    EXPECT_EQ(result.topology.eulerCharacteristic, 2);
    EXPECT_EQ(result.topology.connectedComponentCount, 1u);
    EXPECT_GT(result.topology.signedVolume, 0.0);
}

TEST(StlSurfaceCutTest, CutsWhenPlaneCoincidesWithAnExistingMeshEdge)
{
    const auto source = MakeStationedRectangularPrism();
    ONEFLOW::StlSurfaceCutOptions options;
    options.inlet.point = {1.0, 0.0, 0.0};
    options.inlet.normal = {1.0, 0.7, 0.0};
    options.inlet.keepPositive = true;
    options.outlet.point = {2.5, 0.0, 0.0};
    options.outlet.normal = {1.0, 0.0, 0.0};
    options.outlet.keepPositive = false;

    const auto result = ONEFLOW::CutStlSurfaceBetweenPlanes(source, options);
    EXPECT_GE(result.inletLoop.size(), 3u);
    EXPECT_GE(result.outletLoop.size(), 3u);
    EXPECT_TRUE(result.topology.IsClosedTwoManifold());
    EXPECT_EQ(result.topology.eulerCharacteristic, 2);
    EXPECT_EQ(result.topology.connectedComponentCount, 1u);
    EXPECT_GT(result.topology.signedVolume, 0.0);
}

TEST(StlSurfaceCutTest, CutsOutletWhenPlanePassesThroughAnExistingVertex)
{
    const auto source = MakeStationedRectangularPrism();
    ONEFLOW::StlSurfaceCutOptions options;
    options.inlet.point = {0.2, 0.0, 0.0};
    options.inlet.normal = {1.0, 0.0, 0.0};
    options.inlet.keepPositive = true;
    options.outlet.point = {2.0, 0.0, 0.0};
    options.outlet.normal = {1.0, 0.7, 0.3};
    options.outlet.keepPositive = false;

    const auto result = ONEFLOW::CutStlSurfaceBetweenPlanes(source, options);
    EXPECT_GE(result.inletLoop.size(), 3u);
    EXPECT_GE(result.outletLoop.size(), 3u);
    EXPECT_TRUE(result.topology.IsClosedTwoManifold());
    EXPECT_EQ(result.topology.eulerCharacteristic, 2);
    EXPECT_EQ(result.topology.connectedComponentCount, 1u);
    EXPECT_GT(result.topology.signedVolume, 0.0);
}

TEST(StlSurfaceCutTest, CutsOutletWhenPlaneCoincidesWithAnExistingMeshEdge)
{
    const auto source = MakeStationedRectangularPrism();
    ONEFLOW::StlSurfaceCutOptions options;
    options.inlet.point = {0.5, 0.0, 0.0};
    options.inlet.normal = {1.0, 0.0, 0.0};
    options.inlet.keepPositive = true;
    options.outlet.point = {2.0, 0.0, 0.0};
    options.outlet.normal = {1.0, 0.7, 0.0};
    options.outlet.keepPositive = false;

    const auto result = ONEFLOW::CutStlSurfaceBetweenPlanes(source, options);
    EXPECT_GE(result.inletLoop.size(), 3u);
    EXPECT_GE(result.outletLoop.size(), 3u);
    EXPECT_TRUE(result.topology.IsClosedTwoManifold());
    EXPECT_EQ(result.topology.eulerCharacteristic, 2);
    EXPECT_EQ(result.topology.connectedComponentCount, 1u);
    EXPECT_GT(result.topology.signedVolume, 0.0);
}

TEST(StlSurfaceCutTest, CutsBothPlanesExactlyOnExistingStationRings)
{
    const auto source = MakeStationedRectangularPrism();
    ONEFLOW::StlSurfaceCutOptions options;
    options.inlet.point = {1.0, 0.0, 0.0};
    options.inlet.normal = {1.0, 0.0, 0.0};
    options.inlet.keepPositive = true;
    options.outlet.point = {2.0, 0.0, 0.0};
    options.outlet.normal = {1.0, 0.0, 0.0};
    options.outlet.keepPositive = false;

    const auto result = ONEFLOW::CutStlSurfaceBetweenPlanes(source, options);
    const std::set<std::array<double, 3>> expectedInlet{
        {1.0, 0.0, 0.0}, {1.0, 2.0, 0.0},
        {1.0, 2.0, 1.0}, {1.0, 0.0, 1.0}};
    const std::set<std::array<double, 3>> expectedOutlet{
        {2.0, 0.0, 0.0}, {2.0, 2.0, 0.0},
        {2.0, 2.0, 1.0}, {2.0, 0.0, 1.0}};
    EXPECT_EQ(PointSet(result.inletLoop), expectedInlet);
    EXPECT_EQ(PointSet(result.outletLoop), expectedOutlet);
    EXPECT_TRUE(result.topology.IsClosedTwoManifold());
    EXPECT_EQ(result.topology.eulerCharacteristic, 2);
    EXPECT_EQ(result.topology.connectedComponentCount, 1u);
    EXPECT_NEAR(result.topology.signedVolume, 2.0, 1.0e-10);
}

TEST(StlSurfaceCutTest, ReusesCompleteOutwardCoplanarSourceCap)
{
    const auto source = MakeOutwardTetrahedron();
    ONEFLOW::StlSurfaceCutOptions options;
    // The tetrahedron's x=0 face is a complete, outward-oriented source cap.
    // The retained half-space is x>=0, so this face must be classified as the
    // inlet region rather than left in the wall and hiding the cut perimeter.
    options.inlet.point = {0.0, 0.0, 0.0};
    options.inlet.normal = {1.0, 0.0, 0.0};
    options.inlet.keepPositive = true;
    options.outlet.point = {0.6, 0.0, 0.0};
    options.outlet.normal = {1.0, 0.0, 0.0};
    options.outlet.keepPositive = false;

    const auto result = ONEFLOW::CutStlSurfaceBetweenPlanes(source, options);
    ASSERT_EQ(result.inletCap.triangles.size(), 1u);
    EXPECT_EQ(result.outletCap.triangles.size(), 1u);
    EXPECT_TRUE(result.inletCapReusedFromSource);
    EXPECT_FALSE(result.outletCapReusedFromSource);
    EXPECT_EQ(result.inletLoop.size(), 3u);
    EXPECT_EQ(result.outletLoop.size(), 3u);
    EXPECT_TRUE(std::none_of(
        result.wall.triangles.begin(), result.wall.triangles.end(),
        [](const ONEFLOW::StlTriangle& triangle)
        {
            return std::all_of(
                triangle.vertices.begin(), triangle.vertices.end(),
                [](const std::array<double, 3>& point)
                {
                    return std::abs(point[0]) <= 1.0e-12;
                });
        }));
    EXPECT_TRUE(result.topology.IsClosedTwoManifold());
    EXPECT_EQ(result.topology.connectedComponentCount, 1u);
    EXPECT_GT(result.topology.signedVolume, 0.0);
}

TEST(StlSurfaceCutTest, CutsSBendWhenPlanesCoincideWithAxialMeshStations)
{
    ONEFLOW::SBendParameters parameters;
    const auto source = ONEFLOW::BuildSBendSurface(parameters).mesh;

    // The default S-bend cut planes coincide with existing straight-section
    // stations. This is a common degeneracy for triangle-plane clipping and
    // must still produce one complete loop at each end.
    ONEFLOW::StlSurfaceCutOptions options;
    options.inlet.point = {-2.75, 0.0, 0.0};
    options.inlet.normal = {1.0, 0.0, 0.0};
    options.inlet.keepPositive = true;
    options.outlet.point = {7.75, 2.0 * 5.0 * (1.0 - std::cos(3.14159265358979323846 / 6.0)), 0.0};
    options.outlet.normal = {1.0, 0.0, 0.0};
    options.outlet.keepPositive = false;

    const auto result = ONEFLOW::CutStlSurfaceBetweenPlanes(source, options);
    EXPECT_GT(result.inletLoop.size(), 8u);
    EXPECT_GT(result.outletLoop.size(), 8u);
    EXPECT_TRUE(result.topology.IsClosedTwoManifold());
    EXPECT_EQ(result.topology.connectedComponentCount, 1u);
    EXPECT_GT(result.topology.signedVolume, 0.0);
}

TEST(StlSurfaceCutTest, RejectsZeroAreaTriangles)
{
    auto source = MakeOutwardTetrahedron();
    source.triangles.front().vertices[2] = {
        0.5 * (source.triangles.front().vertices[0][0] +
               source.triangles.front().vertices[1][0]),
        0.5 * (source.triangles.front().vertices[0][1] +
               source.triangles.front().vertices[1][1]),
        0.5 * (source.triangles.front().vertices[0][2] +
               source.triangles.front().vertices[1][2])};
    EXPECT_THROW(ONEFLOW::AnalyzeStlSurface(source), std::invalid_argument);
}

TEST(StlSurfaceCutTest, RejectsOpenInputShell)
{
    auto source = MakeOutwardTetrahedron();
    source.triangles.pop_back();
    ONEFLOW::StlSurfaceCutOptions options;
    options.inlet.point = {0.2, 0.0, 0.0};
    options.outlet.point = {0.6, 0.0, 0.0};
    EXPECT_THROW(ONEFLOW::CutStlSurfaceBetweenPlanes(source, options), std::invalid_argument);
}

TEST(StlSurfaceCutTest, CutsBlindCylinderFixtureAndMeasuresObliqueEllipse)
{
#ifdef ONEFLOW_SOURCE_DIR
    const std::filesystem::path sourcePath =
        std::filesystem::path(ONEFLOW_SOURCE_DIR) /
        "grid/stl_to_gmsh/3d/fixtures/cylinder_internal_flow/oblique_cut/python/input/model.stl";
    const auto source = ONEFLOW::StlMeshReader::Read(sourcePath.string());
    ONEFLOW::StlSurfaceCutOptions options;
    options.inlet.point = {-1.2, 0.0, 0.0};
    options.inlet.normal = {0.8660254037844386, 0.5, 0.0};
    options.inlet.keepPositive = true;
    options.outlet.point = {1.5, 0.0, 0.0};
    options.outlet.normal = {1.0, 0.0, 0.0};
    options.outlet.keepPositive = false;
    options.tolerance = 1.0e-8;

    const auto result = ONEFLOW::CutStlSurfaceBetweenPlanes(source, options);
    EXPECT_GT(result.inletLoop.size(), 8u);
    EXPECT_GT(result.outletLoop.size(), 8u);
    EXPECT_TRUE(result.topology.IsClosedTwoManifold());
    EXPECT_EQ(result.topology.connectedComponentCount, 1u);
    EXPECT_GT(result.topology.signedVolume, 0.0);

    const auto extent = [](const auto& loop, const std::array<double, 3>& axis)
    {
        double minimum = std::numeric_limits<double>::max();
        double maximum = std::numeric_limits<double>::lowest();
        for (const auto& point : loop)
        {
            const double projection =
                point[0] * axis[0] + point[1] * axis[1] + point[2] * axis[2];
            minimum = std::min(minimum, projection);
            maximum = std::max(maximum, projection);
        }
        return 0.5 * (maximum - minimum);
    };
    const std::array<double, 3> inletMajor{-0.5, 0.8660254037844386, 0.0};
    const std::array<double, 3> inletMinor{0.0, 0.0, 1.0};
    const double ellipseRatio =
        extent(result.inletLoop, inletMajor) / extent(result.inletLoop, inletMinor);
    EXPECT_NEAR(ellipseRatio, 1.1547005383792517, 0.05);

    const std::array<double, 3> outletY{0.0, 1.0, 0.0};
    const std::array<double, 3> outletZ{0.0, 0.0, 1.0};
    const double circleRatio =
        extent(result.outletLoop, outletY) / extent(result.outletLoop, outletZ);
    EXPECT_NEAR(circleRatio, 1.0, 0.05);
#endif
}



TEST(StlSurfaceCutTest, PlaneSetCutterSupportsOneObliquePlane)
{
    const auto source = MakeOutwardTetrahedron();
    ONEFLOW::StlCutRequest request;
    ONEFLOW::StlCutPlane plane;
    plane.name = "oblique_port";
    plane.point = {0.2, 0.0, 0.0};
    plane.normal = {1.0, 1.0, 0.5};
    plane.keepPositive = true;
    request.planes = {plane};

    const auto result = ONEFLOW::ExecuteStlCutRequest(source, request);
    ASSERT_EQ(result.planeResults.size(), 1u);
    EXPECT_FALSE(result.planeResults.at("oblique_port").boundaryLoop.empty());
    EXPECT_FALSE(result.planeResults.at("oblique_port").cap.triangles.empty());
    EXPECT_TRUE(result.topology.IsClosedTwoManifold());
    EXPECT_EQ(result.topology.connectedComponentCount, 1u);
    EXPECT_GT(result.topology.signedVolume, 0.0);
}

TEST(StlSurfaceCutTest, ReusesCompleteSourceCapWhenCapGenerationIsDisabled)
{
    const auto source = MakeOutwardTetrahedron();
    ONEFLOW::StlCutRequest request;
    request.generateCaps = false;
    ONEFLOW::StlCutPlane plane;
    plane.name = "existing_source_cap";
    plane.point = {0.0, 0.0, 0.0};
    plane.normal = {1.0, 0.0, 0.0};
    plane.keepPositive = true;
    request.planes = {plane};

    const auto result = ONEFLOW::PlaneSetStlCutter().Execute(source, request);
    ASSERT_EQ(result.planeResults.size(), 1u);
    const auto& planeResult = result.planeResults.at("existing_source_cap");
    EXPECT_FALSE(planeResult.boundaryLoop.empty());
    EXPECT_EQ(planeResult.cap.triangles.size(), 1u);
    EXPECT_TRUE(planeResult.capReusedFromSource);
    EXPECT_EQ(result.wall.triangles.size() + planeResult.cap.triangles.size(),
              source.triangles.size());
    EXPECT_EQ(result.closedSurface.triangles.size(), source.triangles.size());
}
TEST(StlSurfaceCutTest, PlaneSetCutterMatchesLegacyTwoPlaneGeometry)
{
    const auto source = MakeOutwardTetrahedron();
    ONEFLOW::StlCutRequest request;
    ONEFLOW::StlCutPlane inlet;
    inlet.name = "upstream";
    inlet.point = {0.2, 0.0, 0.0};
    inlet.normal = {1.0, 0.0, 0.0};
    inlet.keepPositive = true;
    ONEFLOW::StlCutPlane outlet;
    outlet.name = "downstream";
    outlet.point = {0.6, 0.0, 0.0};
    outlet.normal = {1.0, 0.0, 0.0};
    outlet.keepPositive = false;
    request.planes = {inlet, outlet};

    const auto generic = ONEFLOW::PlaneSetStlCutter().Execute(source, request);
    const auto legacy = ONEFLOW::LegacyTwoPlaneStlCutter().Execute(source, request);
    EXPECT_EQ(ONEFLOW::PlaneSetStlCutter().Name(), "plane-set");
    ASSERT_EQ(generic.planeResults.size(), 2u);
    EXPECT_EQ(generic.planeResults.at("upstream").boundaryLoop,
              legacy.planeResults.at("upstream").boundaryLoop);
    EXPECT_EQ(generic.planeResults.at("downstream").boundaryLoop,
              legacy.planeResults.at("downstream").boundaryLoop);
    EXPECT_EQ(generic.wall.triangles.size(), legacy.wall.triangles.size());
    EXPECT_TRUE(generic.topology.IsClosedTwoManifold());
    EXPECT_EQ(generic.topology.eulerCharacteristic, 2);
    EXPECT_GT(generic.topology.signedVolume, 0.0);
}


TEST(StlSurfaceCutTest, TwoPlaneCompatibilityApiDelegatesToCanonicalRequest)
{
    const auto source = MakeOutwardTetrahedron();
    ONEFLOW::StlSurfaceCutOptions options;
    options.inlet.name = "upstream";
    options.inlet.point = {0.2, 0.0, 0.0};
    options.inlet.normal = {1.0, 0.0, 0.0};
    options.inlet.keepPositive = true;
    options.outlet.name = "downstream";
    options.outlet.point = {0.6, 0.0, 0.0};
    options.outlet.normal = {1.0, 0.0, 0.0};
    options.outlet.keepPositive = false;
    options.tolerance = 1.0e-8;

    ONEFLOW::StlCutRequest request;
    request.planes = {options.inlet, options.outlet};
    request.tolerance = options.tolerance;
    request.generateCaps = options.capBoundaries;
    const auto canonical = ONEFLOW::ExecuteStlCutRequest(source, request);
    const auto compatibility = ONEFLOW::CutStlSurfaceBetweenPlanes(source, options);

    EXPECT_EQ(compatibility.wall.triangles.size(), canonical.wall.triangles.size());
    EXPECT_EQ(compatibility.closedSurface.triangles.size(),
              canonical.closedSurface.triangles.size());
    EXPECT_EQ(compatibility.inletLoop,
              canonical.planeResults.at("upstream").boundaryLoop);
    EXPECT_EQ(compatibility.outletLoop,
              canonical.planeResults.at("downstream").boundaryLoop);
    EXPECT_EQ(compatibility.inletCap.triangles.size(),
              canonical.planeResults.at("upstream").cap.triangles.size());
    EXPECT_EQ(compatibility.outletCap.triangles.size(),
              canonical.planeResults.at("downstream").cap.triangles.size());
    EXPECT_TRUE(compatibility.topology.IsClosedGenusZeroShell());
    EXPECT_TRUE(compatibility.topology.HasConsistentOutwardOrientation());
}

TEST(StlSurfaceCutTest, PlaneSetCutterCutsThreeIndependentPortsOnBlindTeeFixture)
{
#ifdef ONEFLOW_SOURCE_DIR
    const std::filesystem::path fixturePath =
        std::filesystem::path(ONEFLOW_SOURCE_DIR) /
        "tests/fixtures/geometry/three_port_rectangular_tee.stl";
    const auto source = ONEFLOW::StlMeshReader::Read(fixturePath.string());
    const auto sourceTopology = ONEFLOW::AnalyzeStlSurface(source, 1.0e-9);
    ASSERT_TRUE(sourceTopology.IsClosedTwoManifold());
    EXPECT_EQ(sourceTopology.eulerCharacteristic, 2);
    EXPECT_EQ(sourceTopology.connectedComponentCount, 1u);
    EXPECT_NEAR(sourceTopology.signedVolume, 12.0, 1.0e-9);

    ONEFLOW::StlCutRequest request;
    request.tolerance = 1.0e-9;
    ONEFLOW::StlCutPlane mainLeft;
    mainLeft.name = "main_left_inflow";
    mainLeft.point = {-2.0, 0.0, 0.0};
    mainLeft.normal = {1.0, 0.0, 0.0};
    mainLeft.keepPositive = true;
    ONEFLOW::StlCutPlane branch;
    branch.name = "branch_inflow";
    branch.point = {0.0, 2.0, 0.0};
    branch.normal = {0.0, 1.0, 0.0};
    branch.keepPositive = false;
    ONEFLOW::StlCutPlane mainRight;
    mainRight.name = "main_right_outflow";
    mainRight.point = {2.0, 0.0, 0.0};
    mainRight.normal = {1.0, 0.0, 0.0};
    mainRight.keepPositive = false;
    request.planes = {mainLeft, branch, mainRight};
    ONEFLOW::SetStlCutRegionAssignments(request, {
        {"main_left_inflow", "main_left_inflow", "inflow"},
        {"branch_inflow", "branch_inflow", "inflow"},
        {"main_right_outflow", "main_right_outflow", "outflow"}});

    const auto result = ONEFLOW::ExecuteStlCutRequest(source, request);
    ASSERT_EQ(result.planeResults.size(), 3u);
    // The fixture has two axial stations in z. Each rectangular port loop
    // therefore contains six vertices and its source cap contains four
    // triangles (two triangles per station quad).
    EXPECT_EQ(result.planeResults.at("main_left_inflow").boundaryLoop.size(), 6u);
    EXPECT_EQ(result.planeResults.at("branch_inflow").boundaryLoop.size(), 6u);
    EXPECT_EQ(result.planeResults.at("main_right_outflow").boundaryLoop.size(), 6u);
    EXPECT_EQ(result.planeResults.at("main_left_inflow").cap.triangles.size(), 4u);
    EXPECT_EQ(result.planeResults.at("branch_inflow").cap.triangles.size(), 4u);
    EXPECT_EQ(result.planeResults.at("main_right_outflow").cap.triangles.size(), 4u);
    EXPECT_TRUE(result.topology.IsClosedTwoManifold());
    EXPECT_EQ(result.topology.eulerCharacteristic, 2);
    EXPECT_EQ(result.topology.connectedComponentCount, 1u);
    EXPECT_NEAR(result.topology.signedVolume, 12.0, 1.0e-9);
    EXPECT_TRUE(result.planeResults.at("main_left_inflow").capReusedFromSource);
    EXPECT_TRUE(result.planeResults.at("branch_inflow").capReusedFromSource);
    EXPECT_TRUE(result.planeResults.at("main_right_outflow").capReusedFromSource);
    EXPECT_EQ(result.closedSurface.triangles.size(), source.triangles.size());

    // Keep a non-zero-inset control beside the exact terminal-face case.
    // Moving each plane inward must generate new caps and reduce retained
    // volume; it must not be mistaken for zero-inset cap reuse.
    ONEFLOW::StlCutRequest insetRequest = request;
    insetRequest.planes[0].point[0] += 0.5;
    insetRequest.planes[1].point[1] -= 0.5;
    insetRequest.planes[2].point[0] -= 0.5;
    const auto insetResult = ONEFLOW::ExecuteStlCutRequest(source, insetRequest);
    ASSERT_EQ(insetResult.planeResults.size(), 3u);
    for (const char* name : {
             "main_left_inflow", "branch_inflow", "main_right_outflow"})
    {
        const auto& cap = insetResult.planeResults.at(name);
        EXPECT_FALSE(cap.capReusedFromSource);
        EXPECT_FALSE(cap.cap.triangles.empty());
        EXPECT_GE(cap.boundaryLoop.size(), 3u);
    }
    EXPECT_TRUE(insetResult.topology.IsClosedGenusZeroShell());
    EXPECT_GT(insetResult.topology.signedVolume, 0.0);
    EXPECT_LT(insetResult.topology.signedVolume, result.topology.signedVolume);

    const auto unique = std::to_string(
        std::chrono::steady_clock::now().time_since_epoch().count());
    const auto output = std::filesystem::temp_directory_path() /
        ("oneflow_three_plane_cut_report_" + unique);
    struct Cleanup {
        std::filesystem::path path;
        ~Cleanup() {
            std::error_code error;
            std::filesystem::remove_all(path, error);
        }
    } cleanup{output};
    ONEFLOW::StlCutExportOptions exportOptions;
    exportOptions.outputDirectory = output;
    exportOptions.operation = "three_plane_cut_report_test";
    exportOptions.regionFileNames = {
        {"inflow", "inflow.stl"}, {"outflow", "outflow.stl"}};
    const auto exported = ONEFLOW::ExportStlCutResult(
        source, request, result, exportOptions);
    std::ifstream reportInput(exported.cutReportFile);
    ASSERT_TRUE(reportInput.good());
    nlohmann::json report;
    reportInput >> report;
    EXPECT_EQ(report.at("schema"), "oneflow.stl-surface-cut-report");
    EXPECT_EQ(report.at("version"), 1);
    EXPECT_EQ(report.at("plane_count"), 3u);
    EXPECT_TRUE(report.at("closed_surface_is_closed").get<bool>());
    EXPECT_TRUE(report.at("topology").at("is_closed_two_manifold").get<bool>());
    EXPECT_EQ(report.at("counts").at("cut_plane_cap_triangle_counts").size(), 3u);

    // This fixture validates the canonical multi-plane request directly.
    // Legacy two-plane calls are compatibility adapters to the same kernel,
    // so comparing them here would not provide an independent algorithm check.
#endif
}

TEST(StlSurfaceCutTest, PlaneSetCutterRejectsIntersectingCutBoundaryEdges)
{
    const auto source = MakeOutwardTetrahedron();
    ONEFLOW::StlCutRequest request;
    ONEFLOW::StlCutPlane xPlane;
    xPlane.name = "x_port";
    xPlane.point = {0.1, 0.0, 0.0};
    xPlane.normal = {1.0, 0.0, 0.0};
    ONEFLOW::StlCutPlane yPlane;
    yPlane.name = "y_port";
    yPlane.point = {0.0, 0.1, 0.0};
    yPlane.normal = {0.0, 1.0, 0.0};
    ONEFLOW::StlCutPlane zPlane;
    zPlane.name = "z_port";
    zPlane.point = {0.0, 0.0, 0.1};
    zPlane.normal = {0.0, 0.0, 1.0};
    request.planes = {xPlane, yPlane, zPlane};
    EXPECT_THROW(
        ONEFLOW::PlaneSetStlCutter().Execute(source, request),
        std::runtime_error);
}

TEST(StlSurfaceCutTest, TypedLegacyCutterPreservesNamedPlaneIdentity)
{
    const auto source = MakeOutwardTetrahedron();
    ONEFLOW::StlCutRequest request;
    ONEFLOW::StlCutPlane first;
    first.name = "main_left_port";
    first.point = {0.2, 0.0, 0.0};
    first.normal = {1.0, 0.0, 0.0};
    first.keepPositive = true;
    ONEFLOW::StlCutPlane second;
    second.name = "branch_port";
    second.point = {0.6, 0.0, 0.0};
    second.normal = {1.0, 0.0, 0.0};
    second.keepPositive = false;
    request.planes = {first, second};

    const ONEFLOW::LegacyTwoPlaneStlCutter cutter;
    const auto result = cutter.Execute(source, request);
    EXPECT_EQ(cutter.Name(), "legacy-two-plane");
    ASSERT_EQ(result.planeResults.size(), 2u);
    EXPECT_EQ(result.planeResults.at("main_left_port").boundaryLoop.size(), 3u);
    EXPECT_EQ(result.planeResults.at("branch_port").boundaryLoop.size(), 3u);
    EXPECT_TRUE(result.topology.IsClosedTwoManifold());
}

TEST(StlSurfaceCutTest, ReadsVersionedNamedPlaneConfiguration)
{
    const auto configPath =
        std::filesystem::temp_directory_path() / "oneflow_stl_cut_request_test.json";
    {
        std::ofstream config(configPath);
        ASSERT_TRUE(config.good());
        config << R"({
            "schema": "oneflow.generic-multi-plane-cut-request",
            "version": 1,
            "tolerance": 2.5e-8,
            "generate_caps": false,
            "planes": [
                {
                    "name": "main_left_port",
                    "point": [0.0, 0.0, 0.0],
                    "normal": [1.0, 0.0, 0.0],
                    "keep_positive": true
                },
                {
                    "name": "branch_port",
                    "point": [0.0, 1.0, 0.0],
                    "normal": [0.0, 1.0, 0.0],
                    "keep_positive": true
                },
                {
                    "name": "main_right_port",
                    "point": [2.0, 0.0, 0.0],
                    "normal": [1.0, 0.0, 0.0],
                    "keep_positive": false
                }
            ],
            "region_assignments": [
                {
                    "plane_name": "main_left_port",
                    "subregion_name": "main_left_inflow",
                    "parent_region": "inflow"
                },
                {
                    "plane_name": "branch_port",
                    "subregion_name": "branch_inflow",
                    "parent_region": "inflow"
                },
                {
                    "plane_name": "main_right_port",
                    "subregion_name": "main_right_outflow",
                    "parent_region": "outflow"
                }
            ]
        })";
    }

    const auto request = ONEFLOW::ReadStlCutRequestJson(configPath.string());
    std::filesystem::remove(configPath);
    EXPECT_EQ(request.planes.size(), 3u);
    EXPECT_EQ(ONEFLOW::GetStlCutRegionAssignments(request).size(), 3u);
    EXPECT_DOUBLE_EQ(request.tolerance, 2.5e-8);
    EXPECT_FALSE(request.generateCaps);
    EXPECT_EQ(ONEFLOW::GetStlCutRegionAssignments(request)[1].subregionName, "branch_inflow");
    EXPECT_EQ(ONEFLOW::GetStlCutRegionAssignments(request)[1].parentRegion, "inflow");
    EXPECT_THROW(
        ONEFLOW::LegacyTwoPlaneStlCutter().Execute(MakeOutwardTetrahedron(), request),
        std::invalid_argument);
}


TEST(StlSurfaceCutTest, ReadsNestedPerPlaneBoundarySemantics)
{
    const auto configPath =
        std::filesystem::temp_directory_path() / "oneflow_stl_cut_nested_boundary_test.json";
    {
        std::ofstream config(configPath);
        ASSERT_TRUE(config.good());
        config << R"({
            "schema": "oneflow.generic-multi-plane-cut-request",
            "version": 1,
            "planes": [
                {"name": "left", "point": [0,0,0], "normal": [1,0,0],
                 "boundary": {"subregion_name": "left_port", "parent_region": "inflow"}},
                {"name": "right", "point": [1,0,0], "normal": [1,0,0],
                 "boundary": {"subregion_name": "right_port", "parent_region": "outflow"}}
            ]
        })";
    }
    const auto request = ONEFLOW::ReadStlCutRequestJson(configPath.string());
    std::filesystem::remove(configPath);
    ASSERT_EQ(request.planes.size(), 2u);
    ASSERT_TRUE(request.planes[0].boundary.has_value());
    EXPECT_EQ(request.planes[0].boundary->subregionName, "left_port");
    EXPECT_EQ(request.planes[0].boundary->parentRegion, "inflow");
    EXPECT_EQ(ONEFLOW::GetStlCutRegionAssignments(request).size(), 2u);
}


TEST(StlSurfaceCutTest, ReadsGeometryOnlyVersionedJsonRequest)
{
    const auto configPath =
        std::filesystem::temp_directory_path() / "oneflow_stl_cut_geometry_only_test.json";
    {
        std::ofstream config(configPath);
        ASSERT_TRUE(config.good());
        config << R"({
            "schema": "oneflow.generic-multi-plane-cut-request", "version": 1,
            "source_vertex_policy": "snap",
            "regenerate_coincident_caps": true,
            "planes": [
                {"name": "left", "point": [0,0,0], "normal": [1,0,0]},
                {"name": "right", "point": [1,0,0], "normal": [1,0,0], "keep_positive": false}
            ]
        })";
    }
    const auto request = ONEFLOW::ReadStlCutRequestJson(configPath.string());
    std::filesystem::remove(configPath);
    EXPECT_EQ(request.planes.size(), 2u);
    EXPECT_EQ(request.sourceVertexPolicy, "snap");
    EXPECT_TRUE(request.regenerateCoincidentCaps);
    EXPECT_TRUE(ONEFLOW::GetStlCutRegionAssignments(request).empty());
    EXPECT_NO_THROW(request.Validate());
}


TEST(StlSurfaceCutTest, RejectsIncompleteRegionAssignmentsInVersionedJsonRequest)
{
    const auto configPath =
        std::filesystem::temp_directory_path() / "oneflow_stl_cut_request_incomplete_test.json";
    {
        std::ofstream config(configPath);
        ASSERT_TRUE(config.good());
        config << R"({
            "schema": "oneflow.generic-multi-plane-cut-request",
            "version": 1,
            "planes": [
                {"name": "left", "point": [0.0, 0.0, 0.0],
                 "normal": [1.0, 0.0, 0.0], "keep_positive": true},
                {"name": "right", "point": [1.0, 0.0, 0.0],
                 "normal": [1.0, 0.0, 0.0], "keep_positive": false}
            ],
            "region_assignments": [
                {"plane_name": "left", "subregion_name": "left_port",
                 "parent_region": "inflow"}
            ]
        })";
    }

    EXPECT_THROW(
        ONEFLOW::ReadStlCutRequestJson(configPath.string()),
        std::invalid_argument);
    std::filesystem::remove(configPath);
}


TEST(StlSurfaceCutTest, SharedExporterSupportsCaseSpecificParentRegionNames)
{
    const auto source = MakeOutwardTetrahedron();
    ONEFLOW::StlCutRequest request;
    request.planes = {
        ONEFLOW::StlCutPlane{{0.2, 0.0, 0.0}, {1.0, 0.0, 0.0}, true, "supply_plane"},
        ONEFLOW::StlCutPlane{{0.6, 0.0, 0.0}, {1.0, 0.0, 0.0}, false, "exhaust_plane"}};
    ONEFLOW::SetStlCutRegionAssignments(request, {
        {"supply_plane", "supply_port", "supply"},
        {"exhaust_plane", "exhaust_port", "exhaust"}});
    const auto result = ONEFLOW::PlaneSetStlCutter().Execute(source, request);

    const auto unique = std::to_string(
        std::chrono::steady_clock::now().time_since_epoch().count());
    const auto output = std::filesystem::temp_directory_path() /
        ("oneflow_stl_cut_named_regions_" + unique);
    struct Cleanup {
        std::filesystem::path path;
        ~Cleanup() {
            std::error_code error;
            std::filesystem::remove_all(path, error);
        }
    } cleanup{output};

    ONEFLOW::StlCutExportOptions options;
    options.outputDirectory = output;
    options.operation = "stl_cut_named_regions_test";
    options.regionFileNames = {
        {"supply", "supply.stl"}, {"exhaust", "exhaust.stl"}};
    const auto exported = ONEFLOW::ExportStlCutResult(
        source, request, result, options);

    const auto manifest = ONEFLOW::ReadAndValidateStlSurfaceRegionManifest(
        exported.regionManifestFile, exported.closedSurfaceFile);
    EXPECT_EQ(manifest.regions.size(), 3u);
    EXPECT_TRUE(manifest.regions.contains("wall"));
    EXPECT_TRUE(manifest.regions.contains("supply"));
    EXPECT_TRUE(manifest.regions.contains("exhaust"));
    ASSERT_EQ(manifest.subregions.size(), 2u);
    EXPECT_EQ(manifest.subregions.at("supply_port").parentRegion, "supply");
    EXPECT_EQ(manifest.subregions.at("exhaust_port").parentRegion, "exhaust");
}


TEST(StlSurfaceCutTest, SharedExporterWritesManifestAndLegacyArtifactNames)
{
    const auto source = MakeOutwardTetrahedron();
    ONEFLOW::StlCutRequest request;
    request.planes = {
        ONEFLOW::StlCutPlane{{0.2, 0.0, 0.0}, {1.0, 0.0, 0.0}, true, "inlet"},
        ONEFLOW::StlCutPlane{{0.6, 0.0, 0.0}, {1.0, 0.0, 0.0}, false, "outlet"}};
    ONEFLOW::SetStlCutRegionAssignments(request, {
        {"inlet", "inlet_port", "inflow"},
        {"outlet", "outlet_port", "outflow"}});
    const auto result = ONEFLOW::PlaneSetStlCutter().Execute(source, request);

    const auto unique = std::to_string(
        std::chrono::steady_clock::now().time_since_epoch().count());
    const auto output = std::filesystem::temp_directory_path() /
        ("oneflow_stl_cut_export_" + unique);
    struct Cleanup {
        std::filesystem::path path;
        ~Cleanup() {
            std::error_code error;
            std::filesystem::remove_all(path, error);
        }
    } cleanup{output};

    ONEFLOW::StlCutExportOptions options;
    std::filesystem::create_directories(output);
    const auto sourcePath = output / "source.stl";
    const std::string sourceBytes = "exact source STL bytes";
    {
        std::ofstream sourceInput(sourcePath, std::ios::binary);
        ASSERT_TRUE(sourceInput.good());
        sourceInput << sourceBytes;
    }
    options.outputDirectory = output;
    options.inputStl = sourcePath;
    options.operation = "stl_cut_export_test";
    options.regionFileNames = {
        {"inflow", "inflow.stl"}, {"outflow", "outflow.stl"}};
    options.subregionFileNames = {
        {"inlet_port", "inlet.stl"}, {"outlet_port", "outlet.stl"}};
    // Reserved report fields must always come from the cutter result, never
    // from caller-supplied case metadata.
    options.reportMetadata = {
        {"closed_surface_is_closed", false},
        {"closed_surface_signed_volume", -1.0},
        {"topology", {{"is_closed_two_manifold", false}}},
        {"case_metadata_marker", "preserved"}};
    const auto exported = ONEFLOW::ExportStlCutResult(
        source, request, result, options);

    std::ifstream reportInput(exported.cutReportFile);
    ASSERT_TRUE(reportInput.good());
    nlohmann::json report;
    reportInput >> report;
    EXPECT_EQ(report.at("schema"), "oneflow.stl-surface-cut-report");
    EXPECT_EQ(report.at("version"), 1);
    EXPECT_TRUE(report.at("closed_surface_is_closed").get<bool>());
    EXPECT_GT(report.at("closed_surface_signed_volume").get<double>(), 0.0);
    EXPECT_TRUE(report.at("topology").at("is_closed_two_manifold").get<bool>());
    EXPECT_TRUE(report.at("topology").at("is_closed_genus_zero_shell").get<bool>());
    EXPECT_TRUE(report.at("topology").at("has_consistent_outward_orientation").get<bool>());
    EXPECT_EQ(report.at("plane_count"), 2u);
    ASSERT_TRUE(report.at("cutting_planes").is_object());
    ASSERT_EQ(report.at("cutting_planes").size(), 2u);
    EXPECT_EQ(report.at("cutting_planes").at("inlet").at("point"),
              nlohmann::json({0.2, 0.0, 0.0}));
    EXPECT_EQ(report.at("cutting_planes").at("outlet").at("point"),
              nlohmann::json({0.6, 0.0, 0.0}));
    EXPECT_EQ(report.at("cutting_planes").at("inlet").at("keep_positive"), true);
    EXPECT_EQ(report.at("cutting_planes").at("outlet").at("keep_positive"), false);
    EXPECT_EQ(report.at("input_stl_sha256"), ONEFLOW::ComputeSha256(sourceBytes));
    EXPECT_EQ(report.at("case_metadata_marker"), "preserved");
    EXPECT_EQ(report.at("counts").at("source_triangle_count"), source.triangles.size());
    EXPECT_EQ(report.at("counts").at("side_triangle_count"), result.wall.triangles.size());
    EXPECT_EQ(report.at("counts").at("wall_triangle_count"), result.wall.triangles.size());
    EXPECT_EQ(report.at("counts").at("closed_surface_triangle_count"),
              result.closedSurface.triangles.size());
    EXPECT_EQ(report.at("counts").at("removed_degenerate_triangle_count"),
              result.removedDegenerateTriangleCount);
    EXPECT_EQ(report.at("counts").at("welded_vertex_count"), result.weldedVertexCount);
    EXPECT_EQ(report.at("source_edge_count"), result.sourceEdgeCount);
    EXPECT_EQ(report.at("source_edge_records").size(), result.sourceEdgeRecords.size());

    EXPECT_TRUE(std::filesystem::is_regular_file(output / "wall.stl"));
    EXPECT_TRUE(std::filesystem::is_regular_file(output / "inlet.stl"));
    EXPECT_TRUE(std::filesystem::is_regular_file(output / "outlet.stl"));
    EXPECT_TRUE(std::filesystem::is_regular_file(output / "inflow.stl"));
    EXPECT_TRUE(std::filesystem::is_regular_file(output / "outflow.stl"));
    const auto manifest = ONEFLOW::ReadAndValidateStlSurfaceRegionManifest(
        exported.regionManifestFile, exported.closedSurfaceFile);
    EXPECT_EQ(manifest.regions.size(), 3u);
    ASSERT_EQ(manifest.subregions.size(), 2u);
    EXPECT_EQ(manifest.subregions.at("inlet_port").parentRegion, "inflow");
    EXPECT_EQ(manifest.subregions.at("outlet_port").parentRegion, "outflow");
}


TEST(StlSurfaceCutTest, SharedExecutionAndExporterAggregateMultiplePortsByRegion)
{
    const auto source = MakeOutwardTetrahedron();
    ONEFLOW::StlCutRequest request;
    request.planes = {
        ONEFLOW::StlCutPlane{{0.8, 0.0, 0.0}, {1.0, 0.0, 0.0}, false, "main_left"},
        ONEFLOW::StlCutPlane{{0.0, 0.8, 0.0}, {0.0, 1.0, 0.0}, false, "branch"},
        ONEFLOW::StlCutPlane{{0.0, 0.0, 0.8}, {0.0, 0.0, 1.0}, false, "main_right"}};
    ONEFLOW::SetStlCutRegionAssignments(request, {
        {"main_left", "main_left_inflow", "inflow"},
        {"branch", "branch_inflow", "inflow"},
        {"main_right", "main_right_outflow", "outflow"}});

    const auto result = ONEFLOW::ExecuteStlCutRequest(source, request);
    const auto unique = std::to_string(
        std::chrono::steady_clock::now().time_since_epoch().count());
    const auto output = std::filesystem::temp_directory_path() /
        ("oneflow_stl_cut_multi_port_" + unique);
    struct Cleanup {
        std::filesystem::path path;
        ~Cleanup() {
            std::error_code error;
            std::filesystem::remove_all(path, error);
        }
    } cleanup{output};

    ONEFLOW::StlCutExportOptions options;
    options.outputDirectory = output;
    options.operation = "multi_port_region_aggregation_test";
    options.regionFileNames = {
        {"inflow", "inflow.stl"}, {"outflow", "outflow.stl"}};
    const auto exported = ONEFLOW::ExportStlCutResult(
        source, request, result, options);
    const auto manifest = ONEFLOW::ReadAndValidateStlSurfaceRegionManifest(
        exported.regionManifestFile, exported.closedSurfaceFile);

    ASSERT_EQ(manifest.subregions.size(), 3u);
    EXPECT_EQ(manifest.subregions.at("main_left_inflow").parentRegion, "inflow");
    EXPECT_EQ(manifest.subregions.at("branch_inflow").parentRegion, "inflow");
    EXPECT_EQ(manifest.subregions.at("main_right_outflow").parentRegion, "outflow");
    EXPECT_TRUE(manifest.regions.contains("inflow"));
    EXPECT_TRUE(manifest.regions.contains("outflow"));
    EXPECT_TRUE(std::filesystem::is_regular_file(output / "inflow.stl"));
    EXPECT_TRUE(std::filesystem::is_regular_file(output / "outflow.stl"));
}


TEST(StlSurfaceCutTest, UsesOnePlaneSetKernelForTwoThreeAndFourDisjointPorts)
{
    const auto source = MakeOutwardTetrahedron();
    const std::vector<ONEFLOW::StlCutPlane> planes{
        ONEFLOW::StlCutPlane{{0.8, 0.0, 0.0}, {1.0, 0.0, 0.0}, false, "x_vertex"},
        ONEFLOW::StlCutPlane{{0.0, 0.8, 0.0}, {0.0, 1.0, 0.0}, false, "y_vertex"},
        ONEFLOW::StlCutPlane{{0.0, 0.0, 0.8}, {0.0, 0.0, 1.0}, false, "z_vertex"},
        ONEFLOW::StlCutPlane{{0.2, 0.0, 0.0}, {1.0, 1.0, 1.0}, true, "origin_vertex"}};

    // These cuts truncate distinct tetrahedron vertices. Their boundary loops
    // are disjoint, so the fixture exercises increasing plane counts without
    // introducing the separately unsupported intersecting-cap condition.
    for (std::size_t planeCount : {2u, 3u, 4u})
    {
        ONEFLOW::StlCutRequest request;
        request.planes.assign(planes.begin(), planes.begin() + planeCount);

        // Exercise the canonical production entry point used by every
        // case adapter, not the implementation strategy directly.
        const auto result = ONEFLOW::ExecuteStlCutRequest(source, request);
        ASSERT_EQ(result.planeResults.size(), planeCount);
        ASSERT_TRUE(result.topology.IsClosedGenusZeroShell());
        EXPECT_TRUE(result.topology.HasConsistentOutwardOrientation());
        EXPECT_EQ(result.topology.connectedComponentCount, 1u);
        EXPECT_GT(result.topology.signedVolume, 0.0);

        for (const auto& plane : request.planes)
        {
            const auto& port = result.planeResults.at(plane.name);
            EXPECT_GE(port.boundaryLoop.size(), 3u) << plane.name;
            EXPECT_FALSE(port.cap.triangles.empty()) << plane.name;
        }
    }
}


TEST(StlIndexedSurfaceTest, RegistryRejectsClustersWhoseDiameterWouldExceedTolerance)
{
    ONEFLOW::StlVertexRegistry registry(1.0);
    const auto first = registry.Add({0.0, 0.0, 0.0});
    const auto merged = registry.Add({0.75, 0.0, 0.0});
    EXPECT_EQ(first, merged);
    EXPECT_THROW(registry.Add({1.5, 0.0, 0.0}), std::invalid_argument);
}

TEST(StlIndexedSurfaceTest, RegistryRejectsPointBridgingDistinctClusters)
{
    ONEFLOW::StlVertexRegistry registry(1.0);
    const auto first = registry.Add({0.0, 0.0, 0.0});
    const auto second = registry.Add({1.5, 0.0, 0.0});
    ASSERT_NE(first, second);
    EXPECT_THROW(registry.Add({0.75, 0.0, 0.0}), std::invalid_argument);
}

TEST(StlIndexedSurfaceTest, RegistryPreservesProvenanceForMergedOccurrences)
{
    ONEFLOW::StlVertexRegistry registry(1.0e-3);
    ONEFLOW::StlVertexProvenance a;
    a.kind = "source_vertex";
    a.sourceOccurrence = std::make_pair(0u, 0u);
    ONEFLOW::StlVertexProvenance b;
    b.kind = "source_vertex";
    b.sourceOccurrence = std::make_pair(1u, 2u);
    const auto id = registry.Add({0.0, 0.0, 0.0}, a);
    EXPECT_EQ(registry.Add({5.0e-4, 0.0, 0.0}, b), id);
    ASSERT_EQ(registry.Provenance(id).size(), 2u);
}

TEST(StlIndexedSurfaceTest, EdgeIntersectionCacheReusesOneIdPerEdgeAndPlane)
{
    ONEFLOW::StlMesh mesh;
    ONEFLOW::StlTriangle triangle;
    triangle.vertices = {{{0.0, 0.0, 0.0},
                          {1.0, 0.0, 0.0},
                          {0.0, 1.0, 0.0}}};
    mesh.triangles.push_back(triangle);
    auto surface = ONEFLOW::StlIndexedSurface::FromTriangles(mesh.triangles, 1.0e-9);
    const auto& ids = surface.Triangles().front();
    const auto edge = surface.EdgeId(ids[0], ids[1]);
    ONEFLOW::StlEdgeIntersectionCache cache;
    const auto first = cache.GetOrAdd(surface, edge, "cut_x", {0.5, 0.0, 0.0});
    const auto repeated = cache.GetOrAdd(surface, edge, "cut_x", {0.5, 0.0, 0.0});
    const auto otherPlane = cache.GetOrAdd(surface, edge, "cut_y", {0.25, 0.0, 0.0});
    EXPECT_EQ(first, repeated);
    EXPECT_NE(first, otherPlane);
    EXPECT_EQ(surface.Registry().Provenance(first).front().kind,
              "edge_plane_intersection");
}

TEST(StlIndexedSurfaceTest, SourceVertexAndEdgeIdsAreDeterministicAcrossFacetOrder)
{
    ONEFLOW::StlMesh mesh;
    ONEFLOW::StlTriangle a, b;
    a.vertices = {{{0.0, 0.0, 0.0}, {1.0, 0.0, 0.0}, {0.0, 1.0, 0.0}}};
    b.vertices = {{{1.0, 0.0, 0.0}, {1.0, 1.0, 0.0}, {0.0, 1.0, 0.0}}};
    mesh.triangles = {a, b};
    auto forward = ONEFLOW::StlIndexedSurface::FromTriangles(mesh.triangles, 1.0e-9);
    std::reverse(mesh.triangles.begin(), mesh.triangles.end());
    auto reverse = ONEFLOW::StlIndexedSurface::FromTriangles(mesh.triangles, 1.0e-9);
    EXPECT_EQ(forward.Registry().Points(), reverse.Registry().Points());
    EXPECT_EQ(forward.Edges(), reverse.Edges());
}

TEST(StlSurfaceCutTest, RegeneratesCompleteCoincidentSourceCapWhenRequested)
{
    const auto source = MakeOutwardTetrahedron();
    ONEFLOW::StlCutRequest request;
    request.tolerance = 1.0e-8;
    request.regenerateCoincidentCaps = true;

    ONEFLOW::StlCutPlane inlet;
    inlet.name = "inlet";
    inlet.point = {0.0, 0.0, 0.0};
    inlet.normal = {1.0, 0.0, 0.0};
    inlet.keepPositive = true;
    ONEFLOW::StlCutPlane outlet;
    outlet.name = "outlet";
    outlet.point = {0.6, 0.0, 0.0};
    outlet.normal = {1.0, 0.0, 0.0};
    outlet.keepPositive = false;
    request.planes = {inlet, outlet};

    const auto result = ONEFLOW::ExecuteStlCutRequest(source, request);
    const auto& inletResult = result.planeResults.at("inlet");
    ASSERT_FALSE(inletResult.cap.triangles.empty());
    EXPECT_FALSE(inletResult.capReusedFromSource);
    EXPECT_EQ(inletResult.boundaryLoop.size(), 3u);
    EXPECT_TRUE(result.topology.IsClosedGenusZeroShell());
    EXPECT_TRUE(result.topology.HasConsistentOutwardOrientation());
}

TEST(StlSurfaceCutTest, SnapPolicyProjectsNearPlaneSourceVertices)
{
    const auto source = MakeStationedRectangularPrism();
    ONEFLOW::StlCutRequest preserveRequest;
    preserveRequest.tolerance = 1.0e-8;

    ONEFLOW::StlCutPlane inlet;
    inlet.name = "inlet";
    inlet.point = {1.0 + 5.0e-9, 0.0, 0.0};
    inlet.normal = {1.0, 0.0, 0.0};
    inlet.keepPositive = true;
    ONEFLOW::StlCutPlane outlet;
    outlet.name = "outlet";
    outlet.point = {2.5, 0.0, 0.0};
    outlet.normal = {1.0, 0.0, 0.0};
    outlet.keepPositive = false;
    preserveRequest.planes = {inlet, outlet};
    const auto preserved = ONEFLOW::ExecuteStlCutRequest(source, preserveRequest);
    const auto& preservedLoop =
        preserved.planeResults.at("inlet").boundaryLoop;
    ASSERT_EQ(preservedLoop.size(), 4u);
    for (const auto& point : preservedLoop)
        EXPECT_NEAR(point[0], 1.0, 1.0e-12);

    ONEFLOW::StlCutRequest snapRequest = preserveRequest;
    snapRequest.sourceVertexPolicy = "snap";
    const auto snapped = ONEFLOW::ExecuteStlCutRequest(source, snapRequest);
    const auto& snappedLoop = snapped.planeResults.at("inlet").boundaryLoop;
    ASSERT_EQ(snappedLoop.size(), 4u);
    for (const auto& point : snappedLoop)
        EXPECT_NEAR(point[0], inlet.point[0], 1.0e-12);
    EXPECT_TRUE(snapped.topology.IsClosedGenusZeroShell());
}

