#include "PipeGeometryConstructors.h"
#include "StlSurfaceTopology.h"

#include <gtest/gtest.h>

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

namespace {

TEST(PipeGeometryConstructorsTest, BuildsClosedSphericalProfileSweepForSBend)
{
    const ONEFLOW::SBendParameters parameters;
    const auto result = ONEFLOW::BuildSBendSurface(parameters);

    ASSERT_EQ(result.triangleRegions.size(), result.mesh.triangles.size());
    const auto topology = ONEFLOW::AnalyzeStlSurface(result.mesh);
    EXPECT_TRUE(topology.IsClosedGenusZeroShell());
    EXPECT_TRUE(topology.HasConsistentOutwardOrientation());

    std::size_t wall = 0;
    std::size_t inflow = 0;
    std::size_t outflow = 0;
    for (const auto& region : result.triangleRegions)
    {
        if (region == "wall") ++wall;
        else if (region == "inflow") ++inflow;
        else if (region == "outflow") ++outflow;
        else FAIL() << "Unexpected pipe boundary region: " << region;
    }

    const std::size_t intervals = static_cast<std::size_t>(
        parameters.inletDivisions + 2 * parameters.arcDivisions +
        parameters.outletDivisions);
    EXPECT_EQ(wall, 2 * intervals *
        static_cast<std::size_t>(parameters.circumferentialDivisions));
    EXPECT_EQ(inflow, static_cast<std::size_t>(parameters.circumferentialDivisions));
    EXPECT_EQ(outflow, static_cast<std::size_t>(parameters.circumferentialDivisions));

    const double angle = parameters.arcAngleDegrees * 3.14159265358979323846 / 180.0;
    const double analyticVolume = 3.14159265358979323846 *
        parameters.radius * parameters.radius *
        (parameters.inletLength + parameters.outletLength +
         2.0 * parameters.centerlineRadius * angle);
    EXPECT_NEAR(topology.signedVolume, analyticVolume, analyticVolume * 0.03);
}

TEST(PipeGeometryConstructorsTest, RejectsInvalidSBendParameters)
{
    auto parameters = ONEFLOW::SBendParameters{};
    parameters.centerlineRadius = parameters.radius;
    EXPECT_THROW(ONEFLOW::BuildSBendSurface(parameters), std::invalid_argument);

    parameters = {};
    parameters.arcAngleDegrees = 90.0;
    EXPECT_THROW(ONEFLOW::BuildSBendSurface(parameters), std::invalid_argument);

    parameters = {};
    parameters.arcDivisions = 1;
    EXPECT_THROW(ONEFLOW::BuildSBendSurface(parameters), std::invalid_argument);
}

TEST(PipeGeometryConstructorsTest, MatchesVariableSectionPipeCosineReference)
{
    const ONEFLOW::VariableSectionPipeParameters parameters;
    const auto stations =
        ONEFLOW::InterpolateVariableSectionPipeStations(parameters);

    ASSERT_EQ(stations.size(), 49u);
    EXPECT_DOUBLE_EQ(stations.front().x, -2.0);
    EXPECT_DOUBLE_EQ(stations.front().radius, 0.5);
    EXPECT_DOUBLE_EQ(stations[8].x, 0.0);
    EXPECT_DOUBLE_EQ(stations[8].radius, 0.5);
    EXPECT_NEAR(stations[24].x, 2.0, 1.0e-14);
    EXPECT_NEAR(stations[24].radius, 0.75, 1.0e-14);
    EXPECT_DOUBLE_EQ(stations[40].x, 4.0);
    EXPECT_DOUBLE_EQ(stations[40].radius, 1.0);
    EXPECT_DOUBLE_EQ(stations.back().x, 8.0);
    EXPECT_DOUBLE_EQ(stations.back().radius, 1.0);

    const double expectedVolume = 3.14159265358979323846 *
        (0.5 * 0.5 * 2.0 +
         4.0 * (0.75 * 0.75 + 0.25 * 0.25 / 2.0) +
         1.0 * 1.0 * 2.0);
    EXPECT_NEAR(
        ONEFLOW::ComputeVariableSectionPipeAnalyticVolume(parameters),
        expectedVolume, expectedVolume * 1.0e-12);

    const auto result = ONEFLOW::BuildVariableSectionPipeSurface(parameters);
    ASSERT_EQ(result.triangleRegions.size(), result.mesh.triangles.size());
    const auto topology = ONEFLOW::AnalyzeStlSurface(result.mesh);
    EXPECT_TRUE(topology.IsClosedGenusZeroShell());
    EXPECT_TRUE(topology.HasConsistentOutwardOrientation());
    EXPECT_NEAR(topology.signedVolume, expectedVolume, expectedVolume * 0.01);
    EXPECT_EQ(result.mesh.triangles.size(), 2u * 48u * 48u + 2u * 48u);
}

TEST(PipeGeometryConstructorsTest, RejectsInvalidVariableSectionPipeParameters)
{
    ONEFLOW::VariableSectionPipeParameters parameters;
    parameters.inletDiameter = 0.0;
    EXPECT_THROW(
        ONEFLOW::BuildVariableSectionPipeSurface(parameters),
        std::invalid_argument);

    parameters = {};
    parameters.diffuserDivisions = 1;
    EXPECT_THROW(
        ONEFLOW::ValidateVariableSectionPipeParameters(parameters),
        std::invalid_argument);

    parameters = {};
    parameters.circumferentialDivisions = 6;
    EXPECT_THROW(
        ONEFLOW::ValidateVariableSectionPipeParameters(parameters),
        std::invalid_argument);

    parameters = {};
    parameters.outletLength = std::numeric_limits<double>::quiet_NaN();
    EXPECT_THROW(
        ONEFLOW::ValidateVariableSectionPipeParameters(parameters),
        std::invalid_argument);
}

} // namespace
