#include "PipeGeometryConstructors.h"
#include "StlSurfaceTopology.h"

#include <gtest/gtest.h>

#include <cmath>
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

TEST(PipeGeometryConstructorsTest, BuildsVariableSectionPipeWithAnalyticVolume)
{
    ONEFLOW::VariableSectionPipeParameters parameters;
    parameters.circumferentialDivisions = 64;
    parameters.stations = {
        {0.0, 0.02, 4},
        {0.1, 0.03, 8},
        {0.3, 0.05, 1}};

    const auto interpolated =
        ONEFLOW::InterpolateVariableSectionPipeStations(parameters);
    ASSERT_EQ(interpolated.size(), 13u);
    EXPECT_DOUBLE_EQ(interpolated.front().x, 0.0);
    EXPECT_DOUBLE_EQ(interpolated.front().radius, 0.02);
    EXPECT_NEAR(interpolated[2].radius, 0.025, 1.0e-14);
    EXPECT_DOUBLE_EQ(interpolated.back().x, 0.3);
    EXPECT_DOUBLE_EQ(interpolated.back().radius, 0.05);

    const double expectedVolume =
        3.14159265358979323846 * 0.1 *
            (0.02 * 0.02 + 0.02 * 0.03 + 0.03 * 0.03) / 3.0 +
        3.14159265358979323846 * 0.2 *
            (0.03 * 0.03 + 0.03 * 0.05 + 0.05 * 0.05) / 3.0;
    EXPECT_NEAR(
        ONEFLOW::ComputeVariableSectionPipeAnalyticVolume(parameters),
        expectedVolume, expectedVolume * 1.0e-12);

    const auto result = ONEFLOW::BuildVariableSectionPipeSurface(parameters);
    ASSERT_EQ(result.triangleRegions.size(), result.mesh.triangles.size());
    const auto topology = ONEFLOW::AnalyzeStlSurface(result.mesh);
    EXPECT_TRUE(topology.IsClosedGenusZeroShell());
    EXPECT_TRUE(topology.HasConsistentOutwardOrientation());
    EXPECT_NEAR(topology.signedVolume, expectedVolume, expectedVolume * 0.01);
    EXPECT_EQ(result.mesh.triangles.size(), 2u * 12u * 64u + 2u * 64u);
}

TEST(PipeGeometryConstructorsTest, RejectsInvalidVariableSectionPipeParameters)
{
    ONEFLOW::VariableSectionPipeParameters parameters;
    EXPECT_THROW(
        ONEFLOW::BuildVariableSectionPipeSurface(parameters),
        std::invalid_argument);

    parameters.stations = {{0.0, 0.02, 2}, {0.1, 0.0, 1}};
    EXPECT_THROW(
        ONEFLOW::ValidateVariableSectionPipeParameters(parameters),
        std::invalid_argument);

    parameters.stations = {{0.0, 0.02, 2}, {0.0, 0.03, 1}};
    EXPECT_THROW(
        ONEFLOW::ValidateVariableSectionPipeParameters(parameters),
        std::invalid_argument);

    parameters.stations = {{0.0, 0.02, 0}, {0.1, 0.03, 1}};
    EXPECT_THROW(
        ONEFLOW::ValidateVariableSectionPipeParameters(parameters),
        std::invalid_argument);

    parameters.stations = {{0.0, 0.02, 2}, {0.1, 0.03, 1}};
    parameters.circumferentialDivisions = 6;
    EXPECT_THROW(
        ONEFLOW::ValidateVariableSectionPipeParameters(parameters),
        std::invalid_argument);
}

TEST(PipeGeometryConstructorsTest, SupportsMinimumCircularResolution)
{
    ONEFLOW::VariableSectionPipeParameters parameters;
    parameters.circumferentialDivisions = 8;
    parameters.stations = {{0.0, 0.1, 4}, {1.0, 0.2, 1}};

    const auto result = ONEFLOW::BuildVariableSectionPipeSurface(parameters);
    const auto topology = ONEFLOW::AnalyzeStlSurface(result.mesh);
    const double pi = 3.14159265358979323846;
    const double polygonAreaRatio =
        8.0 * std::sin(2.0 * pi / 8.0) / (2.0 * pi);
    const double facetedVolume =
        ONEFLOW::ComputeVariableSectionPipeAnalyticVolume(parameters) *
        polygonAreaRatio;
    EXPECT_TRUE(topology.IsClosedGenusZeroShell());
    EXPECT_NEAR(topology.signedVolume, facetedVolume, facetedVolume * 1.0e-10);
}

} // namespace
