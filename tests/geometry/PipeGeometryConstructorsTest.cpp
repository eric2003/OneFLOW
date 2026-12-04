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

} // namespace
