#include "StlSurfaceSweep.h"
#include "StlSurfaceTopology.h"

#include <gtest/gtest.h>

#include <algorithm>
#include <array>
#include <stdexcept>
#include <vector>

namespace {

ONEFLOW::StlSweepStation MakeStation(
    double x, double halfWidth, double halfHeight)
{
    ONEFLOW::StlSweepStation station;
    station.center = {x, 0.0, 0.0};
    station.tangent = {1.0, 0.0, 0.0};
    station.normal = {0.0, 1.0, 0.0};
    station.profile = {
        {-halfWidth, -halfHeight},
        { halfWidth, -halfHeight},
        { halfWidth,  halfHeight},
        {-halfWidth,  halfHeight}};
    return station;
}

TEST(StlSurfaceSweepTest, BuildsClosedVariableSectionDuctWithSemanticRegions)
{
    const std::vector<ONEFLOW::StlSweepStation> stations = {
        MakeStation(0.0, 1.0, 0.5),
        MakeStation(2.0, 0.75, 0.4),
        MakeStation(4.0, 0.5, 0.25)};
    const auto result = ONEFLOW::BuildStlSweptSurface(stations);

    ASSERT_EQ(result.mesh.triangles.size(), 2 * 2 * 4 + 2 * 4);
    ASSERT_EQ(result.triangleRegions.size(), result.mesh.triangles.size());
    EXPECT_EQ(result.triangleRegions.front(), "wall");
    EXPECT_EQ(result.triangleRegions[8], "wall");
    EXPECT_EQ(result.triangleRegions[16], "inflow");
    EXPECT_EQ(result.triangleRegions[result.triangleRegions.size() - 8], "inflow");
    EXPECT_EQ(result.triangleRegions.back(), "outflow");

    const auto topology = ONEFLOW::AnalyzeStlSurface(result.mesh);
    EXPECT_TRUE(topology.IsClosedGenusZeroShell());
    EXPECT_TRUE(topology.HasConsistentOutwardOrientation());

    std::size_t wall = 0, inlet = 0, outlet = 0;
    for (const auto& name : result.triangleRegions)
    {
        if (name == "wall") ++wall;
        else if (name == "inflow") ++inlet;
        else if (name == "outflow") ++outlet;
    }
    EXPECT_EQ(wall, 16);
    EXPECT_EQ(inlet, 4);
    EXPECT_EQ(outlet, 4);
}

TEST(StlSurfaceSweepTest, SupportsOpenSweepsWithoutEndCaps)
{
    ONEFLOW::StlSurfaceSweepOptions options;
    options.capStart = false;
    options.capEnd = false;
    const auto result = ONEFLOW::BuildStlSweptSurface(
        {MakeStation(0.0, 1.0, 1.0), MakeStation(1.0, 1.0, 1.0)}, options);
    EXPECT_EQ(result.mesh.triangles.size(), 16);
    for (const auto& name : result.triangleRegions)
        EXPECT_EQ(name, "wall");
}

TEST(StlSurfaceSweepTest, RejectsMismatchedProfileCorrespondence)
{
    auto first = MakeStation(0.0, 1.0, 1.0);
    auto second = MakeStation(1.0, 1.0, 1.0);
    second.profile.pop_back();
    EXPECT_THROW(
        ONEFLOW::BuildStlSweptSurface({first, second}),
        std::invalid_argument);
}


TEST(StlSurfaceSweepTest, RejectsSelfIntersectingStarProfiles)
{
    auto station = MakeStation(0.0, 1.0, 1.0);
    station.profile = {
        {0.0, 1.0},
        {0.588, -0.809},
        {-0.951, 0.309},
        {0.951, 0.309},
        {-0.588, -0.809}};
    EXPECT_THROW(
        ONEFLOW::BuildStlSweptSurface({station, station}),
        std::invalid_argument);
}

TEST(StlSurfaceSweepTest, RejectsNonConvexOrReversedProfiles)
{
    auto station = MakeStation(0.0, 1.0, 1.0);
    station.profile = {
        {-1.0, -1.0}, {1.0, -1.0}, {0.0, 0.0}, {-1.0, 1.0}};
    EXPECT_THROW(
        ONEFLOW::BuildStlSweptSurface({station, MakeStation(1.0, 1.0, 1.0)}),
        std::invalid_argument);

    station = MakeStation(0.0, 1.0, 1.0);
    std::reverse(station.profile.begin(), station.profile.end());
    EXPECT_THROW(
        ONEFLOW::BuildStlSweptSurface({station, MakeStation(1.0, 1.0, 1.0)}),
        std::invalid_argument);
}

} // namespace
