#include "NativeStlVolumeMeshPipeline.h"
#include "CfdBoundaryAdapter.h"
#include "TriangleRegionProvenance.h"
#include "StlMeshIO.h"
#include "GmshMeshReader.h"

#include <gtest/gtest.h>

#include <set>
#include <stdexcept>

TEST(NativeStlVolumeMeshPipelineTest, RejectsMissingStlAndManifestBeforeLaunchingGmsh)
{
    ONEFLOW::NativeStlVolumeMeshOptions options;
    options.volumeMesh.meshFile = "unused.msh";
    EXPECT_THROW(
        ONEFLOW::GenerateAndValidateNativeStlVolumeMesh(options),
        std::invalid_argument);
}

TEST(NativeStlVolumeMeshPipelineTest, RejectsInvalidMeshSizeBeforeReadingInput)
{
    ONEFLOW::NativeStlVolumeMeshOptions options;
    options.stlFile = "missing.stl";
    options.regionManifestFile = "missing.json";
    options.volumeMesh.meshFile = "unused.msh";
    options.meshSizeMin = 0.1;
    options.meshSizeMax = 0.05;
    EXPECT_THROW(
        ONEFLOW::GenerateAndValidateNativeStlVolumeMesh(options),
        std::invalid_argument);
}

TEST(TriangleRegionProvenanceTest, MapsArbitrarilyNamedRegionsToClassifiedEntities)
{
    ONEFLOW::StlMesh source;
    source.triangles = {
        {{{0, 0, 1}}, {{{0, 0, 0}, {1, 0, 0}, {0, 1, 0}}}, 0},
        {{{0, 0, 1}}, {{{2, 0, 0}, {3, 0, 0}, {2, 1, 0}}}, 0},
    };
    ONEFLOW::TriangleRegionAssignments assignments{{0, "inlet_cap"}, {1, "curved_wall"}};
    ONEFLOW::GmshMesh classified;
    classified.nodes = {
        {1, {0, 0, 0}}, {2, {1, 0, 0}}, {3, {0, 1, 0}},
        {4, {2, 0, 0}}, {5, {3, 0, 0}}, {6, {2, 1, 0}},
    };
    for (std::size_t i = 0; i < classified.nodes.size(); ++i)
        classified.nodeTagToIndex[classified.nodes[i].tag] = i;
    classified.elements = {
        {1, 2, 2, 17, {1, 2, 3}}, {2, 2, 2, 29, {4, 5, 6}},
    };

    const auto mapped = ONEFLOW::MapClassifiedSurfaceRegions(source, assignments, classified);
    EXPECT_EQ(mapped.at("inlet_cap"), (std::vector<long long>{17}));
    EXPECT_EQ(mapped.at("curved_wall"), (std::vector<long long>{29}));
}

TEST(TriangleRegionProvenanceTest, RejectsIncompleteAssignments)
{
    ONEFLOW::StlMesh source;
    source.triangles.resize(1);
    ONEFLOW::GmshMesh classified;
    EXPECT_THROW(ONEFLOW::MapClassifiedSurfaceRegions(source, {}, classified), std::invalid_argument);
}

TEST(CfdBoundaryAdapterTest, PreservesExistingBoundaryNamesByDefault)
{
    const ONEFLOW::CfdBoundaryAdapter adapter;
    EXPECT_EQ(adapter.ToCfdBoundary("wall"), "wall");
    EXPECT_EQ(adapter.ToCfdBoundary("inflow"), "inflow");
    EXPECT_EQ(adapter.ToCfdBoundary("outflow"), "outflow");
}

TEST(CfdBoundaryAdapterTest, MapsApplicationNamesToCfdBoundarySemantics)
{
    const ONEFLOW::CfdBoundaryAdapter adapter({
        {"supply", "inflow"},
        {"exhaust", "outflow"},
    });
    EXPECT_EQ(adapter.ToCfdBoundary("supply"), "inflow");
    EXPECT_EQ(adapter.ToCfdBoundary("exhaust"), "outflow");
    EXPECT_EQ(adapter.ToCfdBoundary("wall"), "wall");
}

TEST(CfdBoundaryAdapterTest, RejectsUnsupportedCfdBoundaryTargets)
{
    EXPECT_THROW(
        ONEFLOW::CfdBoundaryAdapter(
            std::map<std::string, std::string>{{"supply", "inlet"}}),
        std::invalid_argument);
}

TEST(CfdBoundaryAdapterTest, DefaultAndAliasedRegionsHaveIdenticalCfdSemantics)
{
    const ONEFLOW::CfdBoundaryAdapter legacy;
    const ONEFLOW::CfdBoundaryAdapter aliased({
        {"supply", "inflow"},
        {"exhaust", "outflow"},
    });

    const std::set<std::string> legacyPhysicalGroups{
        legacy.ToCfdBoundary("wall"),
        legacy.ToCfdBoundary("inflow"),
        legacy.ToCfdBoundary("outflow"),
    };
    const std::set<std::string> aliasedPhysicalGroups{
        aliased.ToCfdBoundary("wall"),
        aliased.ToCfdBoundary("supply"),
        aliased.ToCfdBoundary("exhaust"),
    };
    EXPECT_EQ(legacyPhysicalGroups, aliasedPhysicalGroups);
}
