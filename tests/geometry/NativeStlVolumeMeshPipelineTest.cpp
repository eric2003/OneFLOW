#include "NativeStlVolumeMeshPipeline.h"
#include "CfdBoundaryAdapter.h"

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
