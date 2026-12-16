#include "NativeStlVolumeMeshPipeline.h"

#include <gtest/gtest.h>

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
