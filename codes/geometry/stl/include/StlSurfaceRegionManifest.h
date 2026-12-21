#pragma once

#include <cstddef>
#include <filesystem>
#include <map>
#include <string>

namespace ONEFLOW {

struct StlRegionArtifact
{
    std::filesystem::path file;
    std::string sha256;
    std::size_t triangleCount{0};
    std::string parentRegion;
};

struct StlSurfaceRegionManifest
{
    std::string closedSurfaceSha256;
    std::map<std::string, StlRegionArtifact> regions;
    std::map<std::string, StlRegionArtifact> subregions;
};

// Read the version-1 OneFLOW region manifest and verify every referenced
// artifact, checksum, triangle count, and exact region/subregion partition.
// All artifact paths are constrained to simple filenames beside the manifest.
StlSurfaceRegionManifest ReadAndValidateStlSurfaceRegionManifest(
    const std::filesystem::path& manifestFile,
    const std::filesystem::path& closedSurfaceFile,
    double coordinateTolerance = 1.0e-8);

} // namespace ONEFLOW
