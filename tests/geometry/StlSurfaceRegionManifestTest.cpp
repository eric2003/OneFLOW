#include "GeometryHash.h"
#include "StlMeshIO.h"
#include "StlSurfaceRegionManifest.h"

#include <nlohmann/json.hpp>
#include <gtest/gtest.h>

#include <chrono>
#include <filesystem>
#include <fstream>
#include <iterator>
#include <string>

namespace {
using Json = nlohmann::json;
namespace fs = std::filesystem;

class TemporaryDirectory
{
public:
    TemporaryDirectory()
    {
        path_ = fs::temp_directory_path() /
            ("oneflow_region_manifest_" +
             std::to_string(std::chrono::steady_clock::now().time_since_epoch().count()));
        fs::create_directories(path_);
    }
    ~TemporaryDirectory()
    {
        std::error_code error;
        fs::remove_all(path_, error);
    }
    fs::path File(const std::string& name) const { return path_ / name; }
private:
    fs::path path_;
};

ONEFLOW::StlMesh MakeMesh(double offset)
{
    ONEFLOW::StlMesh mesh;
    ONEFLOW::StlTriangle triangle;
    triangle.vertices = {{{offset, 0.0, 0.0},
                          {offset + 1.0, 0.0, 0.0},
                          {offset, 1.0, 0.0}}};
    mesh.triangles.push_back(triangle);
    return mesh;
}

ONEFLOW::StlMesh MakeCombinedMesh()
{
    ONEFLOW::StlMesh mesh;
    for (double offset : {0.0, 2.0, 4.0}) {
        const auto patch = MakeMesh(offset);
        mesh.triangles.insert(mesh.triangles.end(),
            patch.triangles.begin(), patch.triangles.end());
    }
    return mesh;
}

void WriteJson(const fs::path& path, const Json& value)
{
    std::ofstream output(path);
    ASSERT_TRUE(output.good());
    output << value.dump(2) << '\n';
    ASSERT_TRUE(output.good());
}

std::string Sha256(const fs::path& path)
{
    std::ifstream input(path, std::ios::binary);
    const std::string bytes{std::istreambuf_iterator<char>{input},
                            std::istreambuf_iterator<char>{}};
    return ONEFLOW::ComputeSha256(bytes);
}

Json Record(const fs::path& path, std::size_t triangles = 1)
{
    return {{"file", path.filename().string()},
            {"sha256", Sha256(path)},
            {"triangle_count", triangles}};
}

Json MakeManifest(const fs::path& directory)
{
    fs::create_directories(directory);
    const auto closed = directory / "closed.stl";
    const auto wall = directory / "wall.stl";
    const auto inflow = directory / "inflow.stl";
    const auto outflow = directory / "outflow.stl";
    const auto wallPatch = directory / "wall_patch.stl";
    ONEFLOW::StlMeshWriter::WriteBinary(closed.string(), MakeCombinedMesh());
    ONEFLOW::StlMeshWriter::WriteBinary(wall.string(), MakeMesh(0.0));
    ONEFLOW::StlMeshWriter::WriteBinary(inflow.string(), MakeMesh(2.0));
    ONEFLOW::StlMeshWriter::WriteBinary(outflow.string(), MakeMesh(4.0));
    ONEFLOW::StlMeshWriter::WriteBinary(wallPatch.string(), MakeMesh(0.0));
    return {
        {"schema", "oneflow.stl-surface-regions"},
        {"version", 1},
        {"closed_surface_sha256", Sha256(closed)},
        {"regions", {
            {"wall", Record(wall)},
            {"inflow", Record(inflow)},
            {"outflow", Record(outflow)}
        }},
        {"subregions", {
            {"wall_planar_000", {
                {"file", wallPatch.filename().string()},
                {"sha256", Sha256(wallPatch)},
                {"triangle_count", std::size_t{1}},
                {"parent_region", "wall"}
            }}
        }}
    };
}

TEST(StlSurfaceRegionManifestTest, ValidatesChecksumsAndExactRegionPartitions)
{
    TemporaryDirectory temporary;
    const auto directory = temporary.File("artifacts");
    const auto manifest = MakeManifest(directory);
    const auto manifestPath = directory / "region_manifest.json";
    WriteJson(manifestPath, manifest);
    const auto result = ONEFLOW::ReadAndValidateStlSurfaceRegionManifest(
        manifestPath, directory / "closed.stl");
    EXPECT_EQ(result.regions.size(), 3u);
    ASSERT_EQ(result.subregions.size(), 1u);
    EXPECT_EQ(result.subregions.at("wall_planar_000").parentRegion, "wall");
}

TEST(StlSurfaceRegionManifestTest, RejectsModifiedClosedSurface)
{
    TemporaryDirectory temporary;
    const auto directory = temporary.File("artifacts");
    Json manifest = MakeManifest(directory);
    ONEFLOW::StlMeshWriter::WriteBinary(
        (directory / "closed.stl").string(), MakeMesh(10.0));
    const auto manifestPath = directory / "region_manifest.json";
    WriteJson(manifestPath, manifest);
    EXPECT_THROW(ONEFLOW::ReadAndValidateStlSurfaceRegionManifest(
        manifestPath, directory / "closed.stl"), std::runtime_error);
}

TEST(StlSurfaceRegionManifestTest, RejectsUnsafeArtifactPath)
{
    TemporaryDirectory temporary;
    const auto directory = temporary.File("artifacts");
    Json manifest = MakeManifest(directory);
    manifest["regions"]["wall"]["file"] = "../wall.stl";
    const auto manifestPath = directory / "region_manifest.json";
    WriteJson(manifestPath, manifest);
    EXPECT_THROW(ONEFLOW::ReadAndValidateStlSurfaceRegionManifest(
        manifestPath, directory / "closed.stl"), std::invalid_argument);
}

TEST(StlSurfaceRegionManifestTest, RejectsSubregionThatDoesNotPartitionParent)
{
    TemporaryDirectory temporary;
    const auto directory = temporary.File("artifacts");
    Json manifest = MakeManifest(directory);
    const auto patch = directory / "wall_patch.stl";
    ONEFLOW::StlMeshWriter::WriteBinary(patch.string(), MakeMesh(8.0));
    manifest["subregions"]["wall_planar_000"]["sha256"] = Sha256(patch);
    const auto manifestPath = directory / "region_manifest.json";
    WriteJson(manifestPath, manifest);
    EXPECT_THROW(ONEFLOW::ReadAndValidateStlSurfaceRegionManifest(
        manifestPath, directory / "closed.stl"), std::runtime_error);
}

} // namespace
