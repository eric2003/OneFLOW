#include "GeometryHash.h"
#include "GmshMeshReader.h"
#include "StlMeshIO.h"
#include "TjunctionSurfaceExporter.h"

#include <nlohmann/json.hpp>
#include <gtest/gtest.h>

#include <chrono>
#include <filesystem>
#include <fstream>
#include <iterator>
#include <map>
#include <set>
#include <stdexcept>
#include <string>

namespace {
using Json = nlohmann::json;

class TemporaryDirectory
{
public:
    TemporaryDirectory()
    {
        path_ = std::filesystem::temp_directory_path() /
            ("oneflow_tjunction_export_" +
             std::to_string(std::chrono::steady_clock::now().time_since_epoch().count()));
        std::filesystem::create_directories(path_);
    }
    ~TemporaryDirectory()
    {
        std::error_code error;
        std::filesystem::remove_all(path_, error);
    }
    std::filesystem::path File(const std::string& name) const { return path_ / name; }
private:
    std::filesystem::path path_;
};

Json Triangle(double z)
{
    return Json::array({
        Json::array({0.0, 0.0, z}),
        Json::array({1.0, 0.0, z}),
        Json::array({0.0, 1.0, z})
    });
}

Json MakeRequest(const std::filesystem::path& output, const std::string& mode)
{
    return {
        {"schema", "oneflow.tjunction-surface-export-request"},
        {"version", 1},
        {"output", output.string()},
        {"operating_mode", mode},
        {"wall_faces", Json::array({Triangle(0.0)})},
        {"port_faces", {
            {"main_left", Json::array({Triangle(1.0)})},
            {"main_right", Json::array({Triangle(2.0)})},
            {"branch", Json::array({Triangle(3.0)})}
        }},
        {"additional_subregions", {
            {"wall_planar_000", Json::array({Triangle(4.0)})}
        }}
    };
}

void WriteJson(const std::filesystem::path& path, const Json& value)
{
    std::filesystem::create_directories(path.parent_path());
    std::ofstream output(path);
    ASSERT_TRUE(output.good());
    output << value.dump(2) << '\n';
    ASSERT_TRUE(output.good());
}

Json ReadJson(const std::filesystem::path& path)
{
    std::ifstream input(path);
    EXPECT_TRUE(input.good());
    return Json::parse(input);
}

TEST(TjunctionSurfaceExporterTest, ExportsAllOperatingModesAndStablePortSubregions)
{
    TemporaryDirectory temporary;
    const std::map<std::string, std::set<std::string>> expected{
        {"main_left_branch_inlets", {
            "main_left_inflow", "branch_inflow", "main_right_outflow", "wall_planar_000"}},
        {"main_inlets", {
            "main_left_inflow", "main_right_inflow", "branch_outflow", "wall_planar_000"}},
        {"branch_inlet", {
            "main_left_outflow", "main_right_outflow", "branch_inflow", "wall_planar_000"}}
    };

    for (const auto& [mode, expectedSubregions] : expected) {
        const auto output = temporary.File(mode + "/tee.stl");
        const auto requestPath = temporary.File(mode + "/request.json");
        const auto resultPath = temporary.File(mode + "/result.json");
        WriteJson(requestPath, MakeRequest(output, mode));

        ASSERT_NO_THROW(ONEFLOW::ExportTjunctionSurfaceRequest(
            requestPath.string(), resultPath.string()));

        const Json result = ReadJson(resultPath);
        ASSERT_EQ(result.at("schema"), "oneflow.tjunction-surface-export-result");
        ASSERT_EQ(result.at("version"), 1);
        ASSERT_EQ(result.at("status"), "success");
        EXPECT_EQ(result.at("surface").at("triangle_count"), 4);
        EXPECT_EQ(result.at("regions").size(), 3u);
        EXPECT_EQ(result.at("subregions").size(), 4u);

        std::set<std::string> actualSubregions;
        for (auto it = result.at("subregions").begin();
             it != result.at("subregions").end(); ++it)
            actualSubregions.insert(it.key());
        EXPECT_EQ(actualSubregions, expectedSubregions);

        const auto closed = ONEFLOW::StlMeshReader::Read(
            output.string(), ONEFLOW::StlFormat::Binary);
        EXPECT_EQ(closed.triangles.size(), 4u);
        const Json manifest = ReadJson(temporary.File(mode + "/region_manifest.json"));
        EXPECT_EQ(manifest.at("schema"), "oneflow.stl-surface-regions");
        EXPECT_EQ(manifest.at("closed_surface_sha256"), result.at("closed_surface_sha256"));
        std::ifstream bytes(output, std::ios::binary);
        const std::string fileBytes{
            std::istreambuf_iterator<char>(bytes), std::istreambuf_iterator<char>()};
        EXPECT_EQ(ONEFLOW::ComputeSha256(fileBytes), result.at("closed_surface_sha256"));
        EXPECT_EQ(manifest.at("subregions").at("wall_planar_000").at("parent_region"), "wall");
    }
}

TEST(TjunctionSurfaceExporterTest, RejectsUnsupportedVersionWithoutWritingArtifacts)
{
    TemporaryDirectory temporary;
    const auto output = temporary.File("tee.stl");
    const auto requestPath = temporary.File("request.json");
    WriteJson(requestPath, MakeRequest(output, "main_left_branch_inlets"));
    Json request = ReadJson(requestPath);
    request["version"] = 99;
    WriteJson(requestPath, request);

    EXPECT_THROW(ONEFLOW::ExportTjunctionSurfaceRequest(
        requestPath.string(), temporary.File("result.json").string()),
        std::invalid_argument);
    EXPECT_FALSE(std::filesystem::exists(output));
}


TEST(TjunctionSurfaceExporterTest, ExportsNamedGmshSurfaceGroupsThroughNativeBridge)
{
    TemporaryDirectory temporary;
    ONEFLOW::GmshMesh mesh;
    const std::array<std::string, 4> names{
        "wall", "main_left", "main_right", "branch"};
    const std::array<std::array<std::array<double, 3>, 3>, 4> triangles{{
        {{{0.0, 0.0, 0.0}, {1.0, 0.0, 0.0}, {0.0, 1.0, 0.0}}},
        {{{0.0, 0.0, 1.0}, {1.0, 0.0, 1.0}, {0.0, 1.0, 1.0}}},
        {{{0.0, 0.0, 2.0}, {1.0, 0.0, 2.0}, {0.0, 1.0, 2.0}}},
        {{{0.0, 0.0, 3.0}, {1.0, 0.0, 3.0}, {0.0, 1.0, 3.0}}}
    }};

    long long nextNodeTag = 1;
    for (std::size_t region = 0; region < names.size(); ++region) {
        const long long entityTag = static_cast<long long>(region + 1);
        const long long physicalTag = static_cast<long long>(region + 1);
        mesh.physicalNames[{2, physicalTag}] = names[region];
        mesh.entityPhysicalTags[{2, entityTag}] = {physicalTag};
        std::vector<long long> nodeTags;
        for (const auto& point : triangles[region]) {
            const std::size_t index = mesh.nodes.size();
            mesh.nodes.push_back({
                nextNodeTag, point, 2, entityTag, {}});
            mesh.nodeTagToIndex[nextNodeTag] = index;
            nodeTags.push_back(nextNodeTag++);
        }
        mesh.elements.push_back({
            static_cast<long long>(region + 1), 2, 2, entityTag, nodeTags});
    }

    const auto output = temporary.File("tee.stl");
    const auto resultPath = temporary.File("result.json");
    ASSERT_NO_THROW(ONEFLOW::ExportTjunctionSurfaceMesh(
        mesh, output.string(), "main_left_branch_inlets", resultPath.string()));

    const Json result = ReadJson(resultPath);
    EXPECT_EQ(result.at("status"), "success");
    EXPECT_EQ(result.at("surface").at("triangle_count"), 4);
    EXPECT_EQ(result.at("subregions").size(), 3u);
    const auto closed = ONEFLOW::StlMeshReader::Read(
        output.string(), ONEFLOW::StlFormat::Binary);
    EXPECT_EQ(closed.triangles.size(), 4u);
    EXPECT_FALSE(std::filesystem::exists(output.string() + ".request.json"));
}

TEST(TjunctionSurfaceExporterTest, AcceptsOperatingModePhysicalNamesAsWellAsStablePortNames)
{
    TemporaryDirectory temporary;
    const std::map<std::string, std::array<std::string, 3>> modeNames{
        {"main_left_branch_inlets", {"main_left_inflow", "main_right_outflow", "branch_inflow"}},
        {"main_inlets", {"main_left_inflow", "main_right_inflow", "branch_outflow"}},
        {"branch_inlet", {"main_left_outflow", "main_right_outflow", "branch_inflow"}}
    };
    const std::array<std::array<std::array<double, 3>, 3>, 4> triangles{{
        {{{0.0, 0.0, 0.0}, {1.0, 0.0, 0.0}, {0.0, 1.0, 0.0}}},
        {{{0.0, 0.0, 1.0}, {1.0, 0.0, 1.0}, {0.0, 1.0, 1.0}}},
        {{{0.0, 0.0, 2.0}, {1.0, 0.0, 2.0}, {0.0, 1.0, 2.0}}},
        {{{0.0, 0.0, 3.0}, {1.0, 0.0, 3.0}, {0.0, 1.0, 3.0}}}
    }};

    for (const auto& [mode, portNames] : modeNames) {
        ONEFLOW::GmshMesh mesh;
        const std::array<std::string, 4> names{
            "wall", portNames[0], portNames[1], portNames[2]};
        long long nextNodeTag = 1;
        for (std::size_t region = 0; region < names.size(); ++region) {
            const long long entityTag = static_cast<long long>(region + 1);
            const long long physicalTag = static_cast<long long>(region + 1);
            mesh.physicalNames[{2, physicalTag}] = names[region];
            mesh.entityPhysicalTags[{2, entityTag}] = {physicalTag};
            std::vector<long long> nodeTags;
            for (const auto& point : triangles[region]) {
                const std::size_t index = mesh.nodes.size();
                mesh.nodes.push_back({nextNodeTag, point, 2, entityTag, {}});
                mesh.nodeTagToIndex[nextNodeTag] = index;
                nodeTags.push_back(nextNodeTag++);
            }
            mesh.elements.push_back({
                static_cast<long long>(region + 1), 2, 2, entityTag, nodeTags});
        }

        const auto output = temporary.File(mode + "/tee.stl");
        const auto resultPath = temporary.File(mode + "/result.json");
        ASSERT_NO_THROW(ONEFLOW::ExportTjunctionSurfaceMesh(
            mesh, output.string(), mode, resultPath.string()));
        const Json result = ReadJson(resultPath);
        ASSERT_EQ(result.at("subregions").size(), 3u);
        for (const auto& name : portNames)
            EXPECT_TRUE(result.at("subregions").contains(name));
        EXPECT_EQ(ONEFLOW::StlMeshReader::Read(
            output.string(), ONEFLOW::StlFormat::Binary).triangles.size(), 4u);
    }
}

} // namespace
