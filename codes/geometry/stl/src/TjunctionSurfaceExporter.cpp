#include "TjunctionSurfaceExporter.h"

#include "GeometryHash.h"
#include "GmshMeshReader.h"
#include "StlMeshIO.h"

#include <nlohmann/json.hpp>

#include <algorithm>
#include <array>
#include <cctype>
#include <cmath>
#include <cstdint>
#include <chrono>
#include <filesystem>
#include <fstream>
#include <iterator>
#include <map>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

namespace ONEFLOW {
namespace {
using Json = nlohmann::json;
using Point = std::array<double, 3>;
using Face = std::array<Point, 3>;
using Faces = std::vector<Face>;

constexpr const char* RequestSchema = "oneflow.tjunction-surface-export-request";
constexpr const char* ResultSchema = "oneflow.tjunction-surface-export-result";
constexpr const char* ManifestSchema = "oneflow.stl-surface-regions";
constexpr std::array<const char*, 3> PortNames{
    "main_left", "main_right", "branch"};

using ModeMap = std::vector<std::pair<std::string, std::pair<std::string, std::string>>>;
const std::map<std::string, ModeMap> OperatingModes{
    {"main_left_branch_inlets", {
        {"main_left", {"inflow", "main_left_inflow"}},
        {"main_right", {"outflow", "main_right_outflow"}},
        {"branch", {"inflow", "branch_inflow"}}}},
    {"main_inlets", {
        {"main_left", {"inflow", "main_left_inflow"}},
        {"main_right", {"inflow", "main_right_inflow"}},
        {"branch", {"outflow", "branch_outflow"}}}},
    {"branch_inlet", {
        {"main_left", {"outflow", "main_left_outflow"}},
        {"main_right", {"outflow", "main_right_outflow"}},
        {"branch", {"inflow", "branch_inflow"}}}}
};

Faces ReadFaces(const Json& value, const std::string& name)
{
    if (!value.is_array() || value.empty())
        throw std::invalid_argument(name + " must be a non-empty array of triangles");
    Faces faces;
    faces.reserve(value.size());
    for (std::size_t i = 0; i < value.size(); ++i) {
        const Json& face = value[i];
        if (!face.is_array() || face.size() != 3)
            throw std::invalid_argument(name + "[" + std::to_string(i) +
                "] must contain exactly three points");
        Face parsed{};
        for (std::size_t j = 0; j < 3; ++j) {
            const Json& point = face[j];
            if (!point.is_array() || point.size() != 3)
                throw std::invalid_argument(name + " point must contain three coordinates");
            for (std::size_t axis = 0; axis < 3; ++axis) {
                if (!point[axis].is_number())
                    throw std::invalid_argument(name + " coordinate must be numeric");
                parsed[j][axis] = point[axis].get<double>();
                if (!std::isfinite(parsed[j][axis]))
                    throw std::invalid_argument(name + " contains a non-finite coordinate");
            }
        }
        faces.push_back(parsed);
    }
    return faces;
}

void ValidateFaces(const Faces& faces, const std::string& name)
{
    if (faces.empty()) throw std::invalid_argument(name + " must contain at least one triangle");
    for (std::size_t i = 0; i < faces.size(); ++i) {
        const auto& a = faces[i][0];
        const auto& b = faces[i][1];
        const auto& c = faces[i][2];
        const Point ab{b[0]-a[0], b[1]-a[1], b[2]-a[2]};
        const Point ac{c[0]-a[0], c[1]-a[1], c[2]-a[2]};
        const Point n{
            ab[1]*ac[2]-ab[2]*ac[1],
            ab[2]*ac[0]-ab[0]*ac[2],
            ab[0]*ac[1]-ab[1]*ac[0]};
        const double area2 = n[0]*n[0] + n[1]*n[1] + n[2]*n[2];
        if (!std::isfinite(area2) || area2 <= 0.0)
            throw std::invalid_argument(name + " triangle " + std::to_string(i) + " is degenerate");
    }
}

StlMesh MakeMesh(const Faces& faces, const std::string& label)
{
    StlMesh mesh;
    mesh.header = "OneFLOW T-junction " + label;
    mesh.triangles.reserve(faces.size());
    for (const Face& face : faces) {
        const Point ab{face[1][0]-face[0][0], face[1][1]-face[0][1], face[1][2]-face[0][2]};
        const Point ac{face[2][0]-face[0][0], face[2][1]-face[0][1], face[2][2]-face[0][2]};
        Point normal{
            ab[1]*ac[2]-ab[2]*ac[1],
            ab[2]*ac[0]-ab[0]*ac[2],
            ab[0]*ac[1]-ab[1]*ac[0]};
        const double length = std::sqrt(normal[0]*normal[0] +
            normal[1]*normal[1] + normal[2]*normal[2]);
        for (double& component : normal) component /= length;
        StlTriangle triangle;
        triangle.normal = normal;
        triangle.vertices = face;
        mesh.triangles.push_back(triangle);
    }
    return mesh;
}

std::string HashFile(const std::filesystem::path& path)
{
    std::ifstream input(path, std::ios::binary);
    if (!input) throw std::runtime_error("Cannot read exported file for SHA-256: " + path.string());
    const std::string bytes{
        std::istreambuf_iterator<char>{input},
        std::istreambuf_iterator<char>{}
    };
    if (input.bad()) throw std::runtime_error("Failed reading exported file: " + path.string());
    return ComputeSha256(bytes);
}

Json WritePatch(
    const std::filesystem::path& path,
    const Faces& faces,
    const std::string& label,
    const std::string& parent = {})
{
    StlMeshWriter::WriteBinary(path.string(), MakeMesh(faces, label));
    Json record{
        {"file", path.filename().string()},
        {"sha256", HashFile(path)},
        {"triangle_count", faces.size()}
    };
    if (!parent.empty()) record["parent_region"] = parent;
    return record;
}
} // namespace

void ExportTjunctionSurfaceRequest(
    const std::string& requestFile,
    const std::string& resultFile)
{
    std::ifstream requestStream(requestFile);
    if (!requestStream) throw std::runtime_error("Cannot open T-junction export request: " + requestFile);
    Json request;
    requestStream >> request;
    if (!request.is_object()) throw std::invalid_argument("request document must contain a JSON object");
    if (request.value("schema", std::string{}) != RequestSchema)
        throw std::invalid_argument(std::string("request schema must be ") + RequestSchema);
    if (request.value("version", 0) != 1)
        throw std::invalid_argument("unsupported request contract version");
    if (!request.contains("output") || !request["output"].is_string() ||
        request["output"].get<std::string>().empty())
        throw std::invalid_argument("request output must be a non-empty path");
    if (!request.contains("operating_mode") || !request["operating_mode"].is_string() ||
        request["operating_mode"].get<std::string>().empty())
        throw std::invalid_argument("request operating_mode must be a non-empty string");

    const std::string mode = request["operating_mode"].get<std::string>();
    const auto modeIt = OperatingModes.find(mode);
    if (modeIt == OperatingModes.end())
        throw std::invalid_argument("Unsupported T-junction operating mode: " + mode);

    Faces wall = ReadFaces(request.value("wall_faces", Json{}), "wall_faces");
    if (!request.contains("port_faces") || !request["port_faces"].is_object())
        throw std::invalid_argument("port_faces must be an object");
    const Json& rawPorts = request["port_faces"];
    if (rawPorts.size() != PortNames.size())
        throw std::invalid_argument("port_faces keys must be exactly main_left, main_right, branch");
    std::map<std::string, Faces> ports;
    for (const char* name : PortNames) {
        if (!rawPorts.contains(name))
            throw std::invalid_argument("port_faces keys must be exactly main_left, main_right, branch");
        ports.emplace(name, ReadFaces(rawPorts[name], std::string("port_faces.") + name));
    }
    for (auto it = rawPorts.begin(); it != rawPorts.end(); ++it)
        if (std::find(PortNames.begin(), PortNames.end(), it.key()) == PortNames.end())
            throw std::invalid_argument("unexpected port identity: " + it.key());

    std::map<std::string, std::pair<std::string, Faces>> subregions;
    std::map<std::string, Faces> regions{
        {"wall", wall}, {"inflow", {}}, {"outflow", {}}};
    for (const auto& [port, mapping] : modeIt->second) {
        const Faces& faces = ports.at(port);
        auto& aggregate = regions.at(mapping.first);
        aggregate.insert(aggregate.end(), faces.begin(), faces.end());
        subregions.emplace(mapping.second, std::make_pair(mapping.first, faces));
    }

    const Json additional = request.value("additional_subregions", Json::object());
    if (!additional.is_object())
        throw std::invalid_argument("additional_subregions must be an object");
    for (auto it = additional.begin(); it != additional.end(); ++it) {
        const std::string name = it.key();
        if (name.empty() || name.rfind("wall_", 0) != 0 ||
            subregions.contains(name) || regions.contains(name))
            throw std::invalid_argument("Duplicate, empty, or non-wall additional subregion name: " + name);
        subregions.emplace(name, std::make_pair("wall", ReadFaces(it.value(), "additional_subregions." + name)));
    }
    ValidateFaces(wall, "wall");
    for (const auto& [name, faces] : ports) ValidateFaces(faces, name);
    for (const auto& [name, item] : subregions) ValidateFaces(item.second, name);

    std::filesystem::path output = std::filesystem::absolute(
        std::filesystem::path(request["output"].get<std::string>())).lexically_normal();
    std::string extension = output.extension().string();
    std::transform(extension.begin(), extension.end(), extension.begin(),
        [](unsigned char c) { return static_cast<char>(std::tolower(c)); });
    if (extension != ".stl")
        throw std::invalid_argument("T-junction output must use the .stl extension");
    std::filesystem::create_directories(output.parent_path());

    Faces closedFaces;
    for (const char* name : {"wall", "inflow", "outflow"}) {
        const auto& faces = regions.at(name);
        closedFaces.insert(closedFaces.end(), faces.begin(), faces.end());
    }
    const Json closedRecord = WritePatch(output, closedFaces, "closed-fluid-domain");

    Json regionRecords = Json::object();
    for (const char* name : {"wall", "inflow", "outflow"}) {
        const auto path = output.parent_path() / (output.stem().string() + "." + name + ".stl");
        regionRecords[name] = WritePatch(path, regions.at(name), name);
    }
    Json subregionRecords = Json::object();
    for (const auto& [name, item] : subregions) {
        const auto path = output.parent_path() / (output.stem().string() + "." + name + ".stl");
        subregionRecords[name] = WritePatch(path, item.second, name, item.first);
    }

    const auto manifestPath = output.parent_path() / "region_manifest.json";
    Json manifest{
        {"schema", ManifestSchema},
        {"version", 1},
        {"closed_surface_sha256", closedRecord["sha256"]},
        {"regions", regionRecords},
        {"subregions", subregionRecords}
    };
    {
        std::ofstream stream(manifestPath);
        if (!stream) throw std::runtime_error("Cannot write T-junction region manifest");
        stream << manifest.dump(2) << '\n';
        if (!stream) throw std::runtime_error("Failed writing T-junction region manifest");
    }

    Json portCounts = Json::object();
    for (const char* name : PortNames) {
        const auto mappingIt = std::find_if(
            modeIt->second.begin(), modeIt->second.end(),
            [name](const auto& item) { return item.first == name; });
        if (mappingIt == modeIt->second.end())
            throw std::logic_error("operating mode is missing port identity: " + std::string(name));
        portCounts[mappingIt->second.second] = ports.at(name).size();
    }
    Json regionCounts = Json::object();
    for (const char* name : {"wall", "inflow", "outflow"})
        regionCounts[name] = regions.at(name).size();
    Json result{
        {"schema", ResultSchema},
        {"version", 1},
        {"status", "success"},
        {"stl", output.string()},
        {"region_manifest", manifestPath.string()},
        {"closed_surface_sha256", closedRecord["sha256"]},
        {"regions", regionRecords},
        {"subregions", subregionRecords},
        {"surface", {
            {"triangle_count", closedFaces.size()},
            {"region_triangle_counts", regionCounts},
            {"port_subregion_triangle_counts", portCounts}
        }}
    };
    const std::filesystem::path resultPath(resultFile);
    if (!resultPath.parent_path().empty())
        std::filesystem::create_directories(resultPath.parent_path());
    std::ofstream resultStream(resultPath);
    if (!resultStream) throw std::runtime_error("Cannot write T-junction export result: " + resultFile);
    resultStream << result.dump(2) << '\n';
    if (!resultStream) throw std::runtime_error("Failed writing T-junction export result: " + resultFile);
}


void ExportTjunctionSurfaceMesh(
    const GmshMesh& mesh,
    const std::string& outputStl,
    const std::string& operatingMode,
    const std::string& resultFile)
{
    if (mesh.version != "4.1" && mesh.version != "2.2")
        throw std::invalid_argument("T-junction surface export requires an ASCII MSH 4.1 or 2.2 mesh");
    if (outputStl.empty() || resultFile.empty())
        throw std::invalid_argument("T-junction MSH export requires STL output and result paths");

    const std::array<std::string, 4> requiredGroups{
        "wall", "main_left", "main_right", "branch"};
    Json request{
        {"schema", RequestSchema},
        {"version", 1},
        {"output", std::filesystem::absolute(outputStl).lexically_normal().string()},
        {"operating_mode", operatingMode},
        {"wall_faces", Json::array()},
        {"port_faces", {
            {"main_left", Json::array()},
            {"main_right", Json::array()},
            {"branch", Json::array()}
        }},
        {"additional_subregions", Json::object()}
    };

    std::map<std::string, std::size_t> triangleCounts;
    for (const std::string& name : requiredGroups) triangleCounts[name] = 0;
    for (const GmshElement& element : mesh.elements) {
        if (element.entityDimension != 2) continue;
        if (element.type != 2 || element.nodeTags.size() != 3)
            throw std::runtime_error("T-junction surface export requires first-order TRI_3 elements");

        const auto physical = mesh.entityPhysicalTags.find({2, element.entityTag});
        if (physical == mesh.entityPhysicalTags.end() || physical->second.size() != 1)
            throw std::runtime_error("Every T-junction surface triangle must belong to exactly one named physical group");

        const auto name = mesh.physicalNames.find({2, physical->second.front()});
        if (name == mesh.physicalNames.end())
            throw std::runtime_error("T-junction surface triangle references an unnamed physical group");
        if (!triangleCounts.contains(name->second))
            throw std::runtime_error("Unexpected T-junction surface physical group: " + name->second);

        Json face = Json::array();
        for (long long nodeTag : element.nodeTags) {
            const auto node = mesh.nodeTagToIndex.find(nodeTag);
            if (node == mesh.nodeTagToIndex.end())
                throw std::runtime_error("T-junction surface triangle references an unknown node");
            const auto& point = mesh.nodes[node->second].coordinates;
            face.push_back(Json::array({point[0], point[1], point[2]}));
        }
        if (name->second == "wall")
            request["wall_faces"].push_back(std::move(face));
        else
            request["port_faces"][name->second].push_back(std::move(face));
        ++triangleCounts[name->second];
    }

    for (const auto& [name, count] : triangleCounts)
        if (count == 0)
            throw std::runtime_error("T-junction source MSH is missing triangles for physical group: " + name);

    const std::filesystem::path outputPath =
        std::filesystem::absolute(outputStl).lexically_normal();
    const auto stamp = std::chrono::steady_clock::now().time_since_epoch().count();
    const std::filesystem::path requestPath = outputPath.parent_path() /
        (outputPath.stem().string() + ".native-export-request-" +
         std::to_string(stamp) + ".json");
    struct RequestCleanup {
        std::filesystem::path path;
        ~RequestCleanup() { std::error_code error; std::filesystem::remove(path, error); }
    } cleanup{requestPath};

    std::filesystem::create_directories(requestPath.parent_path());
    {
        std::ofstream stream(requestPath);
        if (!stream) throw std::runtime_error("Cannot create temporary native T-junction export request");
        stream << request.dump(2) << '\n';
        if (!stream) throw std::runtime_error("Failed writing temporary native T-junction export request");
    }
    ExportTjunctionSurfaceRequest(requestPath.string(), resultFile);
}


} // namespace ONEFLOW
