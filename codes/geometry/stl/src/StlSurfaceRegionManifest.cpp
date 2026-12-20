#include "StlSurfaceRegionManifest.h"

#include "GeometryHash.h"
#include "StlMeshIO.h"

#include <nlohmann/json.hpp>

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <fstream>
#include <iterator>
#include <limits>
#include <map>
#include <stdexcept>
#include <string>
#include <utility>

namespace ONEFLOW {
namespace fs = std::filesystem;
namespace {
using Json = nlohmann::json;
using QuantizedPoint = std::array<std::int64_t, 3>;
using TriangleKey = std::array<std::int64_t, 9>;
using TriangleCounts = std::map<TriangleKey, std::size_t>;

std::string ReadBytes(const fs::path& path)
{
    std::ifstream input(path, std::ios::binary);
    if (!input) throw std::runtime_error("Cannot open STL artifact: " + path.string());
    std::string bytes{std::istreambuf_iterator<char>{input},
                      std::istreambuf_iterator<char>{}};
    if (input.bad()) throw std::runtime_error("Failed reading STL artifact: " + path.string());
    return bytes;
}

fs::path ResolveArtifactPath(
    const fs::path& manifestFile, const Json& record, const std::string& label)
{
    if (!record.is_object() || !record.contains("file") ||
        !record["file"].is_string() || record["file"].get<std::string>().empty())
        throw std::invalid_argument(label + " record requires a non-empty file name");
    const fs::path relative(record["file"].get<std::string>());
    if (relative.is_absolute() || relative.has_parent_path() ||
        relative.filename() != relative)
        throw std::invalid_argument(label + " file must be a simple manifest-relative filename");
    return (manifestFile.parent_path() / relative).lexically_normal();
}

QuantizedPoint QuantizePoint(const std::array<double, 3>& point, double tolerance)
{
    QuantizedPoint result{};
    for (std::size_t axis = 0; axis < 3; ++axis) {
        if (!std::isfinite(point[axis]))
            throw std::invalid_argument("STL region artifact contains a non-finite coordinate");
        const long double scaled = static_cast<long double>(point[axis]) /
            static_cast<long double>(tolerance);
        if (scaled < static_cast<long double>(std::numeric_limits<std::int64_t>::min()) ||
            scaled > static_cast<long double>(std::numeric_limits<std::int64_t>::max()))
            throw std::invalid_argument("STL coordinate exceeds the region-manifest quantization range");
        result[axis] = static_cast<std::int64_t>(std::llround(scaled));
    }
    return result;
}

TriangleKey MakeTriangleKey(const StlTriangle& triangle, double tolerance)
{
    std::array<QuantizedPoint, 3> points{};
    for (std::size_t vertex = 0; vertex < 3; ++vertex)
        points[vertex] = QuantizePoint(triangle.vertices[vertex], tolerance);
    std::sort(points.begin(), points.end());
    TriangleKey key{};
    for (std::size_t vertex = 0; vertex < 3; ++vertex)
        for (std::size_t axis = 0; axis < 3; ++axis)
            key[vertex * 3 + axis] = points[vertex][axis];
    return key;
}

TriangleCounts ReadTriangleCounts(const fs::path& path, double tolerance)
{
    const StlMesh mesh = StlMeshReader::Read(path.string());
    if (mesh.triangles.empty())
        throw std::runtime_error("STL region artifact contains no triangles: " + path.string());
    TriangleCounts counts;
    for (const StlTriangle& triangle : mesh.triangles)
        ++counts[MakeTriangleKey(triangle, tolerance)];
    return counts;
}

StlRegionArtifact ReadArtifact(
    const fs::path& manifestFile, const Json& record,
    const std::string& label, double tolerance)
{
    StlRegionArtifact artifact;
    artifact.file = ResolveArtifactPath(manifestFile, record, label);
    if (!fs::is_regular_file(artifact.file))
        throw std::runtime_error(label + " STL artifact does not exist: " + artifact.file.string());
    if (!record.contains("sha256") || !record["sha256"].is_string())
        throw std::invalid_argument(label + " record requires a SHA-256 digest");
    artifact.sha256 = record["sha256"].get<std::string>();
    if (ComputeSha256(ReadBytes(artifact.file)) != artifact.sha256)
        throw std::runtime_error(label + " STL checksum does not match its manifest");
    if (!record.contains("triangle_count") || !record["triangle_count"].is_number_unsigned())
        throw std::invalid_argument(label + " record requires an unsigned triangle_count");
    artifact.triangleCount = record["triangle_count"].get<std::size_t>();
    const TriangleCounts triangles = ReadTriangleCounts(artifact.file, tolerance);
    std::size_t actualCount = 0;
    for (const auto& entry : triangles) actualCount += entry.second;
    if (actualCount != artifact.triangleCount)
        throw std::runtime_error(label + " STL triangle count does not match its manifest");
    return artifact;
}

void RequireSamePartition(
    const TriangleCounts& expected, const TriangleCounts& actual,
    const std::string& description)
{
    if (expected != actual)
        throw std::runtime_error(description + " do not form an exact triangle partition");
}
} // namespace

StlSurfaceRegionManifest ReadAndValidateStlSurfaceRegionManifest(
    const fs::path& manifestFile,
    const fs::path& closedSurfaceFile,
    double coordinateTolerance)
{
    if (!std::isfinite(coordinateTolerance) || coordinateTolerance <= 0.0)
        throw std::invalid_argument("Region-manifest coordinate tolerance must be positive and finite");

    const fs::path manifest = fs::absolute(manifestFile).lexically_normal();
    const fs::path closed = fs::absolute(closedSurfaceFile).lexically_normal();
    if (!fs::is_regular_file(manifest))
        throw std::runtime_error("STL region manifest does not exist: " + manifest.string());
    if (!fs::is_regular_file(closed))
        throw std::runtime_error("Closed STL surface does not exist: " + closed.string());

    Json document;
    try {
        std::ifstream input(manifest);
        if (!input) throw std::runtime_error("Cannot open STL region manifest");
        input >> document;
    } catch (const std::exception& error) {
        throw std::runtime_error("Cannot parse STL region manifest " +
            manifest.string() + ": " + error.what());
    }
    if (!document.is_object() ||
        document.value("schema", std::string{}) != "oneflow.stl-surface-regions" ||
        document.value("version", 0) != 1)
        throw std::invalid_argument("Unsupported STL surface-region manifest schema or version");

    StlSurfaceRegionManifest result;
    if (!document.contains("closed_surface_sha256") ||
        !document["closed_surface_sha256"].is_string())
        throw std::invalid_argument("Region manifest requires closed_surface_sha256");
    result.closedSurfaceSha256 = document["closed_surface_sha256"].get<std::string>();
    if (ComputeSha256(ReadBytes(closed)) != result.closedSurfaceSha256)
        throw std::runtime_error("Closed STL checksum does not match its region manifest");

    const Json& regionRecords = document.at("regions");
    if (!regionRecords.is_object() || regionRecords.size() < 2 ||
        !regionRecords.contains("wall"))
        throw std::invalid_argument(
            "Region manifest must define wall and at least one assigned parent region");

    const TriangleCounts closedTriangles = ReadTriangleCounts(closed, coordinateTolerance);
    TriangleCounts combinedRegions;
    std::map<std::string, TriangleCounts> regionTriangles;
    for (auto item = regionRecords.begin(); item != regionRecords.end(); ++item) {
        if (item.key().empty())
            throw std::invalid_argument("Region manifest contains an empty region name");
        StlRegionArtifact artifact = ReadArtifact(
            manifest, item.value(), item.key(), coordinateTolerance);
        TriangleCounts triangles = ReadTriangleCounts(artifact.file, coordinateTolerance);
        for (const auto& entry : triangles) combinedRegions[entry.first] += entry.second;
        regionTriangles.emplace(item.key(), std::move(triangles));
        result.regions.emplace(item.key(), std::move(artifact));
    }
    RequireSamePartition(
        closedTriangles, combinedRegions, "Region STL artifacts");

    if (document.contains("subregions")) {
        const Json& subregionRecords = document.at("subregions");
        if (!subregionRecords.is_object())
            throw std::invalid_argument("Region manifest subregions must be an object");
        std::map<std::string, TriangleCounts> combinedSubregions;
        for (auto it = subregionRecords.begin(); it != subregionRecords.end(); ++it) {
            if (it.key().empty())
                throw std::invalid_argument("Region manifest contains an empty subregion name");
            StlRegionArtifact artifact = ReadArtifact(
                manifest, it.value(), "Subregion " + it.key(), coordinateTolerance);
            if (!it.value().contains("parent_region") ||
                !it.value()["parent_region"].is_string())
                throw std::invalid_argument("Subregion " + it.key() + " requires parent_region");
            artifact.parentRegion = it.value()["parent_region"].get<std::string>();
            if (!regionTriangles.contains(artifact.parentRegion))
                throw std::invalid_argument("Subregion " + it.key() +
                    " references unknown parent region " + artifact.parentRegion);
            TriangleCounts triangles = ReadTriangleCounts(artifact.file, coordinateTolerance);
            for (const auto& entry : triangles)
                combinedSubregions[artifact.parentRegion][entry.first] += entry.second;
            result.subregions.emplace(it.key(), std::move(artifact));
        }
        for (const auto& entry : combinedSubregions)
            RequireSamePartition(regionTriangles.at(entry.first), entry.second,
                "Subregions of " + entry.first);
    }
    return result;
}

} // namespace ONEFLOW
