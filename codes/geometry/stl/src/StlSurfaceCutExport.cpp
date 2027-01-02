#include "StlSurfaceCutExport.h"

#include "GeometryHash.h"
#include "StlMeshIO.h"

#include <nlohmann/json.hpp>

#include <algorithm>
#include <fstream>
#include <functional>
#include <iterator>
#include <set>
#include <stdexcept>
#include <string>
#include <utility>

namespace ONEFLOW {
namespace fs = std::filesystem;
using Json = nlohmann::json;

namespace {

std::string ReadBytes(const fs::path& path)
{
    std::ifstream input(path, std::ios::binary);
    if (!input) throw std::runtime_error("Cannot read STL export artifact: " + path.string());
    std::string bytes{std::istreambuf_iterator<char>{input},
                      std::istreambuf_iterator<char>{}};
    if (input.bad()) throw std::runtime_error("Failed reading STL export artifact: " + path.string());
    return bytes;
}

void ValidateFileName(const std::string& name, const std::string& label)
{
    if (name.empty() || name == "." || name == ".." ||
        fs::path(name).has_parent_path() || fs::path(name).filename().string() != name ||
        !std::all_of(name.begin(), name.end(), [](unsigned char c) {
            return (c >= 'a' && c <= 'z') || (c >= 'A' && c <= 'Z') ||
                   (c >= '0' && c <= '9') || c == '_' || c == '-' || c == '.';
        })) {
        throw std::invalid_argument(
            label + " must be a simple ASCII filename (letters, digits, _, -, .): " + name);
    }
}

std::string WriteMesh(const fs::path& path, const StlMesh& mesh)
{
    StlMeshWriter::WriteASCII(path.string(), mesh);
    return ComputeSha256(ReadBytes(path));
}

void WriteJson(const fs::path& path, const Json& document, const std::string& label)
{
    std::ofstream output(path, std::ios::trunc);
    if (!output) throw std::runtime_error("Cannot create " + label + ": " + path.string());
    output << document.dump(2) << '\n';
    if (!output) throw std::runtime_error("Failed writing " + label + ": " + path.string());
}

} // namespace

StlCutExportSummary ExportStlCutResult(
    const StlMesh& source,
    const StlCutRequest& request,
    const StlCutResult& result,
    const StlCutExportOptions& options)
{
    request.Validate();
    if (!request.generateCaps)
        throw std::invalid_argument(
            "STL cut export requires generate_caps=true for a closed region partition");
    const auto regionAssignments = GetStlCutRegionAssignments(request);
    if (regionAssignments.size() != request.planes.size())
        throw std::invalid_argument(
            "STL cut export requires one physical-region assignment for every cut plane");
    if (options.outputDirectory.empty())
        throw std::invalid_argument("STL cut export requires an output directory");
    if (!options.reportMetadata.is_object())
        throw std::invalid_argument("STL cut export report metadata must be a JSON object");

    ValidateFileName(options.wallFileName, "wall STL filename");
    ValidateFileName(options.closedSurfaceFileName, "closed-surface STL filename");

    fs::create_directories(options.outputDirectory);
    const fs::path wallPath = options.outputDirectory / options.wallFileName;
    const fs::path closedPath = options.outputDirectory / options.closedSurfaceFileName;
    const std::string wallHash = WriteMesh(wallPath, result.wall);
    const std::string closedHash = WriteMesh(closedPath, result.closedSurface);

    Json manifest{
        {"schema", "oneflow.stl-surface-regions"},
        {"version", 1},
        {"closed_surface_file", options.closedSurfaceFileName},
        {"closed_surface_sha256", closedHash},
        {"regions", Json::object()},
        {"subregions", Json::object()},
        {"cutting_planes", Json::object()}};
    manifest["regions"]["wall"] = {
        {"file", options.wallFileName}, {"sha256", wallHash},
        {"triangle_count", result.wall.triangles.size()}};

    std::map<std::string, StlMesh> aggregateRegions;
    std::map<std::string, StlRegionAssignment> assignmentByPlane;
    std::set<std::string> usedFiles{options.wallFileName, options.closedSurfaceFileName};
    for (const auto& assignment : regionAssignments) {
        if (assignment.parentRegion == "wall")
            throw std::invalid_argument(
                "Cut-cap parent regions must not collide with the reserved wall region");
        if (!assignmentByPlane.emplace(assignment.planeName, assignment).second)
            throw std::invalid_argument("Duplicate region assignment for plane: " + assignment.planeName);
        auto& aggregate = aggregateRegions[assignment.parentRegion];
        aggregate.header = assignment.parentRegion;
        const auto plane = result.planeResults.find(assignment.planeName);
        if (plane == result.planeResults.end())
            throw std::invalid_argument("Cut result is missing plane: " + assignment.planeName);
        aggregate.triangles.insert(
            aggregate.triangles.end(),
            plane->second.cap.triangles.begin(), plane->second.cap.triangles.end());
    }

    std::map<std::string, std::string> subregionFiles;
    for (const auto& plane : request.planes) {
        const auto planeResult = result.planeResults.find(plane.name);
        if (planeResult == result.planeResults.end())
            throw std::invalid_argument("Cut result is missing plane: " + plane.name);
        const auto assignment = assignmentByPlane.find(plane.name);
        std::string fileName;
        if (assignment != assignmentByPlane.end()) {
            const auto configured = options.subregionFileNames.find(assignment->second.subregionName);
            fileName = configured == options.subregionFileNames.end()
                ? assignment->second.subregionName + ".stl" : configured->second;
        } else {
            fileName = "plane_" + plane.name + ".stl";
        }
        ValidateFileName(fileName, "cut-plane STL filename");
        if (!usedFiles.insert(fileName).second)
            throw std::invalid_argument("STL cut export filename collision: " + fileName);
        const std::string capHash = WriteMesh(
            options.outputDirectory / fileName, planeResult->second.cap);
        manifest["cutting_planes"][plane.name] = {
            {"point", plane.point}, {"normal", plane.normal},
            {"keep_positive", plane.keepPositive},
            {"boundary_loop_vertex_count", planeResult->second.boundaryLoop.size()},
            {"boundary_vertex_ids", planeResult->second.boundaryVertexIds},
            {"boundary_edge_ids", planeResult->second.boundaryEdgeIds},
            {"cap_file", fileName}, {"cap_sha256", capHash},
            {"cap_triangle_count", planeResult->second.cap.triangles.size()},
            {"cap_reused_from_source", planeResult->second.capReusedFromSource}};
        if (assignment != assignmentByPlane.end()) {
            const auto& item = assignment->second;
            manifest["subregions"][item.subregionName] = {
                {"file", fileName}, {"sha256", capHash},
                {"triangle_count", planeResult->second.cap.triangles.size()},
                {"parent_region", item.parentRegion}, {"plane_name", plane.name}};
            subregionFiles[item.subregionName] = fileName;
        } else {
            subregionFiles["plane_" + plane.name] = fileName;
        }
    }

    for (const auto& [regionName, mesh] : aggregateRegions) {
        const auto configured = options.regionFileNames.find(regionName);
        const std::string fileName = configured == options.regionFileNames.end()
            ? "region_" + regionName + ".stl" : configured->second;
        ValidateFileName(fileName, "aggregate region STL filename");
        if (!usedFiles.insert(fileName).second)
            throw std::invalid_argument("STL cut export filename collision: " + fileName);
        const std::string hash = WriteMesh(options.outputDirectory / fileName, mesh);
        manifest["regions"][regionName] = {
            {"file", fileName}, {"sha256", hash},
            {"triangle_count", mesh.triangles.size()}};
    }

    for (const auto& [regionName, mesh] : aggregateRegions)
        if (mesh.triangles.empty())
            throw std::invalid_argument(
                "STL cut export produced an empty parent region: " + regionName);

    manifest["source_stl"] = options.inputStl.empty()
        ? Json(nullptr) : Json(options.inputStl.string());
    manifest["request_json"] = options.requestJson.empty()
        ? Json(nullptr) : Json(options.requestJson.string());
    manifest["tolerance"] = request.tolerance;
    manifest["generate_caps"] = request.generateCaps;

    StlCutExportSummary summary;
    summary.closedSurfaceFile = closedPath;
    if (!aggregateRegions.empty()) {
        summary.regionManifestFile = options.outputDirectory / "region_manifest.json";
        WriteJson(summary.regionManifestFile, manifest, "STL surface-region manifest");
    } else {
        std::error_code ignored;
        fs::remove(options.outputDirectory / "region_manifest.json", ignored);
    }
    summary.cutReportFile = options.outputDirectory / "cut_report.json";

    Json report = options.reportMetadata;
    Json artifacts = Json::object();
    if (report.contains("artifacts")) {
        if (!report["artifacts"].is_object())
            throw std::invalid_argument("STL cut report metadata artifacts must be an object");
        artifacts = report["artifacts"];
    }

    // Canonical fields are always authored from the typed request and actual
    // cutter result. Case metadata can add information, but cannot spoof them.
    report["schema"] = "oneflow.stl-surface-cut-report";
    report["version"] = 1;
    report["operation"] = options.operation;
    report["input_stl"] = options.inputStl.empty()
        ? Json(nullptr) : Json(options.inputStl.string());
    // Bind provenance to the exact source bytes consumed by the cutter.
    report["input_stl_sha256"] = options.inputStl.empty()
        ? Json(nullptr) : Json(ComputeSha256(ReadBytes(options.inputStl)));
    report["request_json"] = options.requestJson.empty()
        ? Json(nullptr) : Json(options.requestJson.string());
    // The report and region manifest describe the same canonical plane set.
    // Keep the validator-facing plane definitions in the report as well.
    report["cutting_planes"] = manifest["cutting_planes"];
    report["plane_count"] = request.planes.size();
    report["source_triangle_count"] = source.triangles.size();
    report["wall_triangle_count"] = result.wall.triangles.size();
    report["closed_surface_triangle_count"] = result.closedSurface.triangles.size();
    report["generate_caps"] = request.generateCaps;
    report["regenerate_coincident_caps"] = request.regenerateCoincidentCaps;
    report["source_vertex_policy"] = request.sourceVertexPolicy;
    report["tolerance"] = request.tolerance;
    // Keep the shared cut-report contract identical for Python and C++ COREs.
    // The manifest is canonical for cap files/counts; this summary exposes
    // the actual generated-versus-reused decision to route validators.
    report["caps"] = Json::object();
    for (const auto& [planeName, planeResult] : result.planeResults) {
        const auto assignment = assignmentByPlane.find(planeName);
        const std::string capName = assignment == assignmentByPlane.end()
            ? planeName : assignment->second.subregionName;
        const bool hasTriangles = !planeResult.cap.triangles.empty();
        report["caps"][capName] = {
            {"reused_from_source", planeResult.capReusedFromSource},
            {"generated", !planeResult.capReusedFromSource && hasTriangles},
            {"omitted", !hasTriangles},
            {"region", assignment == assignmentByPlane.end()
                ? Json(nullptr) : Json(assignment->second.parentRegion)}};
    }
    report["region_manifest"] = summary.regionManifestFile.empty()
        ? Json(nullptr) : Json(summary.regionManifestFile.filename().string());
    report["boundary_mapping_present"] = !regionAssignments.empty();
    report["closed_surface"] = summary.closedSurfaceFile.filename().string();
    artifacts["wall"] = options.wallFileName;
    artifacts["closed_surface"] = options.closedSurfaceFileName;
    if (!summary.regionManifestFile.empty())
        artifacts["region_manifest"] = summary.regionManifestFile.filename().string();
    for (const auto& [name, file] : subregionFiles)
        artifacts[name] = file;
    for (const auto& [name, record] : manifest["regions"].items())
        if (name != "wall") artifacts[name] = record["file"];
    report["artifacts"] = std::move(artifacts);

    const bool closedTwoManifold = result.topology.IsClosedTwoManifold();
    const bool closedGenusZeroShell = result.topology.IsClosedGenusZeroShell();
    report["closed_surface_is_closed"] =
        closedTwoManifold && closedGenusZeroShell;
    report["closed_surface_signed_volume"] = result.topology.signedVolume;
    report["counts"] = {
        {"source_triangle_count", source.triangles.size()},
        {"side_triangle_count", result.wall.triangles.size()},
        {"wall_triangle_count", result.wall.triangles.size()},
        {"closed_surface_triangle_count", result.closedSurface.triangles.size()},
        {"removed_degenerate_triangle_count", result.removedDegenerateTriangleCount},
        {"welded_vertex_count", result.weldedVertexCount},
        {"cut_plane_cap_triangle_counts", Json::object()}};
    for (const auto& [planeName, planeResult] : result.planeResults)
        report["counts"]["cut_plane_cap_triangle_counts"][planeName] =
            planeResult.cap.triangles.size();
    report["source_edge_count"] = result.sourceEdgeCount;
    report["source_edge_records"] = Json::array();
    for (const auto& edge : result.sourceEdgeRecords)
        report["source_edge_records"].push_back({
            {"edge_id", edge.edgeId},
            {"vertex_ids", {edge.vertexIds[0], edge.vertexIds[1]}}});
    report["boundary_vertex_ids"] = Json::object();
    report["boundary_edge_ids"] = Json::object();
    report["boundary_vertex_provenance"] = Json::object();
    for (const auto& [planeName, planeResult] : result.planeResults)
    {
        report["boundary_vertex_ids"][planeName] = planeResult.boundaryVertexIds;
        report["boundary_edge_ids"][planeName] = planeResult.boundaryEdgeIds;
        Json vertices = Json::array();
        std::function<Json(const StlCutBoundaryVertex&)> serializeVertex;
        std::function<Json(const StlCutVertexOrigin&)> serializeOrigin;
        serializeOrigin = [&](const StlCutVertexOrigin& origin) -> Json
        {
            Json item = {{"kind", origin.kind}};
            if (origin.sourceOccurrence)
                item["source_occurrence"] = {
                    origin.sourceOccurrence->first, origin.sourceOccurrence->second};
            if (origin.sourceEdgeId) item["source_edge_id"] = *origin.sourceEdgeId;
            if (origin.intersectedEdgeId)
                item["intersected_edge_id"] = *origin.intersectedEdgeId;
            if (origin.planeName) item["plane_name"] = *origin.planeName;
            if (!origin.parents.empty())
            {
                item["parents"] = Json::array();
                for (const auto& parent : origin.parents)
                    item["parents"].push_back(serializeVertex(parent));
            }
            return item;
        };
        serializeVertex = [&](const StlCutBoundaryVertex& vertex) -> Json
        {
            Json origins = Json::array();
            for (const auto& origin : vertex.origins)
                origins.push_back(serializeOrigin(origin));
            return Json{
                {"vertex_id", vertex.vertexId},
                {"point", vertex.point},
                {"origins", std::move(origins)}};
        };
        for (const auto& vertex : planeResult.boundaryVertexProvenance)
            vertices.push_back(serializeVertex(vertex));
        report["boundary_vertex_provenance"][planeName] = std::move(vertices);
    }
    report["topology"] = {
        {"is_closed_two_manifold", closedTwoManifold},
        {"is_closed_genus_zero_shell", closedGenusZeroShell},
        {"has_consistent_outward_orientation", result.topology.HasConsistentOutwardOrientation()},
        {"euler_characteristic", result.topology.eulerCharacteristic},
        {"connected_component_count", result.topology.connectedComponentCount},
        {"boundary_edge_count", result.topology.boundaryEdgeCount},
        {"non_manifold_edge_count", result.topology.nonManifoldEdgeCount},
        {"signed_volume", result.topology.signedVolume}};
    WriteJson(summary.cutReportFile, report, "STL surface-cut report");
    return summary;
}

} // namespace ONEFLOW
