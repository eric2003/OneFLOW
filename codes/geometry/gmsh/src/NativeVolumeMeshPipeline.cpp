#include "NativeVolumeMeshPipeline.h"

#include "GmshMeshReader.h"
#include "ProcessRunner.h"

#include <nlohmann/json.hpp>

#include <chrono>
#include <algorithm>
#include <array>
#include <cmath>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <iterator>
#include <map>
#include <set>
#include <sstream>
#include <stdexcept>
#include <string>
#include <system_error>
#include <vector>

namespace ONEFLOW {
namespace fs = std::filesystem;
using Json = nlohmann::json;

namespace {

std::string ReadTextFile(const fs::path& path)
{
    std::ifstream stream(path, std::ios::binary);
    if (!stream) throw std::runtime_error("Cannot open Gmsh MSH file: " + path.string());
    std::string content{std::istreambuf_iterator<char>{stream},
                        std::istreambuf_iterator<char>{}};
    if (stream.bad()) throw std::runtime_error("Failed reading Gmsh MSH file: " + path.string());
    return content;
}

void WriteJson(const fs::path& path, const Json& document)
{
    if (!path.parent_path().empty()) fs::create_directories(path.parent_path());
    std::ofstream stream(path, std::ios::trunc);
    if (!stream) throw std::runtime_error("Cannot create native volume-mesh report: " + path.string());
    stream << document.dump(2) << '\n';
    if (!stream) throw std::runtime_error("Failed writing native volume-mesh report: " + path.string());
}

class EventWriter
{
public:
    explicit EventWriter(const fs::path& path) : path_(path)
    {
        if (path_.empty()) return;
        if (!path_.parent_path().empty()) fs::create_directories(path_.parent_path());
        stream_.open(path_, std::ios::trunc);
        if (!stream_) throw std::runtime_error("Cannot create native volume-mesh event log: " + path_.string());
    }

    void Emit(const std::string& name, const std::string& status,
              const std::string& message = {})
    {
        if (!stream_.is_open()) return;
        const auto now = std::chrono::system_clock::now();
        const auto milliseconds = std::chrono::duration_cast<std::chrono::milliseconds>(
            now.time_since_epoch()).count();
        Json event{
            {"schema", "oneflow.execution-stage-event"},
            {"version", 1},
            {"stage", name},
            {"status", status},
            {"timestamp_unix_ms", milliseconds},
            {"message", message}
        };
        stream_ << event.dump() << '\n';
        stream_.flush();
        if (!stream_) throw std::runtime_error("Failed writing native execution event: " + name);
    }

private:
    fs::path path_;
    std::ofstream stream_;
};

using GroupKey = std::pair<int, std::string>;

std::map<GroupKey, std::size_t> CountPhysicalGroupElements(const GmshMesh& mesh)
{
    std::map<GroupKey, std::size_t> counts;
    for (const GmshElement& element : mesh.elements) {
        const auto entity = mesh.entityPhysicalTags.find(
            {element.entityDimension, element.entityTag});
        if (entity == mesh.entityPhysicalTags.end()) continue;
        for (long long physicalTag : entity->second) {
            const auto name = mesh.physicalNames.find(
                {element.entityDimension, physicalTag});
            if (name != mesh.physicalNames.end())
                ++counts[{element.entityDimension, name->second}];
        }
    }
    return counts;
}

std::map<GroupKey, std::size_t> ValidatePhysicalGroups(
    const GmshMesh& mesh, const std::vector<std::string>& required, bool exact)
{
    if (mesh.physicalNames.empty())
        throw std::runtime_error("Gmsh MSH contains no named physical groups");
    const auto counts = CountPhysicalGroupElements(mesh);
    std::set<GroupKey> expected;
    for (const std::string& item : required) {
        const std::size_t separator = item.rfind(':');
        if (separator == std::string::npos || separator == 0 || separator + 1 == item.size())
            throw std::invalid_argument("Physical group requirement must use name:dimension: " + item);
        const std::string name = item.substr(0, separator);
        const int dimension = std::stoi(item.substr(separator + 1));
        if (dimension < 0 || dimension > 3)
            throw std::invalid_argument("Physical group dimension must be between 0 and 3: " + item);
        const GroupKey key{dimension, name};
        if (!expected.insert(key).second)
            throw std::invalid_argument("Duplicate required physical group: " + item);
        const auto found = counts.find(key);
        if (found == counts.end() || found->second == 0)
            throw std::runtime_error("Required Gmsh physical group is missing or empty: " + item);
    }
    if (exact) {
        std::set<GroupKey> actual;
        for (const auto& entry : mesh.physicalNames)
            actual.insert({entry.first.first, entry.second});
        if (actual != expected)
            throw std::runtime_error("Gmsh physical groups do not exactly match the required dimension/name set");
    }
    return counts;
}

struct TjunctionContainmentResult {
    std::size_t tetrahedronCount{0};
    std::size_t sampleCount{0};
    double tolerance{0.0};
    std::string toleranceSource;
};

TjunctionContainmentResult ValidateTjunctionContainment(
    const GmshMesh& mesh, const NativeVolumeMeshOptions& options)
{
    const std::array<double, 5> values{{
        options.mainDiameter, options.branchDiameter, options.mainInletLength,
        options.mainOutletLength, options.branchInletLength}};
    for (double value : values)
        if (!std::isfinite(value) || value <= 0.0)
            throw std::invalid_argument("T-junction geometry contract values must be positive and finite");
    if (!std::isfinite(options.containmentTolerance) || options.containmentTolerance < 0.0)
        throw std::invalid_argument("T-junction containment tolerance must be finite and non-negative");
    if (!std::isfinite(options.inputPrecisionTolerance) || options.inputPrecisionTolerance < 0.0)
        throw std::invalid_argument("STL input precision tolerance must be finite and non-negative");

    const double coordinateScale = *std::max_element(values.begin(), values.end());
    double tolerance = 0.0;
    std::string toleranceSource;
    if (options.containmentTolerance > 0.0) {
        tolerance = options.containmentTolerance;
        toleranceSource = "explicit";
    } else if (options.inputPrecisionTolerance > 0.0) {
        tolerance = options.inputPrecisionTolerance;
        toleranceSource = "stl_input_precision_estimate";
    } else {
        tolerance = std::ldexp(coordinateScale, -24);
        toleranceSource = "legacy_geometry_scale_fallback";
    }
    if (!std::isfinite(tolerance) || tolerance <= 0.0)
        throw std::invalid_argument("Derived T-junction containment tolerance must be positive and finite");

    const double mainRadius = options.mainDiameter * 0.5;
    const double branchRadius = options.branchDiameter * 0.5;
    const std::array<const char*, 11> labels{{
        "vertex_0", "vertex_1", "vertex_2", "vertex_3",
        "edge_01", "edge_02", "edge_03", "edge_12", "edge_13", "edge_23",
        "centroid"}};
    constexpr std::array<std::array<int, 2>, 6> edges{{
        {{0,1}}, {{0,2}}, {{0,3}}, {{1,2}}, {{1,3}}, {{2,3}}}};
    TjunctionContainmentResult result;
    result.tolerance = tolerance;
    result.toleranceSource = toleranceSource;
    for (const GmshElement& element : mesh.elements) {
        if (element.entityDimension != 3) continue;
        if (element.type != 4 || element.nodeTags.size() != 4)
            throw std::runtime_error("OECD/NEA containment validation requires TETRA_4 volume elements");
        std::array<std::array<double, 3>, 4> points{};
        for (std::size_t i = 0; i < 4; ++i) {
            const auto node = mesh.nodeTagToIndex.find(element.nodeTags[i]);
            if (node == mesh.nodeTagToIndex.end())
                throw std::runtime_error("TETRA_4 references a node missing from the native mesh index");
            points[i] = mesh.nodes[node->second].coordinates;
        }
        std::array<std::array<double, 3>, 11> samples{};
        for (std::size_t i = 0; i < 4; ++i) samples[i] = points[i];
        for (std::size_t i = 0; i < edges.size(); ++i)
            for (std::size_t axis = 0; axis < 3; ++axis)
                samples[4 + i][axis] =
                    (points[edges[i][0]][axis] + points[edges[i][1]][axis]) * 0.5;
        for (std::size_t axis = 0; axis < 3; ++axis)
            samples[10][axis] =
                (points[0][axis] + points[1][axis] + points[2][axis] + points[3][axis]) * 0.25;

        for (std::size_t i = 0; i < samples.size(); ++i) {
            const auto& point = samples[i];
            const double mainAxial = std::max({
                -options.mainInletLength - tolerance - point[0], 0.0,
                point[0] - (options.mainOutletLength + tolerance)});
            const double mainRadial = std::max(
                0.0, std::hypot(point[1], point[2]) - (mainRadius + tolerance));
            const double branchAxial = std::max({
                -tolerance - point[2], 0.0, point[2] - (options.branchInletLength + tolerance)});
            const double branchRadial = std::max(
                0.0, std::hypot(point[0], point[1]) - (branchRadius + tolerance));
            const bool inMain = mainAxial == 0.0 && mainRadial == 0.0;
            const bool inBranch = branchAxial == 0.0 && branchRadial == 0.0;
            if (!inMain && !inBranch) {
                std::ostringstream message;
                message << std::setprecision(12)
                        << "Tetrahedron " << element.tag << " sample " << labels[i]
                        << " at (" << point[0] << ", " << point[1] << ", " << point[2]
                        << ") is outside the OECD/NEA Boolean-union fluid domain; "
                        << "main_axial_excess=" << mainAxial
                        << ", main_radial_excess=" << mainRadial
                        << ", branch_axial_excess=" << branchAxial
                        << ", branch_radial_excess=" << branchRadial
                        << ", tolerance=" << tolerance
                        << ", tolerance_source=" << toleranceSource
                        << ", input_precision_source=" << options.inputPrecisionSource;
                throw std::runtime_error(message.str());
            }
            ++result.sampleCount;
        }
        ++result.tetrahedronCount;
    }
    if (result.tetrahedronCount == 0)
        throw std::runtime_error("OECD/NEA containment validation found no TETRA_4 elements");
    return result;
}

} // namespace

NativeVolumeMeshResult GenerateAndValidateNativeVolumeMesh(
    const NativeVolumeMeshOptions& options)
{
    if (options.geometryFile.empty() || options.meshFile.empty())
        throw std::invalid_argument("Native volume mesh requires --geo and --msh paths");
    if (options.gmshExecutable.empty())
        throw std::invalid_argument("Gmsh executable must not be empty");
    if (options.mshVersion != "4.1" && options.mshVersion != "2.2")
        throw std::invalid_argument("Native volume mesh supports MSH 4.1 or 2.2");

    const fs::path geometry = fs::absolute(options.geometryFile).lexically_normal();
    const fs::path mesh = fs::absolute(options.meshFile).lexically_normal();
    const fs::path report = options.reportFile.empty()
        ? fs::path(mesh.string() + ".report.json")
        : fs::absolute(options.reportFile).lexically_normal();
    const fs::path events = options.eventsFile.empty()
        ? fs::path(mesh.string() + ".events.jsonl")
        : fs::absolute(options.eventsFile).lexically_normal();
    if (!fs::is_regular_file(geometry))
        throw std::runtime_error("Gmsh geometry input does not exist: " + geometry.string());
    if (geometry == mesh || geometry == report || geometry == events || mesh == report ||
        mesh == events || report == events)
        throw std::invalid_argument("Geometry, MSH, report and event paths must be distinct");
    if (!mesh.parent_path().empty()) fs::create_directories(mesh.parent_path());

    EventWriter eventWriter(events);
    NativeVolumeMeshResult result;
    result.meshFile = mesh.string();
    result.reportFile = report.string();
    result.eventsFile = events.string();

    Json document{
        {"schema", "oneflow.native-volume-mesh-report"},
        {"version", 1},
        {"status", "running"},
        {"geometry_file", geometry.string()},
        {"mesh_file", mesh.string()},
        {"format", "MSH " + options.mshVersion + " ASCII"},
        {"validated", false}
    };

    try {
        eventWriter.Emit("volume_mesh_started", "RUNNING", "Native C++ volume-mesh pipeline started.");
        eventWriter.Emit("geometry_prepared", "PASS", geometry.string());

        const std::vector<std::string> arguments{
            "-3", "-format", options.mshVersion == "4.1" ? "msh4" : "msh2",
            "-setnumber", "Mesh.MshFileVersion", options.mshVersion,
            "-setnumber", "Mesh.Binary", "0",
            "-o", mesh.string(), geometry.string()
        };
        eventWriter.Emit("gmsh_started", "RUNNING", options.gmshExecutable);
        const ProcessResult process = RunProcess(
            options.gmshExecutable, arguments,
            options.workingDirectory.empty()
                ? geometry.parent_path().string()
                : options.workingDirectory);
        document["gmsh"] = {
            {"started", process.started},
            {"exit_code", process.exitCode},
            {"output", process.output},
            {"error", process.errorMessage}
        };
        if (!process.started || process.exitCode != 0)
            throw std::runtime_error("Gmsh volume-mesh generation failed: " +
                (process.errorMessage.empty() ? process.output : process.errorMessage));
        eventWriter.Emit("gmsh_completed", "PASS", "Gmsh exited successfully.");

        const GmshMesh parsed = options.mshVersion == "4.1"
            ? ReadGmsh41AsciiMesh(ReadTextFile(mesh))
            : ReadGmsh22AsciiMesh(ReadTextFile(mesh));
        eventWriter.Emit("msh_read", "PASS",
                         "MSH " + options.mshVersion + " parsed by the shared native GmshMeshReader.");
        const auto physicalGroupCounts = ValidatePhysicalGroups(
            parsed, options.requiredPhysicalGroups, options.exactPhysicalGroups);
        eventWriter.Emit("physical_groups_validated", "PASS",
                         std::to_string(parsed.physicalNames.size()) + " named physical groups.");

        // STL coordinate precision is representation metadata, not evidence
        // that the mesh belongs to the analytic OECD/NEA T-junction model.
        const bool validateContainment = options.mainDiameter > 0.0 ||
            options.branchDiameter > 0.0 || options.mainInletLength > 0.0 ||
            options.mainOutletLength > 0.0 || options.branchInletLength > 0.0 ||
            options.containmentTolerance > 0.0;
        TjunctionContainmentResult containment;
        if (validateContainment) {
            containment = ValidateTjunctionContainment(parsed, options);
            eventWriter.Emit("geometry_containment_validated", "PASS",
                std::to_string(containment.sampleCount) +
                " tetrahedron samples are inside the analytic Boolean-union domain.");
        }

        const GmshTetrahedralTopologyReport topology =
            ValidateGmshTetrahedralTopology(parsed);
        const GmshMeshReadReport metrics = BuildGmshMeshReadReport(parsed);
        document["mesh_metrics"] = Json::parse(GmshMeshReadReportToJson(metrics));
        if (!options.regionSurfaceTopology.empty())
            document["region_surface_topology"] = options.regionSurfaceTopology;
        document["tetrahedral_topology"] = {
            {"tetrahedron_count", topology.tetrahedronCount},
            {"boundary_face_count", topology.boundaryFaceCount},
            {"internal_face_count", topology.internalFaceCount},
            {"surface_triangle_count", topology.surfaceTriangleCount}
        };
        Json groups = Json::array();
        for (const auto& entry : parsed.physicalNames) {
            const auto count = physicalGroupCounts.find({entry.first.first, entry.second});
            groups.push_back({
                {"dimension", entry.first.first},
                {"tag", entry.first.second},
                {"name", entry.second},
                {"element_count", count == physicalGroupCounts.end() ? 0 : count->second}
            });
        }
        document["physical_groups"] = std::move(groups);
        if (validateContainment) {
            document["geometry_validation"] = {
                {"status", "PASS"},
                {"geometry", "oecd_nea_vattenfall_t_junction"},
                {"checked_tetrahedra", containment.tetrahedronCount},
                {"checked_samples", containment.sampleCount},
                {"containment_tolerance_m", containment.tolerance},
                {"containment_tolerance_source", containment.toleranceSource},
                {"input_precision_tolerance_m", options.inputPrecisionTolerance},
                {"input_precision_source", options.inputPrecisionSource}
            };
        }
        document["status"] = "success";
        document["validated"] = true;
        document["error"] = nullptr;
        WriteJson(report, document);

        result.status = "success";
        result.nodeCount = parsed.nodes.size();
        result.elementCount = parsed.elements.size();
        result.tetrahedronCount = topology.tetrahedronCount;
        result.physicalGroupCount = parsed.physicalNames.size();
        eventWriter.Emit("msh_validated", "PASS", "MSH structure and tetrahedral boundary topology passed.");
        eventWriter.Emit("report_written", "PASS", report.string());
        eventWriter.Emit("volume_mesh_completed", "PASS", "Native C++ volume-mesh pipeline completed.");
        return result;
    } catch (const std::exception& error) {
        document["status"] = "failed";
        document["validated"] = false;
        document["error"] = error.what();
        try { WriteJson(report, document); } catch (...) {}
        try { eventWriter.Emit("volume_mesh_failed", "FAIL", error.what()); } catch (...) {}
        throw;
    }
}

} // namespace ONEFLOW
