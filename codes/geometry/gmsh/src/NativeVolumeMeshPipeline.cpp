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
#include <iostream>
#include <iterator>
#include <map>
#include <set>
#include <sstream>
#include <stdexcept>
#include <string>
#include <system_error>
#include <vector>
#include <utility>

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
    EventWriter(const fs::path& path, const std::string& implementationId,
                const std::string& stageId,
                const std::optional<PipelineExecutionContext>& executionContext,
                std::function<bool()> interruptionRequested)
        : path_(path), implementationId_(implementationId), stageId_(stageId),
          executionContext_(executionContext),
          interruptionRequested_(std::move(interruptionRequested))
    {
        if (executionContext_) executionContext_->Validate();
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
        const std::string eventKind =
            name == "volume_mesh_started" ? "stage_start" :
            (name == "volume_mesh_completed" || name == "volume_mesh_failed")
                ? "stage_end" : "stage_event";
        const std::string effectiveStatus =
            status == "FAIL" && interruptionRequested_ && interruptionRequested_()
                ? "INTERRUPTED" : status;
        Json event{
            {"schema", "oneflow.execution-stage-event"},
            {"version", executionContext_ ? 2 : 1},
            {"language", "cpp"},
            {"module", "NativeVolumeMeshPipeline"},
            {"role", "core"},
            {"implementation_id", implementationId_},
            {"stage_id", stageId_},
            {"event", eventKind},
            {"stage", stageId_},
            {"event_name", name},
            {"status", effectiveStatus},
            {"timestamp_unix_ms", milliseconds},
            {"message", message}
        };
        if (executionContext_) {
            event["pipeline_definition_id"] = executionContext_->pipelineDefinitionId;
            event["execution_id"] = executionContext_->executionId;
            event["parent_execution_id"] = executionContext_->parentExecutionId;
            event["root_execution_id"] = executionContext_->rootExecutionId;
            event["component_id"] = executionContext_->componentId;
        }
        stream_ << event.dump() << '\n';
        stream_.flush();
        if (!stream_) throw std::runtime_error("Failed writing native execution event: " + name);

        if (eventKind == "stage_start" || eventKind == "stage_end") {
            const std::string label = eventKind == "stage_start" ? "START" : "END";
            const std::string line =
                "[IMPLEMENTATION][" + label + "] mode=CPP language=CPP role=CORE stage=" +
                stageId_ + " status=" + effectiveStatus +
                " implementation_id=" + implementationId_ +
                " module=NativeVolumeMeshPipeline message=" + message;
            const fs::path executionLog = path_.parent_path() / "implementation_execution.log";
            std::ofstream logStream(executionLog, std::ios::app);
            if (!logStream)
                throw std::runtime_error("Cannot append native implementation execution log: " +
                                         executionLog.string());
            logStream << line << '\n';
            logStream.flush();
            if (!logStream)
                throw std::runtime_error("Failed appending native implementation execution log: " +
                                         executionLog.string());
            std::cout << line << std::endl;
        }
    }

private:
    fs::path path_;
    std::string implementationId_;
    std::string stageId_;
    std::optional<PipelineExecutionContext> executionContext_;
    std::function<bool()> interruptionRequested_;
    std::ofstream stream_;
};

fs::path NormalizeNativeImplementationEventsPath(
    const fs::path& requested, const fs::path& mesh)
{
    fs::path events = requested.empty()
        ? fs::path(mesh.string() + ".events.jsonl")
        : fs::absolute(requested).lexically_normal();

    // Native volume-mesh callers historically placed their event JSONL beside
    // result meshes. Route-owned implementation evidence has one canonical
    // location, so redirect only the known <stl_to_gmsh>/results layout.
    const fs::path resultsDirectory = events.parent_path();
    if (resultsDirectory.filename() == "results" &&
        resultsDirectory.parent_path().filename() == "stl_to_gmsh") {
        events = resultsDirectory.parent_path() / "events" / events.filename();
    }
    return events.lexically_normal();
}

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
    const fs::path events = NormalizeNativeImplementationEventsPath(
        options.eventsFile, mesh);
    if (!fs::is_regular_file(geometry))
        throw std::runtime_error("Gmsh geometry input does not exist: " + geometry.string());
    if (geometry == mesh || geometry == report || geometry == events || mesh == report ||
        mesh == events || report == events)
        throw std::invalid_argument("Geometry, MSH, report and event paths must be distinct");
    if (!mesh.parent_path().empty()) fs::create_directories(mesh.parent_path());

    EventWriter eventWriter(events, options.implementationId, options.stageId,
                            options.executionContext, options.interruptionRequested);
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
        if (!std::isfinite(options.inputPrecision.coordinateErrorBound) || options.inputPrecision.coordinateErrorBound < 0.0)
            throw std::invalid_argument("Input coordinate precision error bound must be finite and non-negative");
        document["input_precision"] = {{"coordinate_error_bound", options.inputPrecision.coordinateErrorBound}, {"source", options.inputPrecision.source}};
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

        Json validationRecords = Json::array();
        std::set<std::string> validatorIds;
        for (const auto& validator : options.validators) {
            if (!validator) throw std::invalid_argument("Native mesh validation plan contains a null validator");
            NativeMeshValidationResult validation = validator->Validate(parsed, options.inputPrecision);
            if (!validatorIds.insert(validation.validatorId).second) throw std::runtime_error("Duplicate native mesh validator ID: " + validation.validatorId);
            validationRecords.push_back({
                {"validator_id", validation.validatorId}, {"status", validation.status}, {"message", validation.message}, {"evidence", validation.evidence}
            });
            // Persist each completed record immediately so FAIL and contract errors
            // retain the evidence collected before the pipeline aborts.
            document["validations"] = validationRecords;
            if (!validation.legacyReportKey.empty())
                document[validation.legacyReportKey] = validation.legacyReport;
            eventWriter.Emit(validation.eventStage.empty() ? "mesh_validator_completed" : validation.eventStage, validation.status, validation.message);
            ValidateNativeMeshValidationResult(validation);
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
