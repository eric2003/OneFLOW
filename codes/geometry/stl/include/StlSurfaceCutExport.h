#pragma once

#include "StlSurfaceCut.h"

#include <filesystem>
#include <map>
#include <string>

#include <nlohmann/json_fwd.hpp>

namespace ONEFLOW {

struct StlCutExportOptions
{
    std::filesystem::path outputDirectory;
    std::filesystem::path inputStl;
    std::filesystem::path requestJson;
    std::string operation{"generic_cpp_plane_set_stl_surface_cut"};
    std::string wallFileName{"wall.stl"};
    std::string closedSurfaceFileName{"closed_surface.stl"};
    // Optional compatibility names keyed by parent region (inflow/outflow)
    // and by subregion. Unspecified names use deterministic generic defaults.
    std::map<std::string, std::string> regionFileNames;
    std::map<std::string, std::string> subregionFileNames;
    nlohmann::json reportMetadata = nlohmann::json::object();
};

struct StlCutExportSummary
{
    std::filesystem::path closedSurfaceFile;
    std::filesystem::path regionManifestFile;
    std::filesystem::path cutReportFile;
};

// Shared artifact writer for all PlaneSet-based cutting adapters. Geometry
// execution and case-specific region mapping remain outside this service.
StlCutExportSummary ExportStlCutResult(
    const StlMesh& source,
    const StlCutRequest& request,
    const StlCutResult& result,
    const StlCutExportOptions& options);

} // namespace ONEFLOW
