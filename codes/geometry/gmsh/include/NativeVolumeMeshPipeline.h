#pragma once

#include <cstddef>
#include "NativeMeshValidation.h"
#include <memory>
#include <string>
#include <vector>

namespace ONEFLOW {

struct NativeVolumeMeshOptions {
    std::string gmshExecutable{"gmsh"};
    std::string mshVersion{"4.1"};
    std::string geometryFile;
    std::string meshFile;
    std::string workingDirectory;
    std::string reportFile;
    std::string eventsFile;
    // Runtime evidence identity; defaults identify the shared native meshing stage.
    std::string implementationId{"native-volume-mesh-pipeline"};
    std::string stageId{"stl_to_gmsh"};
    // Optional STL reconstruction policy recorded in the native mesh report.
    std::string regionSurfaceTopology;
    std::vector<std::string> requiredPhysicalGroups; // "name:dimension" entries
    bool exactPhysicalGroups{false};
    std::vector<std::shared_ptr<const INativeMeshValidator>> validators;
    InputPrecisionMetadata inputPrecision;
};

struct NativeVolumeMeshResult {
    std::string status;
    std::string meshFile;
    std::string reportFile;
    std::string eventsFile;
    std::size_t nodeCount{0};
    std::size_t elementCount{0};
    std::size_t tetrahedronCount{0};
    std::size_t physicalGroupCount{0};
};

// Executes Gmsh and performs MSH parsing, physical-group checks and
// first-order tetrahedral boundary-topology validation in native C++.
NativeVolumeMeshResult GenerateAndValidateNativeVolumeMesh(
    const NativeVolumeMeshOptions& options);

} // namespace ONEFLOW
