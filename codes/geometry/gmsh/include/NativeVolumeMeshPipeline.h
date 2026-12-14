#pragma once

#include <cstddef>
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
    // Optional STL reconstruction policy recorded in the native mesh report.
    std::string regionSurfaceTopology;
    std::vector<std::string> requiredPhysicalGroups; // "name:dimension" entries
    bool exactPhysicalGroups{false};
    double mainDiameter{0.0};
    double branchDiameter{0.0};
    double mainInletLength{0.0};
    double mainOutletLength{0.0};
    double branchInletLength{0.0};
    double containmentTolerance{0.0};
    // Estimated coordinate quantization bound of the source STL. This is
    // precision metadata and does not independently enable T-junction checks.
    double inputPrecisionTolerance{0.0};
    std::string inputPrecisionSource;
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
