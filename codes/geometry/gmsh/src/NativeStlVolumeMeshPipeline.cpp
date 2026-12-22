#include "NativeStlVolumeMeshPipeline.h"

#include "CfdBoundaryAdapter.h"

#include "StlMeshIO.h"
#include "StlSurfaceRegionManifest.h"
#include "StlSurfaceTopology.h"
#include "TriangleRegionProvenance.h"
#include "ProcessRunner.h"
#include "GmshMeshReader.h"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <iterator>
#include <limits>
#include <map>
#include <regex>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>
#include <iterator>

namespace ONEFLOW {
namespace fs = std::filesystem;
namespace {

std::pair<double, std::string> EstimateStlInputPrecision(const fs::path& path)
{
    const std::uintmax_t byteCount = fs::file_size(path);
    bool binaryStl = false;
    if (byteCount >= 84) {
        std::ifstream input(path, std::ios::binary);
        input.seekg(80, std::ios::beg);
        std::uint32_t triangleCount = 0;
        input.read(reinterpret_cast<char*>(&triangleCount), sizeof(triangleCount));
        if (input && byteCount == 84u + static_cast<std::uintmax_t>(triangleCount) * 50u)
            binaryStl = true;
    }

    const StlMesh mesh = StlMeshReader::Read(path.string());
    if (mesh.triangles.empty())
        throw std::runtime_error("Cannot estimate STL input precision from an empty mesh: " + path.string());

    double tolerance = 0.0;
    for (const StlTriangle& triangle : mesh.triangles) {
        for (const auto& point : triangle.vertices) {
            for (double coordinate : point) {
                if (!std::isfinite(coordinate))
                    throw std::runtime_error("STL input contains a non-finite coordinate");
                double halfUlp = 0.0;
                if (binaryStl) {
                    const float value = static_cast<float>(coordinate);
                    if (!std::isfinite(value))
                        throw std::runtime_error("STL coordinate exceeds float32 range");
                    const float lower = std::nextafter(value, -std::numeric_limits<float>::infinity());
                    const float upper = std::nextafter(value, std::numeric_limits<float>::infinity());
                    halfUlp = 0.5 * std::max(
                        static_cast<double>(value) - lower,
                        static_cast<double>(upper) - value);
                } else {
                    const double lower = std::nextafter(coordinate, -std::numeric_limits<double>::infinity());
                    const double upper = std::nextafter(coordinate, std::numeric_limits<double>::infinity());
                    halfUlp = 0.5 * std::max(coordinate - lower, upper - coordinate);
                }
                tolerance = std::max(tolerance, halfUlp);
            }
        }
    }
    return {tolerance, binaryStl
        ? "binary_stl_float32_half_ulp"
        : "ascii_stl_double_round_trip_half_ulp"};
}

struct Bounds
{
    std::array<double, 3> lower{
        std::numeric_limits<double>::infinity(),
        std::numeric_limits<double>::infinity(),
        std::numeric_limits<double>::infinity()};
    std::array<double, 3> upper{
        -std::numeric_limits<double>::infinity(),
        -std::numeric_limits<double>::infinity(),
        -std::numeric_limits<double>::infinity()};
};

Bounds ReadBounds(const fs::path& path)
{
    const StlMesh mesh = StlMeshReader::Read(path.string());
    if (mesh.triangles.empty())
        throw std::runtime_error("STL port subregion contains no triangles: " + path.string());
    Bounds bounds;
    for (const StlTriangle& triangle : mesh.triangles)
        for (const auto& point : triangle.vertices)
            for (std::size_t axis = 0; axis < 3; ++axis) {
                if (!std::isfinite(point[axis]))
                    throw std::runtime_error("STL port subregion contains a non-finite coordinate");
                bounds.lower[axis] = std::min(bounds.lower[axis], point[axis]);
                bounds.upper[axis] = std::max(bounds.upper[axis], point[axis]);
            }
    return bounds;
}

std::string Number(double value)
{
    std::ostringstream output;
    output << std::setprecision(17) << value;
    return output.str();
}

void ValidateOptions(const NativeStlVolumeMeshOptions& options)
{
    if (options.stlFile.empty() || options.regionManifestFile.empty())
        throw std::invalid_argument("Native STL volume meshing requires STL and region-manifest paths");
    if (options.volumeMesh.meshFile.empty() || options.volumeMesh.gmshExecutable.empty())
        throw std::invalid_argument("Native STL volume meshing requires MSH output and Gmsh executable");
    if (!std::isfinite(options.meshSizeMin) || options.meshSizeMin <= 0.0 ||
        !std::isfinite(options.meshSizeMax) || options.meshSizeMax <= 0.0 ||
        options.meshSizeMin > options.meshSizeMax)
        throw std::invalid_argument("Native STL mesh-size bounds must be positive, finite and ordered");
    if (!std::isfinite(options.surfaceAngleDegrees) ||
        options.surfaceAngleDegrees <= 0.0 || options.surfaceAngleDegrees >= 180.0)
        throw std::invalid_argument("Surface classification angle must be between 0 and 180 degrees");
    if (!std::isfinite(options.curveAngleDegrees) ||
        options.curveAngleDegrees <= 0.0 || options.curveAngleDegrees > 180.0)
        throw std::invalid_argument("Curve classification angle must be in (0, 180] degrees");
    if (!std::isfinite(options.topologyTolerance) || options.topologyTolerance <= 0.0)
        throw std::invalid_argument("STL topology tolerance must be positive and finite");
}

fs::path WriteClassifiedGeometry(const NativeStlVolumeMeshOptions& options)
{
    const fs::path stl = fs::absolute(options.stlFile).lexically_normal();
    const fs::path manifest = fs::absolute(options.regionManifestFile).lexically_normal();
    fs::path geo = fs::absolute(options.volumeMesh.meshFile).lexically_normal();
    geo.replace_extension(".geo");
    if (!fs::is_regular_file(stl))
        throw std::runtime_error("Native STL input does not exist: " + stl.string());

    const StlSurfaceRegionManifest regions =
        ReadAndValidateStlSurfaceRegionManifest(manifest, stl, 1.0e-10);
    const CfdBoundaryAdapter boundaryAdapter(options.cfdBoundaryNameMapping);
    const StlMesh shell = StlMeshReader::Read(stl.string());
    const StlSurfaceTopologyReport topology =
        AnalyzeStlSurface(shell, options.topologyTolerance);
    if (!topology.IsClosedGenusZeroShell() ||
        !topology.HasConsistentOutwardOrientation(options.topologyTolerance))
        throw std::runtime_error(
            "classify_reparametrize requires one closed, outward-oriented genus-zero STL shell");

    const double capTolerance = std::max(10.0e-10, 1.0e-6);
    std::map<std::string, std::vector<std::pair<std::string, Bounds>>> caps{
        {"inflow", {}}, {"outflow", {}}};
    for (const auto& entry : regions.subregions) {
        const std::string parent = boundaryAdapter.ToCfdBoundary(entry.second.parentRegion);
        if (parent != "inflow" && parent != "outflow") continue;
        const Bounds bounds = ReadBounds(entry.second.file);
        std::array<double, 3> extents{};
        for (std::size_t axis = 0; axis < 3; ++axis)
            extents[axis] = bounds.upper[axis] - bounds.lower[axis];
        const std::size_t planeAxis = static_cast<std::size_t>(
            std::distance(extents.begin(), std::min_element(extents.begin(), extents.end())));
        if (extents[planeAxis] > capTolerance) {
            std::ostringstream message;
            message << entry.first << " is not an axis-aligned planar port patch; "
                    << "smallest extent=" << Number(extents[planeAxis])
                    << " m, tolerance=" << Number(capTolerance) << " m";
            throw std::runtime_error(message.str());
        }
        caps[parent].push_back({entry.first, bounds});
    }
    for (const std::string parent : {"inflow", "outflow"}) {
        if (caps[parent].empty()) {
            const auto region = std::find_if(
                regions.regions.begin(), regions.regions.end(),
                [&](const auto& entry) {
                    return boundaryAdapter.ToCfdBoundary(entry.first) == parent;
                });
            if (region == regions.regions.end())
                throw std::runtime_error(
                    "classified whole-shell reconstruction requires a region mapped to " + parent);
            // Simple generated pipe shells expose one aggregate planar cap per
            // port but no finer subregions. Use that checksum-validated patch
            // as the cap selector; multi-port junctions continue to use their
            // explicitly named subregions above.
            const Bounds bounds = ReadBounds(region->second.file);
            std::array<double, 3> extents{};
            for (std::size_t axis = 0; axis < 3; ++axis)
                extents[axis] = bounds.upper[axis] - bounds.lower[axis];
            const std::size_t planeAxis = static_cast<std::size_t>(
                std::distance(extents.begin(), std::min_element(extents.begin(), extents.end())));
            if (extents[planeAxis] > capTolerance) {
                std::ostringstream message;
                message << parent << " aggregate region is not an axis-aligned planar port patch; "
                        << "smallest extent=" << Number(extents[planeAxis])
                        << " m, tolerance=" << Number(capTolerance) << " m";
                throw std::runtime_error(message.str());
            }
            caps[parent].push_back({parent, bounds});
        }
    }

    const std::string sourcePath = stl.generic_string();
    if (sourcePath.find('"') != std::string::npos)
        throw std::invalid_argument("STL source path must not contain a quote character");
    if (!geo.parent_path().empty()) fs::create_directories(geo.parent_path());
    std::ofstream script(geo, std::ios::trunc);
    if (!script) throw std::runtime_error("Cannot create native classified STL geometry: " + geo.string());

    script << std::setprecision(17)
        << "// Native C++ equivalent of OneFLOW classify_reparametrize whole-shell reconstruction.\n"
        << "SetFactory(\"Built-in\");\n"
        << "Mesh.MshFileVersion = 4.1;\n"
        << "Mesh.Binary = 0;\n"
        << "Mesh.ElementOrder = 1;\n"
        << "Merge \"" << sourcePath << "\";\n"
        << "CreateTopology;\n"
        << "ClassifySurfaces{" << options.surfaceAngleDegrees
        << " * Pi / 180, 1, 1, " << options.curveAngleDegrees << " * Pi / 180};\n"
        << "CreateGeometry;\n"
        << "surfaceEntities[] = Surface{:};\n"
        << "inflow[] = {};\noutflow[] = {};\n";

    std::size_t portIndex = 0;
    for (const std::string parent : {"inflow", "outflow"}) {
        for (const auto& cap : caps[parent]) {
            const std::string& name = cap.first;
            if (!std::regex_match(name, std::regex("[A-Za-z_][A-Za-z0-9_]*")))
                throw std::invalid_argument("Unsafe STL port subregion name for Gmsh Physical Surface: " + name);
            const Bounds& bounds = cap.second;
            const std::string variable = "portCap" + std::to_string(portIndex++);
            script << variable << "[] = Surface In BoundingBox{";
            for (std::size_t axis = 0; axis < 3; ++axis) {
                if (axis) script << ", ";
                script << Number(bounds.lower[axis] - capTolerance);
            }
            for (std::size_t axis = 0; axis < 3; ++axis)
                script << ", " << Number(bounds.upper[axis] + capTolerance);
            script << "};\n" << parent << "[] += " << variable << "[];\n";
            if (options.preservePortSubregions)
                script << "Physical Surface(\"" << name << "\") = {" << variable << "[]};\n";
        }
    }

    script << "wall[] = surfaceEntities[];\n"
        << "wall[] -= inflow[];\nwall[] -= outflow[];\n"
        << "Surface Loop(1) = {surfaceEntities[]};\n"
        << "Volume(1) = {1};\n"
        << "Mesh.MeshSizeMin = " << options.meshSizeMin << ";\n"
        << "Mesh.MeshSizeMax = " << options.meshSizeMax << ";\n"
        << "Mesh.MeshSizeFromCurvature = 0;\n"
        << "Mesh.MeshSizeExtendFromBoundary = 0;\n"
        << "Mesh.MeshSizeFromPoints = 0;\n"
        << "Mesh.Algorithm = 6;\n"
        << "Mesh.Algorithm3D = 10;\n"
        << "Mesh.Optimize = 1;\n"
        << "Mesh.OptimizeNetgen = 1;\n"
        << "Physical Surface(\"wall\") = {wall[]};\n";
    if (!options.preservePortSubregions)
        script << "Physical Surface(\"inflow\") = {inflow[]};\n"
               << "Physical Surface(\"outflow\") = {outflow[]};\n";
    script << "Physical Volume(\"fluid_domain\") = {1};\n";
    script.close();
    if (!script) throw std::runtime_error("Failed writing native classified STL geometry: " + geo.string());
    return geo;
}

fs::path WriteProvenanceClassifiedGeometry(const NativeStlVolumeMeshOptions& options)
{
    const fs::path stl = fs::absolute(options.stlFile).lexically_normal();
    fs::path geo = fs::absolute(options.volumeMesh.meshFile).lexically_normal();
    geo.replace_extension(".geo");
    fs::path classifiedMsh = geo;
    classifiedMsh.replace_extension(".classified.msh");
    const auto manifest = ReadAndValidateStlSurfaceRegionManifest(
        options.regionManifestFile, options.stlFile, 1.0e-10);
    const StlMesh source = StlMeshReader::Read(stl.string());
    const std::string sourcePath = stl.generic_string();
    if (sourcePath.find('"') != std::string::npos)
        throw std::invalid_argument("STL source path must not contain a quote character");
    fs::path classifyGeo = geo;
    classifyGeo.replace_extension(".classify.geo");
    {
        std::ofstream script(classifyGeo, std::ios::trunc);
        if (!script) throw std::runtime_error("Cannot create classified STL staging geometry");
        script << std::setprecision(17)
            << "SetFactory(\"Built-in\");\nMesh.MshFileVersion = 4.1;\nMesh.Binary = 0;\n"
            << "Merge \"" << sourcePath << "\";\nCreateTopology;\n"
            << "ClassifySurfaces{" << options.surfaceAngleDegrees
            << " * Pi / 180, 1, 1, " << options.curveAngleDegrees << " * Pi / 180};\n"
            << "CreateGeometry;\nSave \"" << classifiedMsh.generic_string() << "\";\n";
        if (!script) throw std::runtime_error("Failed writing classified STL staging geometry");
    }
    const ProcessResult classification = RunProcess(
        options.volumeMesh.gmshExecutable,
        {classifyGeo.string(), "-0", "-nopopup", "-format", "msh4", "-o", classifiedMsh.string()},
        options.volumeMesh.workingDirectory.empty() ? stl.parent_path().string()
                                                     : options.volumeMesh.workingDirectory);
    if (!classification.started || classification.exitCode != 0)
        throw std::runtime_error("Gmsh surface classification failed: " +
            (classification.errorMessage.empty() ? classification.output : classification.errorMessage));
    std::ifstream classifiedInput(classifiedMsh, std::ios::binary);
    if (!classifiedInput) throw std::runtime_error("Gmsh did not create classified surface MSH");
    const std::string classifiedText{std::istreambuf_iterator<char>{classifiedInput},
                                     std::istreambuf_iterator<char>{}};
    const GmshMesh classified = ReadGmsh41AsciiMesh(classifiedText);
    const TriangleRegionAssignments assignments = BuildTriangleRegionAssignments(source, manifest);
    const auto entityRegions = MapClassifiedSurfaceRegions(source, assignments, classified);
    std::ofstream output(geo, std::ios::trunc);
    if (!output) throw std::runtime_error("Cannot create provenance-classified volume geometry");
    output << "SetFactory(\"Built-in\");\nMesh.MshFileVersion = 4.1;\nMesh.Binary = 0;\n"
           << "Merge \"" << classifiedMsh.generic_string() << "\";\n"
           << "surfaceEntities[] = Surface{:};\nSurface Loop(1) = {surfaceEntities[]};\nVolume(1) = {1};\n";
    int physicalTag = 1;
    for (const auto& region : entityRegions) {
        output << "Physical Surface(\"" << region.first << "\", " << physicalTag++ << ") = {";
        for (std::size_t i = 0; i < region.second.size(); ++i) {
            if (i) output << ", ";
            output << region.second[i];
        }
        output << "};\n";
    }
    output << "Physical Volume(\"fluid_domain\", 1) = {1};\n"
           << "Mesh.MeshSizeMin = " << options.meshSizeMin << ";\n"
           << "Mesh.MeshSizeMax = " << options.meshSizeMax << ";\n";
    if (!output) throw std::runtime_error("Failed writing provenance-classified volume geometry");
    return geo;
}

} // namespace

NativeVolumeMeshResult GenerateAndValidateNativeStlVolumeMesh(
    const NativeStlVolumeMeshOptions& options)
{
    ValidateOptions(options);
    NativeVolumeMeshOptions volumeOptions = options.volumeMesh;
    volumeOptions.geometryFile = (options.useTriangleProvenance
        ? WriteProvenanceClassifiedGeometry(options)
        : WriteClassifiedGeometry(options)).string();
    const auto inputPrecision = EstimateStlInputPrecision(fs::absolute(options.stlFile).lexically_normal());
    volumeOptions.inputPrecision.coordinateErrorBound = inputPrecision.first;
    volumeOptions.inputPrecision.source = inputPrecision.second;
    const StlSurfaceRegionManifest regions =
        ReadAndValidateStlSurfaceRegionManifest(
            options.regionManifestFile, options.stlFile, 1.0e-10);
    const CfdBoundaryAdapter boundaryAdapter(options.cfdBoundaryNameMapping);
    volumeOptions.requiredPhysicalGroups = {"wall:2"};
    if (options.preservePortSubregions) {
        for (const auto& entry : regions.subregions)
            if (boundaryAdapter.ToCfdBoundary(entry.second.parentRegion) == "inflow" ||
                boundaryAdapter.ToCfdBoundary(entry.second.parentRegion) == "outflow")
                volumeOptions.requiredPhysicalGroups.push_back(entry.first + ":2");
    } else {
        volumeOptions.requiredPhysicalGroups.push_back("inflow:2");
        volumeOptions.requiredPhysicalGroups.push_back("outflow:2");
    }
    volumeOptions.requiredPhysicalGroups.push_back("fluid_domain:3");
    volumeOptions.exactPhysicalGroups = true;
    volumeOptions.regionSurfaceTopology = options.preservePortSubregions
        ? "classify_reparametrize_preserve_ports"
        : "classify_reparametrize";
    return GenerateAndValidateNativeVolumeMesh(volumeOptions);
}

} // namespace ONEFLOW
