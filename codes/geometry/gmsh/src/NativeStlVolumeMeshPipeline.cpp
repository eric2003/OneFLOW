#include "NativeStlVolumeMeshPipeline.h"

#include "StlMeshIO.h"
#include "StlSurfaceRegionManifest.h"
#include "StlSurfaceTopology.h"

#include <algorithm>
#include <array>
#include <cmath>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <iterator>
#include <limits>
#include <map>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

namespace ONEFLOW {
namespace fs = std::filesystem;
namespace {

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
        const std::string& parent = entry.second.parentRegion;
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
    for (const std::string parent : {"inflow", "outflow"})
        if (caps[parent].empty())
            throw std::runtime_error(
                "classified whole-shell reconstruction requires named planar " +
                parent + " subregions");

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

    for (const std::string parent : {"inflow", "outflow"}) {
        for (std::size_t index = 0; index < caps[parent].size(); ++index) {
            const Bounds& bounds = caps[parent][index].second;
            const std::string variable = parent + "Cap" + std::to_string(index);
            script << variable << "[] = Surface In BoundingBox{";
            for (std::size_t axis = 0; axis < 3; ++axis) {
                if (axis) script << ", ";
                script << Number(bounds.lower[axis] - capTolerance);
            }
            for (std::size_t axis = 0; axis < 3; ++axis) {
                script << ", " << Number(bounds.upper[axis] + capTolerance);
            }
            script << "};\n" << parent << "[] += " << variable << "[];\n";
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
        << "Physical Surface(\"wall\") = {wall[]};\n"
        << "Physical Surface(\"inflow\") = {inflow[]};\n"
        << "Physical Surface(\"outflow\") = {outflow[]};\n"
        << "Physical Volume(\"fluid_domain\") = {1};\n";
    script.close();
    if (!script) throw std::runtime_error("Failed writing native classified STL geometry: " + geo.string());
    return geo;
}

} // namespace

NativeVolumeMeshResult GenerateAndValidateNativeStlVolumeMesh(
    const NativeStlVolumeMeshOptions& options)
{
    ValidateOptions(options);
    NativeVolumeMeshOptions volumeOptions = options.volumeMesh;
    volumeOptions.geometryFile = WriteClassifiedGeometry(options).string();
    volumeOptions.requiredPhysicalGroups = {
        "wall:2", "inflow:2", "outflow:2", "fluid_domain:3"};
    volumeOptions.exactPhysicalGroups = true;
    volumeOptions.regionSurfaceTopology = "classify_reparametrize";
    return GenerateAndValidateNativeVolumeMesh(volumeOptions);
}

} // namespace ONEFLOW
