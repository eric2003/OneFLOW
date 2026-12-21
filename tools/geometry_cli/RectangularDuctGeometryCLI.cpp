#include "RectangularDuctGeometryCLI.h"

#include "GeometryHash.h"
#include "RectangularDuctGeometryConstructors.h"
#include "StlMeshIO.h"
#include "StlSurfaceTopology.h"

#include <nlohmann/json.hpp>

#include <algorithm>
#include <array>
#include <cmath>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <iterator>
#include <set>
#include <stdexcept>
#include <string>
#include <vector>

namespace {
using Json = nlohmann::json;

struct LoadedConfig
{
    ONEFLOW::RectangularDuctParameters parameters;
    std::string units;
    Json parameterDocument;
};

std::filesystem::path FindRepositoryRoot()
{
    auto current = std::filesystem::weakly_canonical(
        std::filesystem::current_path());
    for (auto candidate = current; !candidate.empty();)
    {
        if (std::filesystem::is_directory(candidate / "grid") &&
            std::filesystem::is_directory(candidate / "codes"))
            return candidate;
        const auto parent = candidate.parent_path();
        if (parent == candidate) break;
        candidate = parent;
    }
    return current;
}

void ValidateExternalOutput(const std::filesystem::path& output)
{
    const auto root = FindRepositoryRoot();
    const auto target = std::filesystem::weakly_canonical(output.parent_path());
    const auto relative = target.lexically_relative(root);
    if (!relative.empty() &&
        *relative.begin() != std::filesystem::path(".."))
        throw std::invalid_argument(
            "Generated assets must stay outside the source repository");
}

LoadedConfig ReadConfig(const std::filesystem::path& path)
{
    std::ifstream input(path);
    if (!input) throw std::runtime_error(
        "Cannot open rectangular duct stage configuration: " + path.string());

    Json document;
    input >> document;
    if (document.value("schema", std::string{}) != "oneflow.mesh-stage-case" ||
        document.value("id", std::string{}) != "straight_duct_rectangular_duct")
        throw std::invalid_argument(
            "Configuration is not the Straight Rectangular Duct stage.json");

    const Json& generator = document.at("generator");
    const Json& values = generator.at("parameters");
    LoadedConfig config;
    config.parameters.length = values.at("length").get<double>();
    config.parameters.width = values.at("width").get<double>();
    config.parameters.height = values.at("height").get<double>();
    config.parameters.axialDivisions =
        values.at("axial_divisions").get<int>();
    config.units = generator.value("units", std::string("m"));
    config.parameterDocument = values;

    if (config.units != "m" && config.units != "mm" &&
        config.units != "cm" && config.units != "in")
        throw std::invalid_argument(
            "Rectangular duct units must be one of m, mm, cm, in");
    return config;
}

std::string ReadBytes(const std::filesystem::path& path)
{
    std::ifstream input(path, std::ios::binary);
    if (!input) throw std::runtime_error(
        "Cannot read generated geometry artifact: " + path.string());
    return std::string(
        std::istreambuf_iterator<char>(input),
        std::istreambuf_iterator<char>());
}

std::string HashFile(const std::filesystem::path& path)
{
    return ONEFLOW::ComputeSha256(ReadBytes(path));
}

void WriteJson(const std::filesystem::path& path, const Json& document)
{
    std::ofstream output(path);
    if (!output) throw std::runtime_error(
        "Cannot write geometry metadata: " + path.string());
    output << document.dump(2) << '\n';
    if (!output) throw std::runtime_error(
        "Failed writing geometry metadata: " + path.string());
}

std::filesystem::path ParseConfigAndOutput(
    int argc, char** argv, std::filesystem::path& configPath)
{
    std::filesystem::path output;
    for (int i = 2; i < argc; ++i)
    {
        const std::string option = argv[i];
        if (i + 1 >= argc)
            throw std::invalid_argument("Missing value for " + option);
        const std::string value = argv[++i];
        if (option == "--config") configPath = value;
        else if (option == "--output") output = value;
        else throw std::invalid_argument(
            "Unknown rectangular duct option: " + option);
    }
    if (configPath.empty() || output.empty())
        throw std::invalid_argument(
            "rectangular-duct requires --config and --output");
    return output;
}

void WriteRectangularDuctArtifacts(
    const std::filesystem::path& output,
    const LoadedConfig& config,
    const ONEFLOW::StlSurfaceSweepResult& swept)
{
    const auto topology = ONEFLOW::AnalyzeStlSurface(swept.mesh);
    const double expectedVolume =
        config.parameters.length * config.parameters.width *
        config.parameters.height;
    const double volumeTolerance = std::max(1.0e-12, expectedVolume * 1.0e-10);
    if (!topology.IsClosedGenusZeroShell() ||
        !topology.HasConsistentOutwardOrientation() ||
        std::abs(topology.signedVolume - expectedVolume) > volumeTolerance)
        throw std::runtime_error(
            "C++ rectangular duct sweep failed closed-shell/orientation/volume validation");

    std::filesystem::create_directories(output.parent_path());
    ONEFLOW::StlMeshWriter::WriteASCII(output.string(), swept.mesh);

    Json regions = {
        {"schema", "oneflow.stl-surface-regions"},
        {"version", 1},
        {"closed_surface_file", output.filename().string()},
        {"closed_surface_sha256", HashFile(output)},
        {"regions", Json::object()}
    };
    Json regionCounts = Json::object();
    for (const std::string name : {"wall", "inflow", "outflow"})
    {
        ONEFLOW::StlMesh patch;
        patch.header = "OneFLOW rectangular duct " + name;
        for (std::size_t i = 0; i < swept.mesh.triangles.size(); ++i)
        {
            if (swept.triangleRegions.at(i) == name)
                patch.triangles.push_back(swept.mesh.triangles[i]);
        }
        const auto patchPath = output.parent_path() /
            (output.stem().string() + "." + name + ".stl");
        ONEFLOW::StlMeshWriter::WriteASCII(patchPath.string(), patch);
        regions["regions"][name] = {
            {"file", patchPath.filename().string()},
            {"triangle_count", patch.triangles.size()},
            {"sha256", HashFile(patchPath)}
        };
        regionCounts[name] = patch.triangles.size();
    }
    const auto regionManifestPath =
        output.parent_path() / "region_manifest.json";
    WriteJson(regionManifestPath, regions);

    std::set<std::array<double, 3>> vertices;
    for (const auto& triangle : swept.mesh.triangles)
        for (const auto& point : triangle.vertices)
            vertices.insert(point);

    Json manifestParameters = config.parameterDocument;
    manifestParameters["units"] = config.units;
    const Json definition = {
        {"kind", "straight_rectangular_duct"},
        {"units", config.units},
        {"parameters", manifestParameters}
    };
    std::filesystem::path sourcePath(__FILE__);
    if (sourcePath.is_relative())
        sourcePath = std::filesystem::current_path() / sourcePath;
    std::string sourceHash;
    if (std::filesystem::is_regular_file(sourcePath))
        sourceHash = HashFile(sourcePath);

    Json manifest = {
        {"schema", "oneflow.stl-geometry-manifest"},
        {"version", 1},
        {"asset_id", "geometry.straight_duct.rectangular_duct"},
        {"geometry", "straight_rectangular_duct"},
        {"units", config.units},
        {"parameters", manifestParameters},
        {"definition", definition},
        {"definition_sha256", ONEFLOW::ComputeSha256(definition.dump())},
        {"generator", {
            {"name", "oneflow_rectangular_duct_geometry"},
            {"version", "1.0"},
            {"source", "RectangularDuctGeometryCLI.cpp"},
            {"source_sha256", sourceHash}
        }},
        {"surface", {
            {"vertex_count", vertices.size()},
            {"triangle_count", swept.mesh.triangles.size()},
            {"watertight", topology.IsClosedTwoManifold()},
            {"signed_volume", topology.signedVolume}
        }},
        {"region_manifest", regionManifestPath.filename().string()},
        {"region_triangle_counts", regionCounts},
        {"stl_file", output.filename().string()},
        {"stl_sha256", HashFile(output)},
        {"intended_gmsh_physical_groups", {
            {"surface", {"wall", "inflow", "outflow"}},
            {"volume", {"fluid_domain"}}
        }},
        {"notes",
            "A constant rectangular polygon swept along a straight X-axis path; "
            "inlet/outlet caps are not wall regions."}
    };
    auto geometryManifestPath = output;
    geometryManifestPath.replace_extension(".geometry.json");
    WriteJson(geometryManifestPath, manifest);
}

} // namespace

int RunRectangularDuctCommand(int argc, char** argv)
{
    try
    {
        std::filesystem::path configPath;
        auto output = ParseConfigAndOutput(argc, argv, configPath);
        configPath = std::filesystem::absolute(configPath);
        output = std::filesystem::absolute(output);
        ValidateExternalOutput(output);
        const auto config = ReadConfig(configPath);
        const auto swept = ONEFLOW::BuildRectangularDuctSurface(
            config.parameters);
        WriteRectangularDuctArtifacts(output, config, swept);
        std::cout << "PASS: rectangular duct STL " << output
                  << " (" << swept.mesh.triangles.size() << " triangles)\n";
        return 0;
    }
    catch (const std::exception& error)
    {
        std::cerr << "rectangular duct generation failed: "
                  << error.what() << '\n';
        return 2;
    }
}

int RunRectangularDuctOccGeoCommand(int argc, char** argv)
{
    try
    {
        std::filesystem::path configPath;
        std::filesystem::path output;
        double meshSize = 0.25;
        double mshVersion = 4.1;
        for (int i = 2; i < argc; ++i)
        {
            const std::string option = argv[i];
            if (i + 1 >= argc)
                throw std::invalid_argument("Missing value for " + option);
            const std::string value = argv[++i];
            if (option == "--config") configPath = value;
            else if (option == "--output") output = value;
            else if (option == "--mesh-size") meshSize = std::stod(value);
            else if (option == "--msh-version") mshVersion = std::stod(value);
            else throw std::invalid_argument(
                "Unknown rectangular duct OCC GEO option: " + option);
        }
        if (configPath.empty() || output.empty())
            throw std::invalid_argument(
                "rectangular-duct-occ-geo requires --config and --output");
        if (!std::isfinite(meshSize) || meshSize <= 0.0)
            throw std::invalid_argument("--mesh-size must be positive and finite");
        if (mshVersion != 2.2 && mshVersion != 4.1)
            throw std::invalid_argument("--msh-version must be 2.2 or 4.1");

        configPath = std::filesystem::absolute(configPath);
        output = std::filesystem::absolute(output);
        ValidateExternalOutput(output);
        const auto config = ReadConfig(configPath);
        const auto& p = config.parameters;
        ONEFLOW::ValidateRectangularDuctParameters(p);
        const double epsilon = std::min(1.0e-4, p.length * 1.0e-4);

        std::filesystem::create_directories(output.parent_path());
        std::ofstream geo(output);
        if (!geo) throw std::runtime_error(
            "Cannot open OCC GEO output: " + output.string());
        geo.precision(17);
        geo << "SetFactory(\"OpenCASCADE\");\n"
            << "Mesh.MeshSizeMin = " << meshSize << ";\n"
            << "Mesh.MeshSizeMax = " << meshSize << ";\n"
            << "Mesh.MshFileVersion = " << mshVersion << ";\n"
            << "Mesh.Binary = 0;\n"
            << "Box(1) = {0, " << -0.5 * p.width << ", "
            << -0.5 * p.height << ", " << p.length << ", "
            << p.width << ", " << p.height << "};\n"
            << "fluid[] = {1};\n"
            << "boundary[] = Abs(Boundary{ Volume{fluid[]}; });\n"
            << "inlet[] = Surface In BoundingBox{"
            << -epsilon << ", " << -p.width << ", " << -p.height << ", "
            << epsilon << ", " << p.width << ", " << p.height << "};\n"
            << "outlet[] = Surface In BoundingBox{"
            << p.length - epsilon << ", " << -p.width << ", "
            << -p.height << ", " << p.length + epsilon << ", "
            << p.width << ", " << p.height << "};\n"
            << "wall[] = boundary[]; wall[] -= inlet[]; wall[] -= outlet[];\n"
            << "Physical Surface(\"wall\", 1) = {wall[]};\n"
            << "Physical Surface(\"inflow\", 2) = {inlet[]};\n"
            << "Physical Surface(\"outflow\", 3) = {outlet[]};\n"
            << "Physical Volume(\"fluid_domain\", 1) = {fluid[]};\n";
        geo.close();
        if (!geo) throw std::runtime_error(
            "Failed writing OCC GEO output: " + output.string());
        std::cout << "PASS: rectangular duct OCC GEO " << output << '\n';
        return 0;
    }
    catch (const std::exception& error)
    {
        std::cerr << "rectangular duct OCC GEO generation failed: "
                  << error.what() << '\n';
        return 2;
    }
}
