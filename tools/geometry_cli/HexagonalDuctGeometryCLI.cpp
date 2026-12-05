#include "HexagonalDuctGeometryCLI.h"

#include "GeometryHash.h"
#include "HexagonalDuctGeometryConstructors.h"
#include "StlMeshIO.h"
#include "StlSurfaceTopology.h"

#include <nlohmann/json.hpp>

#include <algorithm>
#include <array>
#include <cmath>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <iterator>
#include <set>
#include <stdexcept>
#include <string>

namespace {
using Json = nlohmann::json;

struct LoadedConfig
{
    ONEFLOW::HexagonalDuctParameters parameters;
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
        "Cannot open hexagonal duct stage configuration: " + path.string());
    Json document;
    input >> document;
    if (document.value("schema", std::string{}) != "oneflow.mesh-stage-case" ||
        document.value("id", std::string{}) != "straight_duct_hexagonal_duct")
        throw std::invalid_argument(
            "Configuration is not the Straight Hexagonal Duct stage.json");

    const Json& generator = document.at("generator");
    const Json& values = generator.at("parameters");
    LoadedConfig config;
    config.parameters.length = values.at("length").get<double>();
    config.parameters.acrossFlats = values.at("across_flats").get<double>();
    config.parameters.axialDivisions = values.at("axial_divisions").get<int>();
    config.units = generator.value("units", std::string("m"));
    config.parameterDocument = values;
    if (config.units != "m" && config.units != "mm" &&
        config.units != "cm" && config.units != "in")
        throw std::invalid_argument(
            "Hexagonal duct units must be one of m, mm, cm, in");
    ONEFLOW::ValidateHexagonalDuctParameters(config.parameters);
    return config;
}

std::string ReadBytes(const std::filesystem::path& path)
{
    std::ifstream input(path, std::ios::binary);
    if (!input) throw std::runtime_error(
        "Cannot read generated geometry artifact: " + path.string());
    return std::string(std::istreambuf_iterator<char>(input),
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
            "Unknown hexagonal duct option: " + option);
    }
    if (configPath.empty() || output.empty())
        throw std::invalid_argument(
            "hexagonal-duct requires --config and --output");
    return output;
}

void WriteArtifacts(
    const std::filesystem::path& output,
    const LoadedConfig& config,
    const ONEFLOW::StlSurfaceSweepResult& swept)
{
    const auto topology = ONEFLOW::AnalyzeStlSurface(swept.mesh);
    const double expectedVolume = config.parameters.length *
        std::sqrt(3.0) * config.parameters.acrossFlats *
        config.parameters.acrossFlats / 2.0;
    const double tolerance = std::max(1.0e-12, expectedVolume * 1.0e-10);
    if (!topology.IsClosedGenusZeroShell() ||
        !topology.HasConsistentOutwardOrientation() ||
        std::abs(topology.signedVolume - expectedVolume) > tolerance)
        throw std::runtime_error(
            "C++ hexagonal duct sweep failed closed-shell/orientation/analytic-volume validation");

    std::filesystem::create_directories(output.parent_path());
    ONEFLOW::StlMeshWriter::WriteASCII(output.string(), swept.mesh);
    Json regions = {
        {"schema", "oneflow.stl-surface-regions"},
        {"version", 1},
        {"closed_surface_file", output.filename().string()},
        {"closed_surface_sha256", HashFile(output)},
        {"regions", Json::object()}
    };
    Json counts = Json::object();
    for (const std::string name : {"wall", "inflow", "outflow"})
    {
        ONEFLOW::StlMesh patch;
        patch.header = "OneFLOW hexagonal duct " + name;
        for (std::size_t i = 0; i < swept.mesh.triangles.size(); ++i)
            if (swept.triangleRegions.at(i) == name)
                patch.triangles.push_back(swept.mesh.triangles[i]);
        const auto patchPath = output.parent_path() /
            (output.stem().string() + "." + name + ".stl");
        ONEFLOW::StlMeshWriter::WriteASCII(patchPath.string(), patch);
        regions["regions"][name] = {
            {"file", patchPath.filename().string()},
            {"triangle_count", patch.triangles.size()},
            {"sha256", HashFile(patchPath)}
        };
        counts[name] = patch.triangles.size();
    }
    const auto regionPath = output.parent_path() / "region_manifest.json";
    WriteJson(regionPath, regions);

    std::set<std::array<double, 3>> vertices;
    for (const auto& triangle : swept.mesh.triangles)
        for (const auto& point : triangle.vertices)
            vertices.insert(point);
    Json parameters = config.parameterDocument;
    parameters["units"] = config.units;
    const Json definition = {
        {"kind", "straight_regular_hexagonal_duct"},
        {"units", config.units},
        {"parameters", parameters}
    };
    std::filesystem::path sourcePath(__FILE__);
    if (sourcePath.is_relative())
        sourcePath = std::filesystem::current_path() / sourcePath;
    std::string sourceHash;
    if (std::filesystem::is_regular_file(sourcePath))
        sourceHash = HashFile(sourcePath);
    const Json manifest = {
        {"schema", "oneflow.stl-geometry-manifest"},
        {"version", 1},
        {"asset_id", "geometry.straight_duct.hexagonal_duct"},
        {"geometry", "straight_hexagonal_duct"},
        {"units", config.units},
        {"parameters", parameters},
        {"definition", definition},
        {"definition_sha256", ONEFLOW::ComputeSha256(definition.dump())},
        {"generator", {
            {"name", "oneflow_hexagonal_duct_geometry"},
            {"version", "1.0"},
            {"source", "HexagonalDuctGeometryCLI.cpp"},
            {"source_sha256", sourceHash}
        }},
        {"surface", {
            {"vertex_count", vertices.size()},
            {"triangle_count", swept.mesh.triangles.size()},
            {"watertight", topology.IsClosedTwoManifold()},
            {"signed_volume", topology.signedVolume}
        }},
        {"region_manifest", regionPath.filename().string()},
        {"region_triangle_counts", counts},
        {"stl_file", output.filename().string()},
        {"stl_sha256", HashFile(output)},
        {"intended_gmsh_physical_groups", {
            {"surface", {"wall", "inflow", "outflow"}},
            {"volume", {"fluid_domain"}}
        }},
        {"notes",
            "A regular hexagonal cross-section swept along the X axis; "
            "inlet/outlet caps close the fluid shell and are not solid walls."}
    };
    auto manifestPath = output;
    manifestPath.replace_extension(".geometry.json");
    WriteJson(manifestPath, manifest);
}
} // namespace

int RunHexagonalDuctCommand(int argc, char** argv)
{
    try
    {
        std::filesystem::path configPath;
        auto output = ParseConfigAndOutput(argc, argv, configPath);
        configPath = std::filesystem::absolute(configPath);
        output = std::filesystem::absolute(output);
        ValidateExternalOutput(output);
        const auto config = ReadConfig(configPath);
        const auto swept = ONEFLOW::BuildHexagonalDuctSurface(config.parameters);
        WriteArtifacts(output, config, swept);
        std::cout << "PASS: hexagonal duct STL " << output
                  << " (" << swept.mesh.triangles.size() << " triangles)\n";
        return 0;
    }
    catch (const std::exception& error)
    {
        std::cerr << "hexagonal duct generation failed: "
                  << error.what() << '\n';
        return 2;
    }
}

int RunHexagonalDuctOccGeoCommand(int argc, char** argv)
{
    try
    {
        std::filesystem::path configPath, output;
        double meshSize = 0.25, mshVersion = 4.1;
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
                "Unknown hexagonal duct OCC GEO option: " + option);
        }
        if (configPath.empty() || output.empty())
            throw std::invalid_argument(
                "hexagonal-duct-occ-geo requires --config and --output");
        if (!std::isfinite(meshSize) || meshSize <= 0.0)
            throw std::invalid_argument("--mesh-size must be positive and finite");
        if (mshVersion != 2.2 && mshVersion != 4.1)
            throw std::invalid_argument("--msh-version must be 2.2 or 4.1");
        configPath = std::filesystem::absolute(configPath);
        output = std::filesystem::absolute(output);
        ValidateExternalOutput(output);
        const auto config = ReadConfig(configPath);
        const auto& p = config.parameters;
        const double radius = p.acrossFlats / std::sqrt(3.0);
        const double epsilon = std::min(1.0e-4, p.length * 1.0e-4);
        std::filesystem::create_directories(output.parent_path());
        std::ofstream geo(output);
        if (!geo) throw std::runtime_error(
            "Cannot open hexagonal duct OCC GEO output: " + output.string());
        geo << std::setprecision(17)
            << "SetFactory(\"OpenCASCADE\");\n"
            << "Mesh.MeshSizeMin = " << meshSize << ";\n"
            << "Mesh.MeshSizeMax = " << meshSize << ";\n"
            << "Mesh.MshFileVersion = " << mshVersion << ";\n"
            << "Mesh.Binary = 0;\n";
        for (int i = 0; i < 6; ++i)
        {
            const double angle = 3.14159265358979323846 *
                static_cast<double>(i) / 3.0;
            geo << "Point(" << i + 1 << ") = {0, "
                << radius * std::cos(angle) << ", "
                << radius * std::sin(angle) << ", " << meshSize << "};\n";
        }
        for (int i = 0; i < 6; ++i)
            geo << "Line(" << i + 1 << ") = {" << i + 1 << ", "
                << ((i + 1) % 6) + 1 << "};\n";
        geo << "Curve Loop(1) = {1,2,3,4,5,6};\n"
            << "Plane Surface(1) = {1};\n"
            << "extruded[] = Extrude {" << p.length
            << ",0,0} { Surface{1}; };\n"
            << "fluid[] = {extruded[1]};\n"
            << "boundary[] = Abs(Boundary{Volume{fluid[]};});\n"
            << "inlet[] = Surface In BoundingBox {-" << epsilon
            << "," << -1.1 * radius << "," << -1.1 * radius << "," << epsilon
            << "," << 1.1 * radius << "," << 1.1 * radius << "};\n"
            << "outlet[] = Surface In BoundingBox {" << p.length - epsilon
            << "," << -1.1 * radius << "," << -1.1 * radius << ","
            << p.length + epsilon << "," << 1.1 * radius << "," << 1.1 * radius << "};\n"
            << "wall[] = boundary[]; wall[] -= inlet[]; wall[] -= outlet[];\n"
            << "Physical Surface(\"wall\",1) = {wall[]};\n"
            << "Physical Surface(\"inflow\",2) = {inlet[]};\n"
            << "Physical Surface(\"outflow\",3) = {outlet[]};\n"
            << "Physical Volume(\"fluid_domain\",1) = {fluid[]};\n";
        geo.close();
        if (!geo) throw std::runtime_error(
            "Failed writing hexagonal duct OCC GEO description");
        std::cout << "PASS: wrote inspectable hexagonal duct OCC GEO "
                  << output << '\n';
        return 0;
    }
    catch (const std::exception& error)
    {
        std::cerr << "hexagonal duct OCC GEO generation failed: "
                  << error.what() << '\n';
        return 2;
    }
}
