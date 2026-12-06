#include "VariableSectionPipeGeometryCLI.h"

#include "GeometryHash.h"
#include "PipeGeometryConstructors.h"
#include "StlMeshIO.h"
#include "StlSurfaceTopology.h"

#include <nlohmann/json.hpp>

#include <algorithm>
#include <cmath>
#include <filesystem>
#include <fstream>
#include <iterator>
#include <iostream>
#include <stdexcept>
#include <string>
#include <vector>

namespace {
using Json = nlohmann::json;
using namespace ONEFLOW;

std::string ReadBytes(const std::filesystem::path& path)
{
    std::ifstream input(path, std::ios::binary);
    if (!input) throw std::runtime_error("Cannot read artifact: " + path.string());
    return {std::istreambuf_iterator<char>(input), std::istreambuf_iterator<char>()};
}

std::string Hash(const std::filesystem::path& path)
{
    return ComputeSha256(ReadBytes(path));
}

void WriteJson(const std::filesystem::path& path, const Json& value)
{
    std::ofstream output(path);
    if (!output) throw std::runtime_error("Cannot write " + path.string());
    output << value.dump(2) << '\n';
    if (!output) throw std::runtime_error("Failed writing " + path.string());
}

void CheckOutputOutsideSource(const std::filesystem::path& output)
{
    for (auto root = std::filesystem::current_path(); !root.empty(); root = root.parent_path())
    {
        if (std::filesystem::is_directory(root / "grid") &&
            std::filesystem::is_directory(root / "codes"))
        {
            const auto target = std::filesystem::weakly_canonical(output.parent_path());
            const auto relative = target.lexically_relative(root);
            if (!relative.empty() && *relative.begin() != std::filesystem::path(".."))
                throw std::invalid_argument("Output must be outside the source working tree");
            return;
        }
        if (root == root.root_path()) break;
    }
}

std::pair<std::filesystem::path, std::filesystem::path> ParsePaths(
    int argc, char** argv)
{
    std::filesystem::path config, output;
    for (int i = 2; i < argc; ++i)
    {
        const std::string option = argv[i];
        if (i + 1 >= argc) throw std::invalid_argument("Missing value for " + option);
        const std::string value = argv[++i];
        if (option == "--config") config = value;
        else if (option == "--output") output = value;
        else throw std::invalid_argument("Unknown variable-section-pipe option: " + option);
    }
    if (config.empty() || output.empty())
        throw std::invalid_argument("variable-section-pipe requires --config and --output");
    return {config, output};
}

std::pair<VariableSectionPipeParameters, std::string> ReadParameters(
    const std::filesystem::path& path)
{
    std::ifstream input(path);
    if (!input) throw std::runtime_error("Cannot open pipe configuration: " + path.string());
    Json config;
    input >> config;
    if (config.value("schema", std::string{}) != "oneflow.variable-section-pipe" ||
        config.value("version", 0) != 1 ||
        config.at("geometry").value("kind", std::string{}) != "variable_section_pipe" ||
        config.at("geometry").value("axis", std::string("x")) != "x" ||
        config.at("geometry").value("interpolation", std::string("linear")) != "linear" ||
        config.at("geometry").value("cross_section", std::string("circular")) != "circular")
        throw std::invalid_argument("Unsupported variable-section-pipe configuration contract");

    const std::string units = config.value("units", std::string("m"));
    if (units != "m" && units != "mm" && units != "cm" && units != "in")
        throw std::invalid_argument("Pipe units must be one of m, mm, cm, in");

    VariableSectionPipeParameters parameters;
    parameters.circumferentialDivisions = config.at("discretization")
        .value("circumferential_divisions", 48);
    for (const auto& item : config.at("geometry").at("stations"))
    {
        VariableSectionPipeStation station;
        station.x = item.at("x").get<double>();
        station.radius = item.at("radius").get<double>();
        station.divisionsToNext = item.value("divisions_to_next", 1);
        parameters.stations.push_back(station);
    }
    ValidateVariableSectionPipeParameters(parameters);
    return {parameters, units};
}

void WriteArtifacts(
    const std::filesystem::path& output,
    const VariableSectionPipeParameters& parameters,
    const std::string& units,
    const StlSurfaceSweepResult& swept)
{
    const auto topology = AnalyzeStlSurface(swept.mesh);
    const double analyticVolume = ComputeVariableSectionPipeAnalyticVolume(parameters);
    // The shared sweep triangulates a regular polygonal approximation of
    // each circular section. Compare against that exact faceted volume while
    // retaining the analytic circular volume in the geometry manifest.
    const double pi = 3.14159265358979323846;
    const double sides = static_cast<double>(parameters.circumferentialDivisions);
    const double polygonAreaRatio = sides * std::sin(2.0 * pi / sides) / (2.0 * pi);
    const double facetedVolume = analyticVolume * polygonAreaRatio;
    if (!topology.IsClosedGenusZeroShell() ||
        !topology.HasConsistentOutwardOrientation() ||
        topology.signedVolume <= 0.0 ||
        std::abs(topology.signedVolume - facetedVolume) >
            std::max(1.0e-12, facetedVolume * 1.0e-8))
        throw std::runtime_error(
            "Variable-section pipe failed closed-shell, orientation, or analytic-volume validation");

    std::filesystem::create_directories(output.parent_path());
    StlMeshWriter::WriteASCII(output.string(), swept.mesh);
    Json regions = {{"schema", "oneflow.stl-surface-regions"}, {"version", 1},
        {"closed_surface_file", output.filename().string()},
        {"closed_surface_sha256", Hash(output)}, {"regions", Json::object()}};
    Json counts = Json::object();
    for (const auto& name : {std::string("wall"), std::string("inflow"), std::string("outflow")})
    {
        StlMesh subset;
        subset.header = "OneFLOW variable-section pipe " + name;
        for (std::size_t i = 0; i < swept.mesh.triangles.size(); ++i)
            if (swept.triangleRegions.at(i) == name)
                subset.triangles.push_back(swept.mesh.triangles[i]);
        const auto regionPath = output.parent_path() /
            (output.stem().string() + "." + name + ".stl");
        StlMeshWriter::WriteASCII(regionPath.string(), subset);
        regions["regions"][name] = {{"file", regionPath.filename().string()},
            {"triangle_count", subset.triangles.size()}, {"sha256", Hash(regionPath)}};
        counts[name] = subset.triangles.size();
    }
    WriteJson(output.parent_path() / "region_manifest.json", regions);

    Json stationValues = Json::array();
    for (const auto& station : parameters.stations)
        stationValues.push_back({{"x", station.x}, {"radius", station.radius},
            {"divisions_to_next", station.divisionsToNext}});
    Json manifest = {{"schema", "oneflow.stl-geometry-manifest"}, {"version", 1},
        {"asset_id", "geometry.variable_section_pipe.circular"},
        {"geometry", "variable_section_pipe"}, {"units", units},
        {"parameters", {{"stations", stationValues},
            {"cross_section", "circular"}, {"interpolation", "linear"},
            {"circumferential_divisions", parameters.circumferentialDivisions}}},
        {"surface", {{"triangle_count", swept.mesh.triangles.size()},
            {"watertight", topology.IsClosedTwoManifold()},
            {"signed_volume", topology.signedVolume},
            {"analytic_volume", analyticVolume}}},
        {"region_manifest", "region_manifest.json"},
        {"region_triangle_counts", counts},
        {"stl_file", output.filename().string()}, {"stl_sha256", Hash(output)},
        {"intended_gmsh_physical_groups", {{"surface", {"wall", "inflow", "outflow"}},
            {"volume", {"fluid_domain"}}}}};
    WriteJson(output.parent_path() / (output.stem().string() + ".geometry.json"), manifest);
}
} // namespace

int RunVariableSectionPipeCommand(int argc, char** argv)
{
    try
    {
        const auto [config, output] = ParsePaths(argc, argv);
        const auto target = std::filesystem::absolute(output);
        CheckOutputOutsideSource(target);
        const auto [parameters, units] = ReadParameters(config);
        const auto swept = BuildVariableSectionPipeSurface(parameters);
        WriteArtifacts(target, parameters, units, swept);
        std::cout << "PASS: variable-section pipe STL " << target << " ("
                  << swept.mesh.triangles.size() << " triangles, volume "
                  << ComputeVariableSectionPipeAnalyticVolume(parameters) << ")\n";
        return 0;
    }
    catch (const std::exception& error)
    {
        std::cerr << "variable-section pipe generation failed: " << error.what() << '\n';
        return 2;
    }
}
