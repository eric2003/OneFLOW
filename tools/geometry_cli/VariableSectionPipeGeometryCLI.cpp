#include "VariableSectionPipeGeometryCLI.h"

#include "GeometryHash.h"
#include "PipeGeometryConstructors.h"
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

void WriteArtifacts(
    const std::filesystem::path& output,
    const VariableSectionPipeParameters& p,
    const std::string& units,
    const StlSurfaceSweepResult& swept)
{
    const auto topology = AnalyzeStlSurface(swept.mesh);
    const double analyticVolume = ComputeVariableSectionPipeAnalyticVolume(p);
    const double relativeVolumeError =
        std::abs(topology.signedVolume - analyticVolume) / analyticVolume;
    if (!topology.IsClosedGenusZeroShell() ||
        !topology.HasConsistentOutwardOrientation() ||
        topology.signedVolume <= 0.0 || relativeVolumeError > 0.01)
        throw std::runtime_error(
            "C++ cosine-profile pipe failed closed-shell, orientation, or 1% analytic-volume validation");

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

    Json parameters = {
        {"inlet_diameter", p.inletDiameter}, {"outlet_diameter", p.outletDiameter},
        {"inlet_length", p.inletLength}, {"diffuser_length", p.diffuserLength},
        {"outlet_length", p.outletLength}, {"inlet_divisions", p.inletDivisions},
        {"diffuser_divisions", p.diffuserDivisions},
        {"outlet_divisions", p.outletDivisions},
        {"circumferential_divisions", p.circumferentialDivisions}};
    std::set<std::array<double, 3>> vertices;
    for (const auto& triangle : swept.mesh.triangles)
        for (const auto& point : triangle.vertices) vertices.insert(point);
    Json manifest = {{"schema", "oneflow.stl-geometry-manifest"}, {"version", 1},
        {"asset_id", "geometry.variable_section_duct.straight_circular_diffuser"},
        {"geometry", "straight_circular_diffuser_cosine_profile"},
        {"units", units}, {"parameters", parameters},
        {"definition", {{"kind", "straight_circular_diffuser_cosine_profile"},
            {"units", units}, {"parameters", parameters}}},
        {"surface", {{"vertex_count", vertices.size()},
            {"triangle_count", swept.mesh.triangles.size()},
            {"watertight", topology.IsClosedTwoManifold()},
            {"signed_volume", topology.signedVolume},
            {"analytic_volume", analyticVolume},
            {"relative_volume_error", relativeVolumeError}}},
        {"region_manifest", "region_manifest.json"},
        {"region_triangle_counts", counts},
        {"stl_file", output.filename().string()}, {"stl_sha256", Hash(output)},
        {"intended_gmsh_physical_groups", {{"surface", {"wall", "inflow", "outflow"}},
            {"volume", {"fluid_domain"}}}},
        {"notes", "Cosine radius interpolation; end caps are inflow/outflow boundary patches, not solid walls."}};
    WriteJson(output.parent_path() / (output.stem().string() + ".geometry.json"), manifest);
}

} // namespace

int RunVariableSectionPipeCommand(int argc, char** argv)
{
    try
    {
        VariableSectionPipeParameters parameters;
        std::filesystem::path output;
        std::string units = "m";
        for (int i = 2; i < argc; ++i)
        {
            const std::string option = argv[i];
            if (i + 1 >= argc) throw std::invalid_argument("Missing value for " + option);
            const std::string value = argv[++i];
            if (option == "--output") output = value;
            else if (option == "--units") units = value;
            else if (option == "--inlet-diameter") parameters.inletDiameter = std::stod(value);
            else if (option == "--outlet-diameter") parameters.outletDiameter = std::stod(value);
            else if (option == "--inlet-length") parameters.inletLength = std::stod(value);
            else if (option == "--diffuser-length") parameters.diffuserLength = std::stod(value);
            else if (option == "--outlet-length") parameters.outletLength = std::stod(value);
            else if (option == "--inlet-divisions") parameters.inletDivisions = std::stoi(value);
            else if (option == "--diffuser-divisions") parameters.diffuserDivisions = std::stoi(value);
            else if (option == "--outlet-divisions") parameters.outletDivisions = std::stoi(value);
            else if (option == "--circumferential-divisions") parameters.circumferentialDivisions = std::stoi(value);
            else throw std::invalid_argument("Unknown variable-section-pipe option: " + option);
        }
        if (output.empty())
            throw std::invalid_argument("variable-section-pipe requires --output");
        if (output.extension() != ".stl")
            throw std::invalid_argument("variable-section-pipe output must use .stl");
        if (units != "m" && units != "mm" && units != "cm" && units != "in")
            throw std::invalid_argument("Pipe units must be one of m, mm, cm, in");

        ValidateVariableSectionPipeParameters(parameters);
        const auto target = std::filesystem::absolute(output);
        CheckOutputOutsideSource(target);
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
