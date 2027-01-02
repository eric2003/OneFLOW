#include "RectangularDiffuserGeometryCLI.h"

#include "GeometryHash.h"
#include "RectangularDiffuserGeometryConstructors.h"
#include "StlMeshIO.h"
#include "StlSurfaceTopology.h"

#include <nlohmann/json.hpp>

#include <algorithm>
#include <cmath>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <optional>
#include <iterator>
#include <set>
#include <stdexcept>
#include <string>
#include <vector>

namespace {
using Json = nlohmann::json;
using namespace ONEFLOW;

std::string ReadUnits(const std::filesystem::path& path)
{
    std::ifstream input(path);
    if (!input) throw std::runtime_error("Cannot open diffuser configuration: " + path.string());
    Json config;
    input >> config;
    const std::string units = config.value("units", std::string("m"));
    if (units != "m" && units != "mm" && units != "cm" && units != "in")
        throw std::invalid_argument("Diffuser units must be one of m, mm, cm, in");
    return units;
}

double ReadVolumeTolerance(const std::filesystem::path& path)
{
    std::ifstream input(path);
    if (!input) throw std::runtime_error("Cannot open diffuser configuration: " + path.string());
    Json config;
    input >> config;
    const double value = config.value("validation", Json::object())
        .value("relative_volume_tolerance", 0.01);
    if (!std::isfinite(value) || value <= 0.0)
        throw std::invalid_argument("Diffuser relative_volume_tolerance must be finite and positive");
    return value;
}

double ReadMeshSize(const std::filesystem::path& path, int argc, char** argv)
{
    std::optional<double> overrideValue;
    for (int i = 2; i < argc; ++i) {
        if (std::string(argv[i]) == "--mesh-size") {
            if (i + 1 >= argc)
                throw std::invalid_argument("Missing value for --mesh-size");
            overrideValue = std::stod(argv[++i]);
        }
    }
    double value = 0.005;
    if (overrideValue) {
        value = *overrideValue;
    } else {
        std::ifstream input(path);
        if (!input) throw std::runtime_error("Cannot open diffuser configuration: " + path.string());
        Json config;
        input >> config;
        value = config.at("discretization").value("mesh_size", 0.005);
    }
    if (!std::isfinite(value) || value <= 0.0)
        throw std::invalid_argument("Diffuser mesh_size must be finite and positive");
    return value;
}

RectangularDiffuserParameters ReadParameters(const std::filesystem::path& path)
{
    std::ifstream input(path);
    if (!input) throw std::runtime_error("Cannot open diffuser configuration: " + path.string());
    Json config;
    input >> config;
    if (config.value("schema", std::string{}) != "oneflow.rectangular-diffuser" ||
        config.value("version", 0) != 1 ||
        config.at("geometry").value("kind", std::string{}) != "straight_rectangular_diffuser" ||
        config.at("geometry").value("axis", std::string("x")) != "x" ||
        config.at("geometry").value("interpolation", std::string("linear")) != "linear")
        throw std::invalid_argument("Unsupported rectangular diffuser configuration contract");
    RectangularDiffuserParameters result;
    for (const auto& item : config.at("geometry").at("stations"))
    {
        RectangularDiffuserStation station;
        station.x = item.at("x").get<double>();
        station.yMin = item.at("y_min").get<double>();
        station.yMax = item.at("y_max").get<double>();
        station.zMin = item.at("z_min").get<double>();
        station.zMax = item.at("z_max").get<double>();
        station.divisionsToNext = item.value("divisions_to_next", 1);
        result.stations.push_back(station);
    }
    ValidateRectangularDiffuserParameters(result);
    return result;
}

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
    auto current = std::filesystem::current_path();
    for (auto root = current; !root.empty(); root = root.parent_path())
    {
        if (std::filesystem::is_directory(root / "grid") &&
            std::filesystem::is_directory(root / "codes"))
        {
            const auto target = std::filesystem::weakly_canonical(output.parent_path());
            const auto relative = target.lexically_relative(root);
            if (!relative.empty() && *relative.begin() != std::filesystem::path(".."))
                throw std::invalid_argument("Generated geometry must stay outside the source repository");
            return;
        }
        if (root.parent_path() == root) break;
    }
}
void WriteArtifacts(
    const std::filesystem::path& output,
    const RectangularDiffuserParameters& parameters,
    const std::string& units,
    const StlSurfaceSweepResult& swept)
{
    const auto topology = AnalyzeStlSurface(swept.mesh);
    if (!topology.IsClosedGenusZeroShell() ||
        !topology.HasConsistentOutwardOrientation() ||
        topology.signedVolume <= 0.0)
        throw std::runtime_error("C++ diffuser sweep failed closed-shell/orientation validation");

    std::filesystem::create_directories(output.parent_path());
    StlMeshWriter::WriteASCII(output.string(), swept.mesh);
    Json regions = {{"schema", "oneflow.stl-surface-regions"}, {"version", 1},
        {"closed_surface_file", output.filename().string()},
        {"closed_surface_sha256", Hash(output)}, {"regions", Json::object()}};
    Json patches = {{"schema", "oneflow.stl-surface-patches"}, {"version", 1},
        {"closed_surface_file", output.filename().string()},
        {"closed_surface_sha256", Hash(output)}, {"patches", Json::object()},
        {"physical_groups", {{"wall", {"wall_bottom", "wall_right", "wall_top", "wall_left"}},
                             {"inflow", {"inflow"}}, {"outflow", {"outflow"}}}}};
    const std::vector<std::string> wallNames = {
        "wall_bottom", "wall_right", "wall_top", "wall_left"};
    const std::size_t sideSegments = swept.mesh.triangles.size() >= 8
        ? (swept.mesh.triangles.size() - 8) / 8 : 0;
    Json counts = Json::object();
    for (const auto& name : {std::string("wall"), std::string("inflow"), std::string("outflow")})
    {
        StlMesh subset;
        subset.header = "OneFLOW rectangular diffuser " + name;
        for (std::size_t i = 0; i < swept.mesh.triangles.size(); ++i)
            if (swept.triangleRegions.at(i) == name)
                subset.triangles.push_back(swept.mesh.triangles[i]);
        const auto patchPath = output.parent_path() / (output.stem().string() + "." + name + ".stl");
        StlMeshWriter::WriteASCII(patchPath.string(), subset);
        regions["regions"][name] = {{"file", patchPath.filename().string()},
            {"triangle_count", subset.triangles.size()}, {"sha256", Hash(patchPath)}};
        counts[name] = subset.triangles.size();
    }
    WriteJson(output.parent_path() / "region_manifest.json", regions);

    // The shared sweep emits two triangles per profile edge per station
    // interval, followed by four centroid-fan triangles for each end cap.
    for (std::size_t edge = 0; edge < wallNames.size(); ++edge)
    {
        StlMesh subset;
        subset.header = "OneFLOW diffuser " + wallNames[edge];
        for (std::size_t segment = 0; segment < sideSegments; ++segment)
        {
            const std::size_t first = segment * 8 + edge * 2;
            subset.triangles.push_back(swept.mesh.triangles.at(first));
            subset.triangles.push_back(swept.mesh.triangles.at(first + 1));
        }
        const auto patchPath = output.parent_path() /
            (output.stem().string() + ".surface_patch." + wallNames[edge] + ".stl");
        StlMeshWriter::WriteASCII(patchPath.string(), subset);
        patches["patches"][wallNames[edge]] = {
            {"file", patchPath.filename().string()},
            {"triangle_count", subset.triangles.size()},
            {"sha256", Hash(patchPath)}, {"physical_region", "wall"}};
    }
    for (const auto& cap : {std::string("inflow"), std::string("outflow")})
    {
        StlMesh subset;
        subset.header = "OneFLOW diffuser " + cap;
        const std::size_t first = cap == "inflow" ? sideSegments * 8
            : sideSegments * 8 + 4;
        for (std::size_t i = 0; i < 4; ++i)
            subset.triangles.push_back(swept.mesh.triangles.at(first + i));
        const auto patchPath = output.parent_path() /
            (output.stem().string() + ".surface_patch." + cap + ".stl");
        StlMeshWriter::WriteASCII(patchPath.string(), subset);
        patches["patches"][cap] = {
            {"file", patchPath.filename().string()},
            {"triangle_count", subset.triangles.size()},
            {"sha256", Hash(patchPath)}, {"physical_region", cap}};
    }
    WriteJson(output.parent_path() / "surface_patch_manifest.json", patches);
    std::set<std::array<double, 3>> vertices;
    for (const auto& triangle : swept.mesh.triangles)
        for (const auto& point : triangle.vertices) vertices.insert(point);
    Json stationParameters = Json::array();
    for (const auto& station : parameters.stations)
        stationParameters.push_back({{"x", station.x}, {"y_min", station.yMin},
            {"y_max", station.yMax}, {"z_min", station.zMin}, {"z_max", station.zMax},
            {"divisions_to_next", station.divisionsToNext}});
    Json manifest = {{"schema", "oneflow.stl-geometry-manifest"}, {"version", 1},
        {"asset_id", "geometry.variable_section_duct.rectangular_straight_diffuser_generic"},
        {"geometry", "straight_rectangular_diffuser"},
        {"units", units}, {"parameters", {{"stations", stationParameters}, {"interpolation", "linear"}}},
        {"surface", {{"vertex_count", vertices.size()},
            {"triangle_count", swept.mesh.triangles.size()},
            {"watertight", topology.IsClosedTwoManifold()},
            {"signed_volume", topology.signedVolume}}},
        {"region_manifest", "region_manifest.json"},
        {"surface_patch_manifest", "surface_patch_manifest.json"},
        {"region_triangle_counts", counts},
        {"stl_file", output.filename().string()}, {"stl_sha256", Hash(output)},
        {"intended_gmsh_physical_groups", {{"surface", {"wall", "inflow", "outflow"}},
            {"volume", {"fluid_domain"}}}}};
    WriteJson(output.parent_path() / (output.stem().string() + ".geometry.json"), manifest);
}

std::pair<std::filesystem::path, std::filesystem::path> ParsePaths(
    int argc, char** argv, const std::string& command)
{
    std::filesystem::path config, output;
    for (int i = 2; i < argc; ++i)
    {
        const std::string option = argv[i];
        if (i + 1 >= argc) throw std::invalid_argument("Missing value for " + option);
        const std::string value = argv[++i];
        if (option == "--config") config = value;
        else if (option == "--output") output = value;
        else if (option == "--mesh-size") { /* parsed by ReadMeshSize */ }
        else throw std::invalid_argument("Unknown " + command + " option: " + option);
    }
    if (config.empty() || output.empty())
        throw std::invalid_argument(command + " requires --config and --output");
    return {config, output};
}
} // namespace

void ValidateRectangularDiffuserConfiguration(const std::string& configPath, double meshSize)
{
    const std::filesystem::path path(configPath);
    // Reuse the exact parameter and validation contract consumed by both
    // native geometry commands; preflight must not maintain a second schema.
    (void)ReadParameters(path);
    (void)ReadUnits(path);
    (void)ReadVolumeTolerance(path);
    if (!std::isfinite(meshSize) || meshSize <= 0.0)
        throw std::invalid_argument("Diffuser mesh_size must be finite and positive");
}

int RunRectangularDiffuserCommand(int argc, char** argv)
{
    try {
        const auto [config, output] = ParsePaths(argc, argv, "rectangular-diffuser");
        const auto target = std::filesystem::absolute(output);
        CheckOutputOutsideSource(target);
        const auto parameters = ReadParameters(config);
        const auto result = BuildRectangularDiffuserSurface(parameters);
        const double expectedVolume = ComputeRectangularDiffuserAnalyticVolume(parameters);
        const double volumeTolerance = std::max(1.0e-12, expectedVolume * ReadVolumeTolerance(config));
        const auto topology = AnalyzeStlSurface(result.mesh);
        if (std::abs(topology.signedVolume - expectedVolume) > volumeTolerance)
            throw std::runtime_error("C++ diffuser mesh volume differs from its analytic station integral");
        WriteArtifacts(target, parameters, ReadUnits(config), result);
        std::cout << "PASS: rectangular diffuser STL " << target << " ("
                  << result.mesh.triangles.size() << " triangles, volume "
                  << topology.signedVolume << ")\n";
        return 0;
    } catch (const std::exception& error) {
        std::cerr << "rectangular diffuser generation failed: " << error.what() << '\n';
        return 2;
    }
}

int RunRectangularDiffuserOccGeoCommand(int argc, char** argv)
{
    try {
        const auto [config, output] = ParsePaths(argc, argv, "rectangular-diffuser-occ-geo");
        const auto parameters = ReadParameters(config);
        const double meshSize = ReadMeshSize(config, argc, argv);
        const auto target = std::filesystem::absolute(output);
        CheckOutputOutsideSource(target);
        std::filesystem::create_directories(target.parent_path());
        std::ofstream geo(target);
        if (!geo) throw std::runtime_error("Cannot write OCC GEO: " + target.string());
        geo.precision(17);
        geo << "SetFactory(\"OpenCASCADE\");\n"
            << "Mesh.MeshSizeMin = " << meshSize << ";\n"
            << "Mesh.MeshSizeMax = " << meshSize << ";\n";
        std::vector<int> loops;
        int pointTag = 1, curveTag = 1, loopTag = 1001;
        const auto sampledStations = InterpolateRectangularDiffuserStations(parameters);
        double minY = sampledStations.front().yMin;
        double maxY = sampledStations.front().yMax;
        double minZ = sampledStations.front().zMin;
        double maxZ = sampledStations.front().zMax;
        for (const auto& station : sampledStations)
        {
            minY = std::min(minY, station.yMin);
            maxY = std::max(maxY, station.yMax);
            minZ = std::min(minZ, station.zMin);
            maxZ = std::max(maxZ, station.zMax);
        }
        const double xEpsilon = std::max(1.0e-8,
            (sampledStations.back().x - sampledStations.front().x) * 1.0e-6);
        const double clearance = std::max(xEpsilon,
            std::max(maxY - minY, maxZ - minZ) * 1.0e-5);
        for (const auto& station : sampledStations) {
            const double y[4] = {station.yMin, station.yMax, station.yMax, station.yMin};
            const double z[4] = {station.zMin, station.zMin, station.zMax, station.zMax};
            int points[4];
            for (int i = 0; i < 4; ++i, ++pointTag) {
                points[i] = pointTag;
                geo << "Point(" << pointTag << ") = {" << station.x << ", "
                    << y[i] << ", " << z[i] << ", " << meshSize << "};\n";
            }
            int curves[4];
            for (int i = 0; i < 4; ++i, ++curveTag) {
                curves[i] = curveTag;
                geo << "Line(" << curveTag << ") = {" << points[i] << ", "
                    << points[(i + 1) % 4] << "};\n";
            }
            geo << "Curve Loop(" << loopTag << ") = {" << curves[0] << ", "
                << curves[1] << ", " << curves[2] << ", " << curves[3] << "};\n";
            loops.push_back(loopTag++);
        }
        geo << "ThruSections(1) = {";
        for (std::size_t i = 0; i < loops.size(); ++i)
            geo << (i ? ", " : "") << loops[i];
        geo << "};\nfluid[] = {1};\nboundary[] = Abs(Boundary{ Volume{fluid[]}; });\n"
            << "inlet[] = Surface In BoundingBox{"
            << sampledStations.front().x - xEpsilon << ", " << minY - clearance
            << ", " << minZ - clearance << ", "
            << sampledStations.front().x + xEpsilon << ", " << maxY + clearance
            << ", " << maxZ + clearance << "};\n"
            << "outlet[] = Surface In BoundingBox{"
            << sampledStations.back().x - xEpsilon << ", " << minY - clearance
            << ", " << minZ - clearance << ", "
            << sampledStations.back().x + xEpsilon << ", " << maxY + clearance
            << ", " << maxZ + clearance << "};\n"
            << "wall[] = boundary[]; wall[] -= inlet[]; wall[] -= outlet[];\n"
            << "Physical Surface(\"wall\", 1) = {wall[]};\n"
            << "Physical Surface(\"inflow\", 2) = {inlet[]};\n"
            << "Physical Surface(\"outflow\", 3) = {outlet[]};\n"
            << "Physical Volume(\"fluid_domain\", 1) = {fluid[]};\n";
        return 0;
    } catch (const std::exception& error) {
        std::cerr << "rectangular diffuser OCC GEO generation failed: " << error.what() << '\n';
        return 2;
    }
}
