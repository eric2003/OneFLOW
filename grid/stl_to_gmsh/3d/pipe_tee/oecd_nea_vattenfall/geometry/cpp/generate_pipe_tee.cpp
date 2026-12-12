// Native C++17/20 OECD/NEA-Vattenfall T-junction surface pipeline.
// Gmsh creates the OCC surface mesh; OneFLOW C++ reads, validates and exports it.
#include "GmshMeshReader.h"
#include "GeometryHash.h"
#include "TjunctionSurfaceExporter.h"

#include <nlohmann/json.hpp>

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdlib>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <iterator>
#include <map>
#include <stdexcept>
#include <string>
#include <vector>
#ifdef _WIN32
#include <process.h>
#endif

namespace {
using Json = nlohmann::json;
using Point = std::array<double, 3>;
using Triangle = std::array<Point, 3>;
using Faces = std::vector<Triangle>;

std::string quote(const std::string& value) {
#ifdef _WIN32
  std::string out = "\"";
  for (char ch : value) {
    if (ch == '"') out += "\\\"";
    else out += ch;
  }
  out += "\"";
  return out;
#else
  std::string out = "'";
  for (char ch : value) {
    if (ch == '\'') out += "'\\''";
    else out += ch;
  }
  return out;
#endif
}

std::string value(int& i, int argc, char** argv) {
  if (i + 1 >= argc) throw std::invalid_argument("missing value after " + std::string(argv[i]));
  return argv[++i];
}

int run_program(const std::string& executable, const std::vector<std::string>& arguments) {
#ifdef _WIN32
  std::vector<const char*> argv;
  argv.reserve(arguments.size() + 2);
  argv.push_back(executable.c_str());
  for (const auto& argument : arguments) argv.push_back(argument.c_str());
  argv.push_back(nullptr);
  return _spawnv(_P_WAIT, executable.c_str(), argv.data());
#else
  std::string command = quote(executable);
  for (const auto& argument : arguments) command += " " + quote(argument);
  return std::system(command.c_str());
#endif
}

std::string read_bytes(const std::filesystem::path& path) {
  std::ifstream input(path, std::ios::binary);
  if (!input) throw std::runtime_error("cannot read file: " + path.string());
  std::string bytes(std::istreambuf_iterator<char>(input), std::istreambuf_iterator<char>());
  if (input.bad()) throw std::runtime_error("failed reading file: " + path.string());
  return bytes;
}

std::string sha256_file(const std::filesystem::path& path) {
  return ONEFLOW::ComputeSha256(read_bytes(path));
}

std::filesystem::path repository_root() {
  auto current = std::filesystem::weakly_canonical(std::filesystem::current_path());
  for (auto candidate = current; !candidate.empty();) {
    if (std::filesystem::exists(candidate / ".git")
        && std::filesystem::exists(candidate / "grid")) return candidate;
    const auto parent = candidate.parent_path();
    if (parent == candidate) break;
    candidate = parent;
  }
  throw std::runtime_error("cannot locate OneFLOW repository root from current directory");
}

double norm(const Point& v) {
  return std::sqrt(v[0]*v[0] + v[1]*v[1] + v[2]*v[2]);
}

Point subtract(const Point& a, const Point& b) {
  return {a[0]-b[0], a[1]-b[1], a[2]-b[2]};
}

Point cross(const Point& a, const Point& b) {
  return {a[1]*b[2]-a[2]*b[1], a[2]*b[0]-a[0]*b[2], a[0]*b[1]-a[1]*b[0]};
}

Faces physical_surface_faces(const ONEFLOW::GmshMesh& mesh) {
  const std::map<std::string, int> required{
      {"wall", 0}, {"main_inflow", 0}, {"branch_inflow", 0}, {"outflow", 0}};
  std::map<std::string, long long> physical_tags;
  for (const auto& [key, name] : mesh.physicalNames) {
    if (key.first == 2 && required.count(name)) physical_tags[name] = key.second;
  }
  for (const auto& [name, unused] : required) {
    (void)unused;
    if (!physical_tags.count(name))
      throw std::runtime_error("MSH2 is missing Physical Surface '" + name + "'");
  }

  std::map<std::string, Faces> groups;
  for (const auto& [name, unused] : required) {
    (void)unused;
    groups.emplace(name, Faces{});
  }
  for (const auto& element : mesh.elements) {
    if (element.entityDimension != 2 || element.type != 2) continue;
    const auto association = mesh.entityPhysicalTags.find({2, element.entityTag});
    if (association == mesh.entityPhysicalTags.end()) continue;
    for (const auto& [name, physicalTag] : physical_tags) {
      if (std::find(association->second.begin(), association->second.end(), physicalTag)
          == association->second.end()) continue;
      if (element.nodeTags.size() != 3)
        throw std::runtime_error("Physical Surface '" + name + "' contains a non-TRI_3 element");
      Triangle face{};
      for (std::size_t corner = 0; corner < 3; ++corner) {
        const auto node = mesh.nodeTagToIndex.find(element.nodeTags[corner]);
        if (node == mesh.nodeTagToIndex.end())
          throw std::runtime_error("MSH2 surface element references an unknown node");
        face[corner] = mesh.nodes.at(node->second).coordinates;
      }
      groups[name].push_back(face);
    }
  }
  for (const auto& [name, faces] : groups) {
    if (faces.empty()) throw std::runtime_error("Physical Surface '" + name + "' is empty");
  }

  // The output is a stable, name-keyed physical-group map encoded as a flat
  // JSON object. Returning through this helper keeps all geometry validation
  // and exporter code independent of Gmsh's sparse source tags.
  Json encoded = Json::object();
  for (const auto& [name, faces] : groups) {
    encoded[name] = Json::array();
    for (const auto& face : faces) {
      Json triangle = Json::array();
      for (const auto& point : face) triangle.push_back(point);
      encoded[name].push_back(std::move(triangle));
    }
  }
  // This helper is intentionally not used for conversion; kept out of the
  // runtime path to avoid a second representation of the source mesh.
  (void)encoded;
  // Rebuild in the caller's required type.
  static thread_local std::map<std::string, Faces> result;
  result = std::move(groups);
  return result.at("wall");
}

struct SurfaceData {
  std::map<std::string, Faces> groups;
  std::size_t nodeCount{0};
};

SurfaceData read_surface(const std::filesystem::path& mshPath) {
  const auto mesh = ONEFLOW::ReadGmsh22AsciiMesh(read_bytes(mshPath));
  SurfaceData data;
  data.nodeCount = mesh.nodes.size();
  std::map<std::string, long long> physicalTags;
  for (const auto& [key, name] : mesh.physicalNames) {
    if (key.first == 2) physicalTags[name] = key.second;
  }
  for (const char* name : {"wall", "main_inflow", "branch_inflow", "outflow"}) {
    if (!physicalTags.count(name))
      throw std::runtime_error(std::string("MSH2 is missing Physical Surface '") + name + "'");
    data.groups.emplace(name, Faces{});
  }
  for (const auto& element : mesh.elements) {
    if (element.entityDimension != 2 || element.type != 2) continue;
    const auto entity = mesh.entityPhysicalTags.find({2, element.entityTag});
    if (entity == mesh.entityPhysicalTags.end()) continue;
    for (const auto& [name, physicalTag] : physicalTags) {
      auto group = data.groups.find(name);
      if (group == data.groups.end()
          || std::find(entity->second.begin(), entity->second.end(), physicalTag) == entity->second.end())
        continue;
      if (element.nodeTags.size() != 3)
        throw std::runtime_error("Physical Surface '" + name + "' contains a non-TRI_3 element");
      Triangle triangle{};
      for (std::size_t corner = 0; corner < 3; ++corner) {
        const auto node = mesh.nodeTagToIndex.find(element.nodeTags[corner]);
        if (node == mesh.nodeTagToIndex.end())
          throw std::runtime_error("MSH2 surface element references an unknown node");
        triangle[corner] = mesh.nodes.at(node->second).coordinates;
      }
      group->second.push_back(triangle);
    }
  }
  for (const auto& [name, faces] : data.groups)
    if (faces.empty()) throw std::runtime_error("Physical Surface '" + name + "' is empty");
  return data;
}

Json validate_geometry(const SurfaceData& data, double mainDiameter, double branchDiameter,
                       double mainInlet, double mainOutlet, double branchLength,
                       double meshSize) {
  const double mainRadius = mainDiameter / 2.0;
  const double branchRadius = branchDiameter / 2.0;
  const double planeTolerance = std::max(1.0e-8, meshSize * 1.0e-4);
  const double radialTolerance = std::max(1.0e-5, meshSize * 1.0e-3);
  struct PortSpec {
    const char* name;
    int axis;
    double plane;
    int radialA;
    int radialB;
    double radius;
    Point center;
    const char* axisName;
  };
  const std::array<PortSpec, 3> specs{{
      {"main_inflow", 0, -mainInlet, 1, 2, mainRadius, {-mainInlet, 0.0, 0.0}, "+X"},
      {"outflow", 0, mainOutlet, 1, 2, mainRadius, {mainOutlet, 0.0, 0.0}, "+X"},
      {"branch_inflow", 2, branchLength, 0, 1, branchRadius, {0.0, 0.0, branchLength}, "+Z"}
  }};
  Json ports = Json::object();
  for (const auto& spec : specs) {
    const auto& faces = data.groups.at(spec.name);
    double area = 0.0;
    Point centroidSum{};
    double maximumRadius = 0.0;
    for (const auto& face : faces) {
      for (const auto& point : face) {
        if (std::abs(point[spec.axis] - spec.plane) > planeTolerance)
          throw std::runtime_error(std::string("T-junction port '") + spec.name
              + "' is not on its expected " + spec.axisName + " end plane");
      }
      const Point ab = subtract(face[1], face[0]);
      const Point ac = subtract(face[2], face[0]);
      const double triangleArea = 0.5 * norm(cross(ab, ac));
      area += triangleArea;
      for (int axis = 0; axis < 3; ++axis)
        centroidSum[axis] += triangleArea
            * (face[0][axis] + face[1][axis] + face[2][axis]) / 3.0;
      for (const auto& point : face) {
        const double radial = std::hypot(point[spec.radialA] - spec.center[spec.radialA],
                                         point[spec.radialB] - spec.center[spec.radialB]);
        maximumRadius = std::max(maximumRadius, radial);
      }
    }
    if (area <= 0.0) throw std::runtime_error(std::string("T-junction port '") + spec.name + "' has zero area");
    Point centroid{};
    for (int axis = 0; axis < 3; ++axis) centroid[axis] = centroidSum[axis] / area;
    const double centerOffset = std::hypot(
        centroid[spec.radialA] - spec.center[spec.radialA],
        centroid[spec.radialB] - spec.center[spec.radialB]);
    const double expectedArea = 3.14159265358979323846 * spec.radius * spec.radius;
    const double areaError = std::abs(area - expectedArea) / expectedArea;
    if (areaError > 0.20)
      throw std::runtime_error(std::string("T-junction port '") + spec.name
          + "' area differs from its circular design area by " + std::to_string(areaError * 100.0) + "%");
    if (centerOffset > spec.radius * 0.15)
      throw std::runtime_error(std::string("T-junction port '") + spec.name + "' is not centered on its design axis");
    if (!(maximumRadius >= spec.radius * 0.999 && maximumRadius <= spec.radius * 1.001))
      throw std::runtime_error(std::string("T-junction port '") + spec.name
          + "' boundary radius does not match its specified radius");
    ports[spec.name] = {
      {"axis", spec.axisName}, {"plane_coordinate_m", spec.plane},
      {"measured_area_m2", area}, {"expected_area_m2", expectedArea},
      {"relative_area_error", areaError}, {"area_centroid_m", centroid},
      {"maximum_radius_m", maximumRadius}, {"triangle_count", faces.size()}
    };
  }

  std::set<std::array<double,3>> wallNodes;
  Json wallCounts{{"main_pipe", 0}, {"branch_pipe", 0}};
  for (const auto& face : data.groups.at("wall")) {
    for (const auto& point : face) wallNodes.insert(point);
    double mainResidual = 0.0, branchResidual = 0.0;
    for (const auto& point : face) {
      mainResidual = std::max(mainResidual, std::abs(std::hypot(point[1], point[2]) - mainRadius));
      branchResidual = std::max(branchResidual, std::abs(std::hypot(point[0], point[1]) - branchRadius));
    }
    const bool onMain = mainResidual <= radialTolerance;
    const bool onBranch = branchResidual <= radialTolerance;
    if (onMain == onBranch)
      throw std::runtime_error("A wall triangle must belong to exactly one analytic cylinder surface");
    const Point centroid{
      (face[0][0] + face[1][0] + face[2][0]) / 3.0,
      (face[0][1] + face[1][1] + face[2][1]) / 3.0,
      (face[0][2] + face[1][2] + face[2][2]) / 3.0
    };
    const double x = centroid[0], y = centroid[1], z = centroid[2];
    if (onMain) {
      const bool insideOtherBore = z > radialTolerance && z < branchLength - radialTolerance
          && x*x + y*y < (branchRadius - radialTolerance) * (branchRadius - radialTolerance);
      if (insideOtherBore)
        throw std::runtime_error("A main-pipe wall triangle lies inside the branch bore");
      wallCounts["main_pipe"] = wallCounts["main_pipe"].get<std::size_t>() + 1;
    } else {
      const bool insideOtherBore = x > -mainInlet + radialTolerance
          && x < mainOutlet - radialTolerance
          && y*y + z*z < (mainRadius - radialTolerance) * (mainRadius - radialTolerance);
      if (insideOtherBore)
        throw std::runtime_error("A branch-pipe wall triangle lies inside the main bore");
      wallCounts["branch_pipe"] = wallCounts["branch_pipe"].get<std::size_t>() + 1;
    }
  }
  if (wallNodes.empty() || wallCounts["main_pipe"] == 0 || wallCounts["branch_pipe"] == 0)
    throw std::runtime_error("T-junction wall must contain exposed faces from both pipe cylinders");
  return {
    {"status", "PASS"}, {"geometry", "orthogonal_three_port_t_junction"}, {"units", "m"},
    {"main_axis", "+X"}, {"branch_axis", "+Z"}, {"axis_angle_degrees", 90.0},
    {"port_count", ports.size()}, {"ports", ports}, {"wall_node_count", wallNodes.size()},
    {"wall_triangle_count", data.groups.at("wall").size()},
    {"wall_surface_triangle_counts", wallCounts},
    {"wall_radial_tolerance_m", radialTolerance}, {"internal_overlap_wall_triangles", 0}
  };
}

Json coordinate_faces(const Faces& faces) {
  Json result = Json::array();
  for (const auto& face : faces) {
    Json triangle = Json::array();
    for (const auto& point : face) triangle.push_back(point);
    result.push_back(std::move(triangle));
  }
  return result;
}

} // namespace

int RunOECDNEAVattenfallTeeCommand(int argc, char** argv) {
  try {
    std::map<std::string, std::string> args;
    for (int i = 2; i < argc; ++i) {
      const std::string option = argv[i];
      args[option] = value(i, argc, argv);
    }
    for (const auto* key : {"--output", "--gmsh"})
      if (!args.count(key)) throw std::invalid_argument(std::string("required option missing: ") + key);
    const std::filesystem::path output = std::filesystem::absolute(args["--output"]).lexically_normal();
    const auto root = repository_root();
    if (output == root || std::filesystem::is_relative(output, root))
      throw std::invalid_argument("generated STL assets must stay outside the OneFLOW source tree");
    std::filesystem::path geo = output;
    geo.replace_extension(".geo");
    const std::filesystem::path msh = output.parent_path() / (output.stem().string() + ".surface.msh");
    std::filesystem::create_directories(output.parent_path());
    const double meshSize = args.count("--mesh-size") ? std::stod(args["--mesh-size"]) : 0.03;
    if (!std::isfinite(meshSize) || meshSize <= 0.0)
      throw std::invalid_argument("mesh size must be positive and finite");
    const std::string operatingMode = args.count("--operating-mode")
        ? args["--operating-mode"] : "main_left_branch_inlets";
    if (operatingMode != "main_left_branch_inlets"
        && operatingMode != "main_inlets" && operatingMode != "branch_inlet")
      throw std::invalid_argument("unsupported T-junction operating mode");
    const double mainDiameter = args.count("--main-diameter") ? std::stod(args["--main-diameter"]) : 0.140;
    const double branchDiameter = args.count("--branch-diameter") ? std::stod(args["--branch-diameter"]) : 0.100;
    const double mainInlet = args.count("--main-inlet-length") ? std::stod(args["--main-inlet-length"]) : 1.220;
    const double mainOutlet = args.count("--main-outlet-length") ? std::stod(args["--main-outlet-length"]) : 1.220;
    const double branchLength = args.count("--branch-inlet-length") ? std::stod(args["--branch-inlet-length"]) : 0.693;
    for (const double parameter : {mainDiameter, branchDiameter, mainInlet, mainOutlet, branchLength})
      if (!std::isfinite(parameter) || parameter <= 0.0)
        throw std::invalid_argument("all pipe diameters and terminal lengths must be positive and finite");

    const double mainRadius = mainDiameter / 2.0;
    const double eps = std::max(1.0e-5, meshSize * 1.0e-3);
    std::ofstream script(geo);
    if (!script) throw std::runtime_error("cannot create Gmsh geometry script");
    script << std::setprecision(12)
           << "SetFactory(\"OpenCASCADE\");\n"
           << "Geometry.OCCBooleanPreserveNumbering = 0;\n"
           << "Mesh.MshFileVersion = 2.2;\n"
           << "Mesh.MeshSizeMin = " << meshSize << ";\n"
           << "Mesh.MeshSizeMax = " << meshSize << ";\n"
           << "Mesh.MeshSizeFromCurvature = 16;\n"
           << "Mesh.MeshSizeExtendFromBoundary = 1;\n"
           << "Cylinder(1) = {" << -mainInlet << ", 0, 0, " << mainInlet + mainOutlet << ", 0, 0, " << mainRadius << "};\n"
           << "Cylinder(2) = {0, 0, 0, 0, 0, " << branchLength << ", " << branchDiameter / 2.0 << "};\n"
           << "fluid[] = BooleanUnion{ Volume{1}; Delete; }{ Volume{2}; Delete; };\n"
           << "surfaces[] = Boundary{ Volume{fluid[]}; };\n"
           << "inlet[] = Surface In BoundingBox{" << -mainInlet-eps << ", " << -mainRadius-eps << ", " << -mainRadius-eps << ", " << -mainInlet+eps << ", " << mainRadius+eps << ", " << mainRadius+eps << "};\n"
           << "outlet[] = Surface In BoundingBox{" << mainOutlet-eps << ", " << -mainRadius-eps << ", " << -mainRadius-eps << ", " << mainOutlet+eps << ", " << mainRadius+eps << ", " << mainRadius+eps << "};\n"
           << "branch_inlet[] = Surface In BoundingBox{" << -branchDiameter/2.0-eps << ", " << -branchDiameter/2.0-eps << ", " << branchLength-eps << ", " << branchDiameter/2.0+eps << ", " << branchDiameter/2.0+eps << ", " << branchLength+eps << "};\n"
           << "wall[] = surfaces[];\nwall[] -= inlet[];\nwall[] -= outlet[];\nwall[] -= branch_inlet[];\n"
           << "Physical Surface(\"wall\", 1) = {wall[]};\n"
           << "Physical Surface(\"main_inflow\", 2) = {inlet[]};\n"
           << "Physical Surface(\"branch_inflow\", 3) = {branch_inlet[]};\n"
           << "Physical Surface(\"outflow\", 4) = {outlet[]};\n"
           << "Physical Volume(\"fluid_domain\", 1) = {fluid[]};\n";
    script.close();
    if (!script) throw std::runtime_error("failed writing Gmsh geometry script");
    if (run_program(args["--gmsh"], {
          geo.string(), "-2", "-format", "msh2", "-o", msh.string(), "-v", "2"
        }) != 0)
      throw std::runtime_error("Gmsh surface meshing failed");

    const SurfaceData surface = read_surface(msh);
    const Json geometryValidation = validate_geometry(
        surface, mainDiameter, branchDiameter, mainInlet, mainOutlet, branchLength, meshSize);
    const auto requestPath = output.parent_path() / (output.stem().string() + ".tjunction-export-request.json");
    const auto resultPath = output.parent_path() / (output.stem().string() + ".tjunction-export-result.json");
    Json request{
      {"schema", "oneflow.tjunction-surface-export-request"},
      {"version", 1}, {"output", output.string()}, {"operating_mode", operatingMode},
      {"wall_faces", coordinate_faces(surface.groups.at("wall"))},
      {"port_faces", {
        {"main_left", coordinate_faces(surface.groups.at("main_inflow"))},
        {"main_right", coordinate_faces(surface.groups.at("outflow"))},
        {"branch", coordinate_faces(surface.groups.at("branch_inflow"))}
      }}
    };
    {
      std::ofstream stream(requestPath);
      if (!stream) throw std::runtime_error("cannot write native T-junction export request");
      stream << request.dump(2) << '\n';
      if (!stream) throw std::runtime_error("failed writing native T-junction export request");
    }
    ONEFLOW::ExportTjunctionSurfaceRequest(requestPath.string(), resultPath.string());
    const Json exportResult = Json::parse(read_bytes(resultPath));
    const Json exportedSurface = exportResult.at("surface");
    const auto regionManifestPath = std::filesystem::path(exportResult.at("region_manifest").get<std::string>());
    const auto stlPath = std::filesystem::path(exportResult.at("stl").get<std::string>());

    const Json parameters{
      {"main_diameter", mainDiameter}, {"branch_diameter", branchDiameter},
      {"main_inlet_length", mainInlet}, {"main_outlet_length", mainOutlet},
      {"branch_inlet_length", branchLength}
    };
    const Json definition{
      {"kind", "oecd_nea_vattenfall_t_junction"}, {"units", "m"},
      {"parameters", parameters},
      {"coordinate_system", "main pipe axis +X; branch inlet axis +Z; junction origin at pipe centreline intersection"}
    };
    const std::string definitionHash = ONEFLOW::ComputeSha256(definition.dump());
    std::filesystem::path sourcePath = args.count("--generator-source")
        ? std::filesystem::path(args["--generator-source"])
        : std::filesystem::path(__FILE__);
    if (sourcePath.is_relative()) sourcePath = root / sourcePath;
    sourcePath = std::filesystem::weakly_canonical(sourcePath);
    const std::string sourceRelative = std::filesystem::relative(sourcePath, root).generic_string();
    const Json manifest{
      {"schema", "oneflow.stl-geometry-manifest"}, {"version", 1},
      {"asset_id", "geometry.pipe_tee.oecd_nea_vattenfall"},
      {"geometry", "pipe_tee_oecd_nea_vattenfall"}, {"units", "m"},
      {"parameters", parameters}, {"operating_mode", operatingMode},
      {"definition", definition}, {"definition_sha256", definitionHash},
      {"generator", {
        {"name", "oneflow_pipe_tee_geometry"}, {"version", "1.0"},
        {"kind", "cpp"}, {"source", sourceRelative}, {"source_sha256", sha256_file(sourcePath)}
      }},
      {"mesh_generation", {
        {"source_surface_mesh_size_m", meshSize}, {"surface_mesh_file", msh.filename().string()},
        {"surface_mesh_sha256", sha256_file(msh)}
      }},
      {"geometry_validation", geometryValidation},
      {"surface", {
        {"node_count", surface.nodeCount},
        {"triangle_count", exportedSurface.at("triangle_count")},
        {"region_triangle_counts", exportedSurface.at("region_triangle_counts")},
        {"inlet_subregion_triangle_counts", {
          {"main_inflow", surface.groups.at("main_inflow").size()},
          {"branch_inflow", surface.groups.at("branch_inflow").size()}
        }},
        {"port_subregion_triangle_counts", exportedSurface.at("port_subregion_triangle_counts")}
      }},
      {"region_manifest", regionManifestPath.filename().string()},
      {"stl_file", stlPath.filename().string()}, {"stl_sha256", sha256_file(stlPath)},
      {"intended_gmsh_physical_groups", {
        {"surface", {"wall", "main_inflow", "branch_inflow", "outflow"}},
        {"stl_surface", {"wall", "inflow", "outflow"}},
        {"stl_surface_subregions", {"branch_inflow", "main_left_inflow", "main_right_outflow"}},
        {"direct_occ_volume_mesh_surface_groups", {"wall", "main_inflow", "branch_inflow", "outflow"}},
        {"volume", {"fluid_domain"}}
      }},
      {"notes", "Fluid domain is the Boolean union of the main and branch cylindrical bores. The STL region manifest maps the selected operating mode to wall/inflow/outflow and retains each physical port as a checksum-bound subregion. The generic region-aware STL route reconstructs the fluid volume from the exported STL; the benchmark runner also retains a separate direct OpenCASCADE volume-mesh route. The benchmark junction edge is reported as very slightly rounded (radius < 0.2 mm, not measured); the baseline geometry uses a sharp intersection and does not invent a fillet radius."}
    };
    auto geometryManifestPath = output;
    geometryManifestPath.replace_extension(".geometry.json");
    {
      std::ofstream stream(geometryManifestPath);
      if (!stream) throw std::runtime_error("cannot write native geometry manifest");
      stream << manifest.dump(2) << '\n';
      if (!stream) throw std::runtime_error("failed writing native geometry manifest");
    }
    std::cout << "PASS: native C++ geometry, MSH2 reader, analytic validation and STL exporter generated "
              << stlPath << '\n';
  } catch (const std::exception& error) {
    std::cerr << "T-junction C++ geometry failed: " << error.what() << '\n';
    return 2;
  }
  return 0;
}
