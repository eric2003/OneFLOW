#include "CircularTeeGeometryCLI.h"

#include <algorithm>
#include <cmath>
#include <cstdlib>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <map>
#include <stdexcept>
#include <string>
#include <vector>
#ifdef _WIN32
#include <process.h>
#endif

namespace {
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
  out += "'";
  return out;
#endif
}

std::string option_value(int& index, int argc, char** argv) {
  if (index + 1 >= argc)
    throw std::invalid_argument("missing value after " + std::string(argv[index]));
  return argv[++index];
}

int run_program(const std::string& executable,
                const std::vector<std::string>& arguments) {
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

std::filesystem::path repository_root() {
  auto current = std::filesystem::weakly_canonical(std::filesystem::current_path());
  for (auto candidate = current; !candidate.empty();) {
    if (std::filesystem::exists(candidate / "grid") &&
        std::filesystem::exists(candidate / "codes")) return candidate;
    const auto parent = candidate.parent_path();
    if (parent == candidate) break;
    candidate = parent;
  }
  throw std::runtime_error("cannot locate the OneFLOW repository root");
}

void require_external_output(const std::filesystem::path& path,
                             const std::filesystem::path& root,
                             const char* label) {
  const auto absolute = std::filesystem::absolute(path).lexically_normal();
  const auto relative = absolute.lexically_relative(root);
  // An empty relative path also means the paths use different Windows drive
  // roots. Such an output cannot be inside the repository tree.
  if (!relative.empty() && *relative.begin() != std::filesystem::path(".."))
    throw std::invalid_argument(std::string(label) +
                                " must be outside the OneFLOW source tree");
}
}

int RunCircularTeeOccNativeCommand(int argc, char** argv) {
  try {
    std::map<std::string, std::string> args;
    for (int i = 2; i < argc; ++i) {
      const std::string option = argv[i];
      if (option.rfind("--", 0) != 0)
        throw std::invalid_argument("unexpected argument: " + option);
      args[option] = option_value(i, argc, argv);
    }
    for (const auto* key : {"--output", "--geometry-output", "--gmsh"})
      if (!args.count(key))
        throw std::invalid_argument(std::string("required option missing: ") + key);

    const double mesh_size = args.count("--mesh-size")
        ? std::stod(args.at("--mesh-size")) : 3.0;
    if (!std::isfinite(mesh_size) || mesh_size <= 0.0)
      throw std::invalid_argument("mesh size must be positive and finite");

    const std::string mode = args.count("--operating-mode")
        ? args.at("--operating-mode") : "main_left_branch_inlets";
    const std::map<std::string, std::map<std::string, std::string>> modes = {
      {"main_left_branch_inlets", {
        {"main_left", "main_left_inflow"},
        {"main_right", "main_right_outflow"},
        {"branch", "branch_inflow"}}},
      {"main_inlets", {
        {"main_left", "main_left_inflow"},
        {"main_right", "main_right_inflow"},
        {"branch", "branch_outflow"}}},
      {"branch_inlet", {
        {"main_left", "main_left_outflow"},
        {"main_right", "main_right_outflow"},
        {"branch", "branch_inflow"}}}
    };
    const auto mode_entry = modes.find(mode);
    if (mode_entry == modes.end())
      throw std::invalid_argument("unsupported circular T-junction operating mode");

    const std::filesystem::path output =
        std::filesystem::absolute(args.at("--output")).lexically_normal();
    const std::filesystem::path geometry =
        std::filesystem::absolute(args.at("--geometry-output")).lexically_normal();
    const auto root = repository_root();
    require_external_output(output, root, "mesh output");
    require_external_output(geometry, root, "geometry output");
    std::filesystem::create_directories(output.parent_path());
    std::filesystem::create_directories(geometry.parent_path());

    const double main_radius = 10.0;
    const double branch_radius = 8.0;
    const double main_length = 60.0;
    const double branch_length = 40.0;
    const double left_terminal = -main_length / 2.0;
    const double right_terminal = main_length / 2.0;
    const double branch_terminal = branch_length;
    const double epsilon = 1.0e-7;

    std::ofstream geo(geometry);
    if (!geo) throw std::runtime_error("cannot create Circular T-junction GEO file");
    geo << std::setprecision(12)
        << "SetFactory(\"OpenCASCADE\");\n"
        << "Geometry.OCCBooleanPreserveNumbering = 0;\n"
        << "Mesh.MshFileVersion = 4.1;\n"
        << "Mesh.MeshSizeMin = " << mesh_size * 0.5 << ";\n"
        << "Mesh.MeshSizeMax = " << mesh_size << ";\n"
        << "Mesh.MeshSizeFromCurvature = 12;\n"
        << "Mesh.MeshSizeExtendFromBoundary = 1;\n"
        << "Mesh.Algorithm = 6;\n"
        << "Mesh.Algorithm3D = 10;\n"
        << "Mesh.Optimize = 1;\n"
        << "Mesh.OptimizeNetgen = 1;\n"
        << "Mesh.Algorithm3D = 10;\n"
        << "Mesh.Optimize = 1;\n"
        << "Mesh.OptimizeNetgen = 1;\n"
        << "// Canonical circular T-junction geometry (mm).\n"
        << "// Main cylinder: X axis, radius 10, length 60, x=-30..+30.\n"
        << "// Branch cylinder: +Z axis, radius 8, z=0..40.\n"
        << "Cylinder(1) = {" << left_terminal << ", 0, 0, " << main_length
        << ", 0, 0, " << main_radius << "};\n"
        << "Cylinder(2) = {0, 0, 0, 0, 0, " << branch_length
        << ", " << branch_radius << "};\n"
        << "fluid[] = BooleanUnion{ Volume{1}; Delete; }{ Volume{2}; Delete; };\n"
        << "surfaces[] = Boundary{ Volume{fluid[]}; };\n"
        << "eps = " << epsilon << ";\n"
        << "left[] = Surface In BoundingBox{" << left_terminal
        << "-eps,-" << main_radius << "-eps,-" << main_radius << "-eps,"
        << left_terminal << "+eps," << main_radius << "+eps," << main_radius << "+eps};\n"
        << "right[] = Surface In BoundingBox{" << right_terminal
        << "-eps,-" << main_radius << "-eps,-" << main_radius << "-eps,"
        << right_terminal << "+eps," << main_radius << "+eps," << main_radius << "+eps};\n"
        << "branch[] = Surface In BoundingBox{-" << branch_radius
        << "-eps,-" << branch_radius << "-eps," << branch_terminal
        << "-eps," << branch_radius << "+eps," << branch_radius
        << "+eps," << branch_terminal << "+eps};\n"
        << "wall[] = surfaces[];\n"
        << "wall[] -= left[];\nwall[] -= right[];\nwall[] -= branch[];\n"
        << "Physical Surface(\"wall\", 1) = {wall[]};\n"
        << "Physical Surface(\"" << mode_entry->second.at("main_left")
        << "\", 2) = {left[]};\n"
        << "Physical Surface(\"" << mode_entry->second.at("main_right")
        << "\", 3) = {right[]};\n"
        << "Physical Surface(\"" << mode_entry->second.at("branch")
        << "\", 4) = {branch[]};\n"
        << "Physical Volume(\"fluid_domain\", 1) = {fluid[]};\n";
    geo.close();
    if (!geo) throw std::runtime_error("failed writing Circular T-junction GEO file");

    const int result = run_program(args.at("--gmsh"), {
      geometry.string(), "-3", "-format", "msh4", "-o", output.string(), "-v", "2"
    });
    if (result != 0)
      throw std::runtime_error("Gmsh OCC Native volume meshing failed with exit code " +
                               std::to_string(result));
    if (!std::filesystem::is_regular_file(output) ||
        std::filesystem::file_size(output) == 0)
      throw std::runtime_error("Gmsh did not produce a non-empty MSH4 volume mesh");

    std::cout << "PASS: native C++ Circular T-junction OCC mesh generated "
              << output << '\n';
  } catch (const std::exception& error) {
    std::cerr << "Circular T-junction OCC Native C++ failed: "
              << error.what() << '\n';
    return 2;
  }
  return 0;
}


int RunCircularTeeOccSurfaceCommand(int argc, char** argv) {
  try {
    std::map<std::string, std::string> args;
    for (int i = 2; i < argc; ++i) {
      const std::string option = argv[i];
      if (option.rfind("--", 0) != 0)
        throw std::invalid_argument("unexpected argument: " + option);
      args[option] = option_value(i, argc, argv);
    }
    for (const auto* key : {"--output", "--geometry-output", "--gmsh"})
      if (!args.count(key))
        throw std::invalid_argument(std::string("required option missing: ") + key);

    const double mesh_size = args.count("--mesh-size")
        ? std::stod(args.at("--mesh-size")) : 3.0;
    const double extension = args.count("--terminal-extension")
        ? std::stod(args.at("--terminal-extension")) : 0.0;
    const bool curvature_sizing = !args.count("--mesh-size-from-curvature") ||
        args.at("--mesh-size-from-curvature") == "true" ||
        args.at("--mesh-size-from-curvature") == "1";
    if (!std::isfinite(mesh_size) || mesh_size <= 0.0)
      throw std::invalid_argument("mesh size must be positive and finite");
    if (!std::isfinite(extension) || extension < 0.0)
      throw std::invalid_argument("terminal extension must be finite and non-negative");

    const std::string mode = args.count("--operating-mode")
        ? args.at("--operating-mode") : "main_left_branch_inlets";
    const std::map<std::string, std::map<std::string, std::string>> modes = {
      {"main_left_branch_inlets", {
        {"main_left", "main_left_inflow"}, {"main_right", "main_right_outflow"},
        {"branch", "branch_inflow"}}},
      {"main_inlets", {
        {"main_left", "main_left_inflow"}, {"main_right", "main_right_inflow"},
        {"branch", "branch_outflow"}}},
      {"branch_inlet", {
        {"main_left", "main_left_outflow"}, {"main_right", "main_right_outflow"},
        {"branch", "branch_inflow"}}}
    };
    const auto mode_entry = modes.find(mode);
    if (mode_entry == modes.end())
      throw std::invalid_argument("unsupported circular T-junction operating mode");

    const std::filesystem::path output =
        std::filesystem::absolute(args.at("--output")).lexically_normal();
    const std::filesystem::path geometry =
        std::filesystem::absolute(args.at("--geometry-output")).lexically_normal();
    const auto root = repository_root();
    require_external_output(output, root, "surface mesh output");
    require_external_output(geometry, root, "geometry output");
    std::filesystem::create_directories(output.parent_path());
    std::filesystem::create_directories(geometry.parent_path());

    constexpr double main_radius = 10.0;
    constexpr double branch_radius = 8.0;
    constexpr double main_length = 60.0;
    constexpr double branch_length = 40.0;
    const double left_terminal = -main_length / 2.0 - extension;
    const double right_terminal = main_length / 2.0 + extension;
    const double branch_terminal = branch_length + extension;
    const double main_total_length = main_length + 2.0 * extension;
    const double branch_total_length = branch_length + extension;
    constexpr double epsilon = 1.0e-7;

    std::ofstream geo(geometry);
    if (!geo) throw std::runtime_error("cannot create Circular T-junction OCC surface GEO");
    geo << std::setprecision(12)
        << "SetFactory(\"OpenCASCADE\");\n"
        << "Geometry.OCCBooleanPreserveNumbering = 0;\n"
        << "Mesh.MshFileVersion = 4.1;\n"
        << "Mesh.MeshSizeMin = " << mesh_size * 0.5 << ";\n"
        << "Mesh.MeshSizeMax = " << mesh_size << ";\n"
        << "Mesh.MeshSizeFromCurvature = " << (curvature_sizing ? 12 : 0) << ";\n"
        << "Mesh.MeshSizeExtendFromBoundary = 1;\n"
        << "Mesh.Algorithm = 6;\n"
        << "// Canonical circular T-junction source shell (mm).\n"
        << "Cylinder(1) = {" << left_terminal << ", 0, 0, " << main_total_length
        << ", 0, 0, " << main_radius << "};\n"
        << "Cylinder(2) = {0, 0, 0, 0, 0, " << branch_total_length
        << ", " << branch_radius << "};\n"
        << "fluid[] = BooleanUnion{ Volume{1}; Delete; }{ Volume{2}; Delete; };\n"
        << "surfaces[] = Boundary{ Volume{fluid[]}; };\n"
        << "eps = " << epsilon << ";\n"
        << "left[] = Surface In BoundingBox{" << left_terminal
        << "-eps,-" << main_radius << "-eps,-" << main_radius << "-eps,"
        << left_terminal << "+eps," << main_radius << "+eps," << main_radius << "+eps};\n"
        << "right[] = Surface In BoundingBox{" << right_terminal
        << "-eps,-" << main_radius << "-eps,-" << main_radius << "-eps,"
        << right_terminal << "+eps," << main_radius << "+eps," << main_radius << "+eps};\n"
        << "branch[] = Surface In BoundingBox{-" << branch_radius
        << "-eps,-" << branch_radius << "-eps," << branch_terminal
        << "-eps," << branch_radius << "+eps," << branch_radius
        << "+eps," << branch_terminal << "+eps};\n"
        << "wall[] = surfaces[];\n"
        << "wall[] -= left[];\nwall[] -= right[];\nwall[] -= branch[];\n"
        << "Physical Surface(\"wall\", 1) = {wall[]};\n"
        << "Physical Surface(\"main_left\", 2) = {left[]};\n"
        << "Physical Surface(\"main_right\", 3) = {right[]};\n"
        << "Physical Surface(\"branch\", 4) = {branch[]};\n"
        << "Physical Volume(\"fluid_domain\", 1) = {fluid[]};\n";
    geo.close();
    if (!geo) throw std::runtime_error("failed writing Circular T-junction OCC surface GEO");

    const int result = run_program(args.at("--gmsh"), {
      geometry.string(), "-2", "-format", "msh4", "-o", output.string(), "-v", "2"
    });
    if (result != 0)
      throw std::runtime_error("Gmsh Circular T-junction OCC surface meshing failed with exit code " +
                               std::to_string(result));
    if (!std::filesystem::is_regular_file(output) ||
        std::filesystem::file_size(output) == 0)
      throw std::runtime_error("Gmsh did not produce a non-empty MSH 4.1 surface mesh");

    std::cout << "PASS: native C++ Circular T-junction OCC surface mesh generated "
              << output << '\n';
  } catch (const std::exception& error) {
    std::cerr << "Circular T-junction OCC surface C++ failed: "
              << error.what() << '\n';
    return 2;
  }
  return 0;
}
