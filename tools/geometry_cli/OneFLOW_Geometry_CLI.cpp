// Unified OneFLOWGeometry producer linked against the shared OneFLOW_Geometry kernel.
// The closed STL is a fluid-domain shell; inlet/outlet caps are not solid walls.
#include "PipeGeometryConstructors.h"
#include "StlSurfaceCut.h"
#include "StlSurfaceCutExport.h"
#include "StlMeshInspector.h"
#include "StlSurfaceRegionManifest.h"
#include "GeometryHash.h"
#include "TjunctionSurfaceExporter.h"
#include "NativeVolumeMeshPipeline.h"
#include "TjunctionContainmentValidator.h"
#include "NativeStlVolumeMeshPipeline.h"
#include "GmshMeshReader.h"
#include "ProcessRunner.h"
#include "RectangularDuctGeometryCLI.h"
#include "HexagonalDuctGeometryCLI.h"
#include "RectangularDiffuserGeometryCLI.h"
#include "RectangularCBendDiffuserGeometryCLI.h"
#include "VariableSectionPipeGeometryCLI.h"
#include "OECDNEAVattenfallTeeGeometryCLI.h"
#include "CrawfordYJunctionGeometryCLI.h"
#include "CircularTeeGeometryCLI.h"
#include "SquarePipeTeeGeometryCLI.h"
#include <algorithm>
#include <array>
#include <chrono>
#include <csignal>
#include <cstdint>
#include <sstream>
#include <cmath>
#include <cstdlib>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <map>
#include <nlohmann/json.hpp>
#include <memory>
#include <optional>
#include <limits>
#include <set>
#include <iterator>
#include <iostream>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

namespace fs = std::filesystem;
namespace {

volatile std::sig_atomic_t g_implementationInterrupted = 0;

void mark_implementation_interrupted(int) {
  g_implementationInterrupted = 1;
}

void append_implementation_event(const fs::path& path,
                                 const std::string& stageId,
                                 const std::string& eventKind,
                                 const std::string& status,
                                 const std::string& message,
                                 const ONEFLOW::PipelineExecutionContext* executionContext = nullptr,
                                 const std::string& implementationId = "oecd_nea_vattenfall.generic_planar_cut") {
  if (path.empty()) return;
  if (!path.parent_path().empty()) fs::create_directories(path.parent_path());
  const auto now = std::chrono::system_clock::now();
  const auto milliseconds = std::chrono::duration_cast<std::chrono::milliseconds>(
      now.time_since_epoch()).count();
  // The route runner encodes its selected mode in the canonical implementation ID.
  // Preserve HYBRID for native C++ stages launched by the independent Hybrid adapter.
  const std::string mode =
      implementationId.size() >= 7 &&
      implementationId.compare(implementationId.size() - 7, 7, ".hybrid") == 0
          ? "HYBRID" : "CPP";
  nlohmann::json event{
      {"schema", "oneflow.execution-stage-event"},
      {"version", executionContext ? 2 : 1},
      {"mode", mode}, {"language", "cpp"},
      {"module", "OneFLOW_Geometry_CLI"}, {"role", "core"},
      {"implementation_id", implementationId},
      {"stage_id", stageId}, {"stage", stageId}, {"event", eventKind},
      {"status", status}, {"timestamp_unix_ms", milliseconds},
      {"message", message}};
  if (executionContext) {
    executionContext->Validate();
    event["pipeline_definition_id"] = executionContext->pipelineDefinitionId;
    event["execution_id"] = executionContext->executionId;
    event["parent_execution_id"] = executionContext->parentExecutionId;
    event["root_execution_id"] = executionContext->rootExecutionId;
    event["component_id"] = executionContext->componentId;
  }
  std::ofstream stream(path, std::ios::app);
  if (!stream) throw std::runtime_error("cannot append implementation event: " + path.string());
  stream << event.dump() << '\n';
  stream.flush();
  if (!stream) throw std::runtime_error("failed appending implementation event: " + path.string());
  const std::string line =
      "[IMPLEMENTATION][" + std::string(eventKind == "stage_start" ? "START" : "END") +
      "] mode=" + mode + " language=CPP role=CORE stage=" + stageId + " status=" + status +
      " implementation_id=" + implementationId + " module=OneFLOW_Geometry_CLI message=" + message;
  const fs::path executionLog = path.parent_path() / "implementation_execution.log";
  std::ofstream logStream(executionLog, std::ios::app);
  if (!logStream) throw std::runtime_error(
      "cannot append implementation execution log: " + executionLog.string());
  logStream << line << '\n';
  logStream.flush();
  if (!logStream) throw std::runtime_error(
      "failed appending implementation execution log: " + executionLog.string());
  std::cout << line << std::endl;
}

class ImplementationStageScope {
public:
  ImplementationStageScope(const fs::path& path, const std::string& stageId,
                           const std::string& message,
                           const ONEFLOW::PipelineExecutionContext* executionContext = nullptr,
                           const std::string& implementationId = "oecd_nea_vattenfall.generic_planar_cut")
      : path_(path), stageId_(stageId), implementationId_(implementationId) {
    if (executionContext) executionContext_ = *executionContext;
    append_implementation_event(path_, stageId_, "stage_start", "RUNNING",
                                message, executionContext_ ? &*executionContext_ : nullptr,
                                implementationId_);
  }

  ImplementationStageScope(const ImplementationStageScope&) = delete;
  ImplementationStageScope& operator=(const ImplementationStageScope&) = delete;

  ~ImplementationStageScope() noexcept {
    if (completed_) return;
    try {
      append_implementation_event(
          path_, stageId_, "stage_end",
          g_implementationInterrupted ? "INTERRUPTED" : "FAIL",
          g_implementationInterrupted
              ? "Stage interrupted by an external termination signal."
              : "Stage aborted before normal completion.",
          executionContext_ ? &*executionContext_ : nullptr, implementationId_);
    } catch (...) {}
  }

  void Complete(const std::string& status, const std::string& message) {
    if (completed_) throw std::logic_error("implementation stage was already completed: " + stageId_);
    append_implementation_event(path_, stageId_, "stage_end", status, message,
                                executionContext_ ? &*executionContext_ : nullptr,
                                implementationId_);
    completed_ = true;
  }

private:
  fs::path path_;
  std::string stageId_;
  std::string implementationId_;
  std::optional<ONEFLOW::PipelineExecutionContext> executionContext_;
  bool completed_ = false;
};

fs::path find_repository_root_from_executable(const char* executablePath) {
  auto findRoot = [](fs::path candidate) {
    while (!candidate.empty() &&
        !(fs::exists(candidate / "grid") && fs::exists(candidate / "codes"))) {
      const fs::path parent = candidate.parent_path();
      if (parent == candidate) break;
      candidate = parent;
    }
    return candidate;
  };
  fs::path root = findRoot(fs::absolute(executablePath).parent_path());
  if (root.empty() || !fs::exists(root / "grid") || !fs::exists(root / "codes"))
    root = findRoot(fs::current_path());
  if (root.empty() || !fs::exists(root / "grid") || !fs::exists(root / "codes"))
    throw std::runtime_error(
        "Cannot locate the OneFLOW repository root from the CLI executable or working directory");
  return root;
}

void require_external_case_directory(const fs::path& caseDirectory, const fs::path& root) {
  const fs::path normalizedCase = fs::weakly_canonical(caseDirectory);
  const fs::path normalizedRoot = fs::weakly_canonical(root);
  if (normalizedCase == normalizedRoot)
    throw std::invalid_argument("generated T-junction assets must stay outside the source tree");

  // On Windows, lexically_relative() is empty when the paths are on different
  // drive volumes. That means the case directory is necessarily outside this
  // repository, not that it is equal to or nested under the repository root.
  std::error_code rootError;
  const bool sameRoot = fs::equivalent(
      normalizedCase.root_path(), normalizedRoot.root_path(), rootError);
  if (!rootError && !sameRoot) return;

  const fs::path relative = normalizedCase.lexically_relative(normalizedRoot);
  if (relative.empty() || *relative.begin() != fs::path(".."))
    throw std::invalid_argument("generated T-junction assets must stay outside the source tree");
}

class ScopedWorkingDirectory {
public:
  explicit ScopedWorkingDirectory(const fs::path& target)
      : original_(fs::current_path()) {
    fs::current_path(target);
  }
  ~ScopedWorkingDirectory() {
    std::error_code error;
    fs::current_path(original_, error);
  }
  ScopedWorkingDirectory(const ScopedWorkingDirectory&) = delete;
  ScopedWorkingDirectory& operator=(const ScopedWorkingDirectory&) = delete;
private:
  fs::path original_;
};

constexpr double pi = 3.14159265358979323846;
using V = std::array<double,3>;
struct Face { std::array<std::size_t,3> v; std::string patch; };
V add(V a,V b){return {a[0]+b[0],a[1]+b[1],a[2]+b[2]};}
V sub(V a,V b){return {a[0]-b[0],a[1]-b[1],a[2]-b[2]};}
V mul(V a,double s){return {a[0]*s,a[1]*s,a[2]*s};}
V cross(V a,V b){return {a[1]*b[2]-a[2]*b[1],a[2]*b[0]-a[0]*b[2],a[0]*b[1]-a[1]*b[0]};}
double dot(V a,V b){return a[0]*b[0]+a[1]*b[1]+a[2]*b[2];}
double norm(V a){return std::sqrt(dot(a,a));}
struct Config {
  std::string geometry="pipe-bend";
  double radius=.5,bend_radius=1.,inlet=1.5,outlet=1.5,angle=90.,length=3.;
  double centerline_radius=5.,arc_angle=30.;
  int circum=48,bend=24,inlet_div=12,outlet_div=12,axial_div=24,arc_div=24;
  std::string units="m";
};
std::pair<std::vector<V>,std::vector<Face>> build(const Config& c){
  ONEFLOW::StlSurfaceSweepResult swept;
  if(c.geometry=="pipe-bend"){
    ONEFLOW::PipeBendParameters p;
    p.radius=c.radius;p.bendRadius=c.bend_radius;p.inletLength=c.inlet;
    p.outletLength=c.outlet;p.angleDegrees=c.angle;
    p.circumferentialDivisions=c.circum;p.bendDivisions=c.bend;
    p.inletDivisions=c.inlet_div;p.outletDivisions=c.outlet_div;
    swept=ONEFLOW::BuildPipeBendSurface(p);
  }else if(c.geometry=="s-bend"){
    ONEFLOW::SBendParameters p;
    p.radius=c.radius;p.centerlineRadius=c.centerline_radius;
    p.inletLength=c.inlet;p.outletLength=c.outlet;
    p.arcAngleDegrees=c.arc_angle;
    p.circumferentialDivisions=c.circum;p.arcDivisions=c.arc_div;
    p.inletDivisions=c.inlet_div;p.outletDivisions=c.outlet_div;
    swept=ONEFLOW::BuildSBendSurface(p);
  }else{
    ONEFLOW::CircularPipeParameters p;
    p.radius=c.radius;p.length=c.length;
    p.circumferentialDivisions=c.circum;p.axialDivisions=c.axial_div;
    swept=ONEFLOW::BuildCircularPipeSurface(p);
  }
  std::vector<V> points;
  std::vector<Face> faces;
  std::map<V,std::size_t> pointIds;
  faces.reserve(swept.mesh.triangles.size());
  for(std::size_t i=0;i<swept.mesh.triangles.size();++i){
    const auto& triangle=swept.mesh.triangles[i];
    Face face;face.patch=swept.triangleRegions.at(i);
    for(std::size_t corner=0;corner<3;++corner){
      const V& point=triangle.vertices[corner];
      const auto inserted=pointIds.emplace(point,points.size());
      if(inserted.second)points.push_back(point);
      face.v[corner]=inserted.first->second;
    }
    faces.push_back(std::move(face));
  }
  return {points,faces};
}

std::string sha256(const std::string& input) {
  return ONEFLOW::ComputeSha256(input);
}
std::string read_bytes(const std::filesystem::path& path) {
  std::ifstream in(path,std::ios::binary);if(!in)throw std::runtime_error("cannot read generated asset");
  return std::string(std::istreambuf_iterator<char>(in),{});
}
void write_patch(const std::filesystem::path& path,const std::vector<V>& p,
                 const std::vector<Face>& f,const std::string& patch) {
  std::vector<Face> selected;for(const auto& face:f)if(face.patch==patch)selected.push_back(face);
  std::ofstream out(path);if(!out)throw std::runtime_error("cannot open region STL");
  out<<"solid oneflow_pipe_bend_"<<patch<<"\n"<<std::setprecision(9);
  for(const auto& face:selected){V a=p[face.v[0]],b=p[face.v[1]],d=p[face.v[2]],n=cross(sub(b,a),sub(d,a));double m=norm(n);if(m)n=mul(n,1/m);
    out<<" facet normal "<<n[0]<<' '<<n[1]<<' '<<n[2]<<"\n  outer loop\n";
    for(V x:{a,b,d})out<<"   vertex "<<x[0]<<' '<<x[1]<<' '<<x[2]<<"\n";
    out<<"  endloop\n endfacet\n";
  }
  out<<"endsolid oneflow_pipe_bend_"<<patch<<"\n";
}

void write(const std::filesystem::path& path,const Config& c,const std::vector<V>& p,const std::vector<Face>& f){
  const std::string geometryName = c.geometry=="pipe-bend" ? "pipe_bend_90_degree" :
      c.geometry=="s-bend" ? "pipe_bend_s_bend_constant_diameter" : "circular_pipe";
  std::filesystem::create_directories(path.parent_path());std::ofstream stl(path);if(!stl)throw std::runtime_error("cannot open STL output");
  stl<<"solid oneflow_"<<geometryName<<"\n"<<std::setprecision(9);
  for(const auto& q:f){V a=p[q.v[0]],b=p[q.v[1]],d=p[q.v[2]],n=cross(sub(b,a),sub(d,a));double m=norm(n);if(m)n=mul(n,1/m);stl<<" facet normal "<<n[0]<<' '<<n[1]<<' '<<n[2]<<"\n  outer loop\n";for(V x:{a,b,d})stl<<"   vertex "<<x[0]<<' '<<x[1]<<' '<<x[2]<<"\n";stl<<"  endloop\n endfacet\n";}
  stl<<"endsolid oneflow_"<<geometryName<<"\n";stl.close();
  std::size_t wall=0,inflow=0,outflow=0;for(const auto& x:f){if(x.patch=="wall")++wall;else if(x.patch=="inflow")++inflow;else ++outflow;}
  std::map<std::string,std::filesystem::path> region_files;
  std::map<std::string,std::size_t> region_counts{{"wall",wall},{"inflow",inflow},{"outflow",outflow}};
  for(const std::string name:{"wall","inflow","outflow"}){
    auto region=path;region.replace_filename(path.stem().string()+"."+name+".stl");
    write_patch(region,p,f,name);region_files[name]=region;
  }
  auto region_manifest=path.parent_path()/"region_manifest.json";
  std::ofstream regions(region_manifest);if(!regions)throw std::runtime_error("cannot open region manifest");
  regions<<"{\n  \"schema\": \"oneflow.stl-surface-regions\",\n  \"version\": 1,\n  \"closed_surface_sha256\": \""<<sha256(read_bytes(path))<<"\",\n  \"regions\": {\n";
  int index=0;for(const std::string name:{"wall","inflow","outflow"}){
    if(index++)regions<<",\n";
    regions<<"    \""<<name<<"\": { \"file\": \""<<region_files[name].filename().string()
      <<"\", \"sha256\": \""<<sha256(read_bytes(region_files[name]))
      <<"\", \"triangle_count\": "<<region_counts[name]<<" }";
  }
  regions<<"\n  }\n}\n";regions.close();
  std::filesystem::path source_path(__FILE__);
  std::string source_hash;
  if(std::filesystem::is_regular_file(source_path))source_hash=sha256(read_bytes(source_path));
  auto sidecar=path;sidecar.replace_extension(".geometry.json");std::ofstream meta(sidecar);
  if(!meta)throw std::runtime_error("cannot open geometry manifest");
  const std::string assetId = c.geometry=="pipe-bend" ? "geometry.pipe_bend.90_degree" :
      c.geometry=="s-bend" ? "geometry.pipe_bend.s_bend.constant_diameter" : "geometry.pipe.circular_pipe";
  const std::string generatorName = c.geometry=="pipe-bend" ? "oneflow_pipe_bend_geometry" :
      c.geometry=="s-bend" ? "oneflow_s_bend_geometry" : "oneflow_circular_pipe_geometry";
  meta<<std::setprecision(17)<<"{\n  \"schema\": \"oneflow.stl-geometry-manifest\", \"version\": 1,\n"
      <<"  \"generator\": { \"name\": \""<<generatorName<<"\", \"version\": \"1.0\", \"source\": \"OneFLOWGeometry.cpp\", \"source_sha256\": \""<<source_hash<<"\" },\n"
      <<"  \"asset_id\": \""<<assetId<<"\",\n  \"geometry\": \""<<geometryName<<"\",\n"
      <<"  \"units\": \""<<c.units<<"\",\n  \"parameters\": {\"radius\": "<<c.radius;
  if(c.geometry=="pipe-bend")
    meta<<", \"bend_radius\": "<<c.bend_radius<<", \"inlet_length\": "<<c.inlet<<", \"outlet_length\": "<<c.outlet<<", \"angle_degrees\": "<<c.angle<<", \"bend_divisions\": "<<c.bend<<", \"inlet_divisions\": "<<c.inlet_div<<", \"outlet_divisions\": "<<c.outlet_div;
  else if(c.geometry=="s-bend")
    meta<<", \"centerline_radius\": "<<c.centerline_radius<<", \"inlet_length\": "<<c.inlet<<", \"outlet_length\": "<<c.outlet<<", \"arc_angle_degrees\": "<<c.arc_angle<<", \"arc_divisions\": "<<c.arc_div<<", \"inlet_divisions\": "<<c.inlet_div<<", \"outlet_divisions\": "<<c.outlet_div;
  else
    meta<<", \"length\": "<<c.length<<", \"axial_divisions\": "<<c.axial_div;
  meta<<", \"circumferential_divisions\": "<<c.circum<<"},\n"
      <<"  \"surface\": { \"vertex_count\": "<<p.size()<<", \"triangle_count\": "<<f.size()<<" },\n"
      <<"  \"region_manifest\": \""<<region_manifest.filename().string()<<"\",\n"
      <<"  \"region_triangle_counts\": { \"wall\": "<<wall<<", \"inflow\": "<<inflow<<", \"outflow\": "<<outflow<<" },\n"
      <<"  \"stl_file\": \""<<path.filename().string()<<"\", \"stl_sha256\": \""<<sha256(read_bytes(path))<<"\",\n"
      <<"  \"intended_gmsh_physical_groups\": { \"surface\": [\"wall\",\"inflow\",\"outflow\"], \"volume\": [\"fluid_domain\"] },\n"
      <<"  \"notes\": \"Inlet/outlet caps close the fluid-domain shell; they are boundary patches, not solid walls.\"\n}\n";

}
}
std::filesystem::path default_user_data_root()
{
  // Match tools/oneflow_gui/user_data_paths.py: ONEFLOW_HOME is the
  // complete data root; otherwise use the user's ~/.oneflow directory.
  if (const char* configured = std::getenv("ONEFLOW_HOME")) {
    const std::string value(configured);
    if (!value.empty())
      return std::filesystem::absolute(std::filesystem::path(value)).lexically_normal();
  }
  const char* home = std::getenv("USERPROFILE");
  if (!home || !*home) home = std::getenv("HOME");
  if (!home || !*home)
    throw std::runtime_error(
        "Cannot resolve OneFLOW user-data directory: set ONEFLOW_HOME or a home-directory environment variable.");
  return (std::filesystem::path(home) / ".oneflow").lexically_normal();
}

std::filesystem::path find_repository_root(){
  auto current=std::filesystem::weakly_canonical(std::filesystem::current_path());
  for(auto candidate=current;!candidate.empty();){
    if(std::filesystem::exists(candidate/".git")&&std::filesystem::exists(candidate/"grid"))return candidate;
    auto parent=candidate.parent_path();
    if(parent==candidate)break;
    candidate=parent;
  }
  return current;
}
std::string json_escape(const std::string& value) {
  std::ostringstream out;
  for (unsigned char c : value) {
    switch (c) {
      case '\\': out << "\\\\"; break;
      case '"': out << "\\\""; break;
      case '\n': out << "\\n"; break;
      case '\r': out << "\\r"; break;
      case '\t': out << "\\t"; break;
      default:
        if (c < 0x20) out << "\\u" << std::hex << std::setw(4)
                          << std::setfill('0') << static_cast<int>(c) << std::dec;
        else out << static_cast<char>(c);
    }
  }
  return out.str();
}

int run_occ_geo(int argc, char** argv, std::string geometry) {
  std::filesystem::path output;
  std::filesystem::path implementationEvents;
  std::string implementationId = "pipe_bend.90_degree.occ_native";
  double meshSize = 0.25;
  double mshVersion = 4.1;
  for (int i = 2; i < argc; ++i) {
    const std::string option = argv[i];
    if (i + 1 >= argc) throw std::invalid_argument("missing value for " + option);
    const std::string value = argv[++i];
    if (option == "--output") output = value;
    else if (option == "--mesh-size") meshSize = std::stod(value);
    else if (option == "--msh-version") mshVersion = std::stod(value);
    else if (option == "--events") implementationEvents = value;
    else if (option == "--implementation-id") implementationId = value;
    else if (option == "--stage-id") { if (value != "source_geometry_generation") throw std::invalid_argument("unsupported OCC GEO stage id: " + value); }
    else if (option == "--geometry") geometry = value;
    else throw std::invalid_argument("unknown OCC GEO option: " + option);
  }
  if (output.empty()) throw std::invalid_argument("OCC GEO operation requires --output");
  if (!std::isfinite(meshSize) || meshSize <= 0.0)
    throw std::invalid_argument("--mesh-size must be positive and finite");
  if (mshVersion != 2.2 && mshVersion != 4.1)
    throw std::invalid_argument("--msh-version must be 2.2 or 4.1");
  if (geometry != "pipe-bend" && geometry != "s-bend")
    throw std::invalid_argument("unsupported OCC GEO geometry: " + geometry);

  std::optional<ImplementationStageScope> implementationStage;
  if (!implementationEvents.empty())
    implementationStage.emplace(implementationEvents, "source_geometry_generation",
        "Native C++ OCC geometry generation started.", nullptr, implementationId);
  const double radius = 0.5;
  struct Station { V center; V tangent; };
  std::vector<Station> stations;
  if (geometry == "s-bend") {
    ONEFLOW::SBendParameters parameters;
    const auto centerline = ONEFLOW::BuildSBendCenterline(parameters);
    stations.reserve(centerline.size());
    for (const auto& station : centerline)
      stations.push_back({station.center, station.tangent});
  } else {
    const double bendRadius = 1.0, inletLength = 1.5, outletLength = 1.5;
    const int bendDivisions = 24;
    for (int i = 0; i <= 12; ++i) {
      const double x = -inletLength + inletLength * static_cast<double>(i) / 12.0;
      stations.push_back({{x, 0.0, 0.0}, {1.0, 0.0, 0.0}});
    }
    for (int i = 1; i <= bendDivisions; ++i) {
      const double phi = (pi / 2.0) * static_cast<double>(i) / bendDivisions;
      stations.push_back({
        {bendRadius * std::sin(phi), bendRadius * (1.0 - std::cos(phi)), 0.0},
        {std::cos(phi), std::sin(phi), 0.0}});
    }
    for (int i = 1; i <= 12; ++i) {
      const double distance = outletLength * static_cast<double>(i) / 12.0;
      stations.push_back({
        {bendRadius, bendRadius + distance, 0.0}, {0.0, 1.0, 0.0}});
    }
  }
  const V start = stations.front().center;
  const V end = stations.back().center;
  const V startTangent = stations.front().tangent;
  const V endTangent = stations.back().tangent;
  std::filesystem::create_directories(output.parent_path());
  std::ofstream geo(output);
  if (!geo) throw std::runtime_error("cannot open OCC GEO output");
  geo << std::setprecision(17)
      << "SetFactory(\"OpenCASCADE\");\n"
      << "Mesh.MeshSizeMin = " << meshSize << ";\n"
      << "Mesh.MeshSizeMax = " << meshSize << ";\n"
      << "Mesh.MeshSizeFromCurvature = 20;\n"
      << "Mesh.MshFileVersion = " << mshVersion << ";\n";
  std::vector<int> pointTags;
  for (std::size_t i = 0; i < stations.size(); ++i) {
    const int tag = 1001 + static_cast<int>(i);
    pointTags.push_back(tag);
    const V p = stations[i].center;
    geo << "Point(" << tag << ") = {" << p[0] << ", " << p[1] << ", " << p[2]
        << ", " << meshSize << "};\n";
  }
  geo << "Spline(1001) = {";
  for (std::size_t i = 0; i < pointTags.size(); ++i) {
    if (i) geo << ", ";
    geo << pointTags[i];
  }
  geo << "};\nWire(1001) = {1001};\n"
      << "Disk(1000) = {" << start[0] << ", " << start[1] << ", " << start[2]
      << ", " << radius << ", " << radius << "};\n"
      << "Rotate {{0, 1, 0}, {" << start[0] << ", " << start[1] << ", "
      << start[2] << "}, Pi/2} { Surface{1000}; }\n"
      << "pipe[] = Extrude { Surface{1000}; } Using Wire {1001};\n"
      << "fluid[] = Volume{:};\n"
      << "boundary[] = Abs(Boundary{ Volume{fluid[]}; });\n"
      << "Delete { Surface{1000}; }\n"
      << "boundary[] = Abs(Boundary{ Volume{fluid[]}; });\n";
  const double eps = std::max(1.0e-4, radius * 1.0e-2);
  const double search = 2.5 * radius;
  auto writeEndSelector = [&](const char* name, const V& center, const V& tangent) {
    const int axis = std::abs(tangent[0]) >= std::abs(tangent[1]) ? 0 : 1;
    V lower{}, upper{};
    for (int coordinate = 0; coordinate < 3; ++coordinate) {
      const double halfWidth = coordinate == axis ? eps : search;
      lower[coordinate] = center[coordinate] - halfWidth;
      upper[coordinate] = center[coordinate] + halfWidth;
    }
    geo << name << "[] = Surface In BoundingBox{"
        << lower[0] << ", " << lower[1] << ", " << lower[2] << ", "
        << upper[0] << ", " << upper[1] << ", " << upper[2] << "};\n";
  };
  writeEndSelector("inlet", start, startTangent);
  writeEndSelector("outlet", end, endTangent);
  geo << "wall[] = boundary[];\nwall[] -= inlet[];\nwall[] -= outlet[];\n"
      << "Physical Surface(\"wall\", 1) = {wall[]};\n"
      << "Physical Surface(\"inflow\", 2) = {inlet[]};\n"
      << "Physical Surface(\"outflow\", 3) = {outlet[]};\n"
      << "Physical Volume(\"fluid_domain\", 1) = {fluid[]};\n";
  geo.close();
  if (!geo) throw std::runtime_error("failed writing OCC GEO description");
  if (implementationStage)
    implementationStage->Complete("PASS", "Native C++ OCC geometry generation completed.");
  std::cout << "PASS: wrote inspectable " << geometry << " OCC geometry " << output << '\n';
  return 0;
}

int run_cut(int argc, char** argv) {
  std::filesystem::path input;
  std::filesystem::path outputDirectory;
  std::filesystem::path implementationEvents;
  std::filesystem::path configPath;
  ONEFLOW::StlSurfaceCutOptions options;
  std::string implementationId = "generic_planar_cut.cpp";
  std::string stageId = "surface_cut";
  std::string units = "m";
  double pipeInletLength = 0.0, pipeDiffuserLength = 0.0, pipeOutletLength = 0.0;
  int pipeInletDivisions = 0, pipeOutletDivisions = 0;
  bool havePipeInletLength = false, havePipeDiffuserLength = false,
       havePipeOutletLength = false, havePipeInletDivisions = false,
       havePipeOutletDivisions = false;
  bool haveInletPoint = false, haveInletNormal = false;
  bool haveOutletPoint = false, haveOutletNormal = false;

  auto readVector = [&](int& index, const std::string& option) {
    V value{};
    for (double& component : value) {
      if (index + 1 >= argc)
        throw std::invalid_argument("missing three coordinates for " + option);
      component = std::stod(argv[++index]);
    }
    return value;
  };

  for (int i = 2; i < argc; ++i) {
    const std::string option = argv[i];
    auto value = [&]() {
      if (i + 1 >= argc) throw std::invalid_argument("missing value for " + option);
      return std::string(argv[++i]);
    };
    if (option == "--input") input = value();
    else if (option == "--output-directory") outputDirectory = value();
    else if (option == "--config") configPath = value();
    else if (option == "--events") implementationEvents = value();
    else if (option == "--implementation-id") implementationId = value();
    else if (option == "--stage-id") stageId = value();
    else if (option == "--inlet-length") {
      pipeInletLength = std::stod(value()); havePipeInletLength = true;
    } else if (option == "--diffuser-length") {
      pipeDiffuserLength = std::stod(value()); havePipeDiffuserLength = true;
    } else if (option == "--outlet-length") {
      pipeOutletLength = std::stod(value()); havePipeOutletLength = true;
    } else if (option == "--inlet-divisions") {
      pipeInletDivisions = std::stoi(value()); havePipeInletDivisions = true;
    } else if (option == "--outlet-divisions") {
      pipeOutletDivisions = std::stoi(value()); havePipeOutletDivisions = true;
    } else if (option == "--export-request") { /* retained legacy no-op flag */ }
    else if (option == "--inlet-point") {
      options.inlet.point = readVector(i, option); haveInletPoint = true;
    } else if (option == "--inlet-normal") {
      options.inlet.normal = readVector(i, option); haveInletNormal = true;
    } else if (option == "--outlet-point") {
      options.outlet.point = readVector(i, option); haveOutletPoint = true;
    } else if (option == "--outlet-normal") {
      options.outlet.normal = readVector(i, option); haveOutletNormal = true;
    } else if (option == "--inlet-keep") {
      const std::string keep = value();
      if (keep != "positive" && keep != "negative")
        throw std::invalid_argument("--inlet-keep must be positive or negative");
      options.inlet.keepPositive = keep == "positive";
    } else if (option == "--outlet-keep") {
      const std::string keep = value();
      if (keep != "positive" && keep != "negative")
        throw std::invalid_argument("--outlet-keep must be positive or negative");
      options.outlet.keepPositive = keep == "positive";
    } else if (option == "--tolerance") {
      options.tolerance = std::stod(value());
    } else if (option == "--units") {
      units = value();
    } else {
      throw std::invalid_argument("unknown cut option: " + option);
    }
  }

  if (input.empty() || outputDirectory.empty())
    throw std::invalid_argument("cut requires --input and --output-directory");
  input = std::filesystem::absolute(input);
  outputDirectory = std::filesystem::absolute(outputDirectory);
  if (!implementationEvents.empty())
    implementationEvents = std::filesystem::absolute(implementationEvents);
  if (implementationId.empty() || stageId.empty())
    throw std::invalid_argument("cut implementation and stage IDs must not be empty");
  std::optional<ImplementationStageScope> implementationStage;
  if (!implementationEvents.empty())
    implementationStage.emplace(
        implementationEvents, stageId, "Native C++ two-plane STL cutting started.",
        nullptr, implementationId);

  if (!configPath.empty()) {
    std::ifstream configStream(configPath);
    if (!configStream)
      throw std::runtime_error("cannot open generic cut configuration: " + configPath.string());
    const nlohmann::json config = nlohmann::json::parse(configStream);
    const auto& stations = config.at("geometry").at("stations");
    if (!stations.is_array() || stations.size() < 2)
      throw std::invalid_argument("generic cut config requires at least two geometry stations");
    const auto& first = stations.at(0);
    const auto& second = stations.at(1);
    const auto& penultimate = stations.at(stations.size() - 2);
    const auto& last = stations.at(stations.size() - 1);
    auto coordinate = [](const nlohmann::json& station, const char* field) {
      const auto& value = station.at(field);
      if (!value.is_number())
        throw std::invalid_argument(std::string("station ") + field + " must be numeric");
      const double result = value.get<double>();
      if (!std::isfinite(result))
        throw std::invalid_argument(std::string("station ") + field + " must be finite");
      return result;
    };
    auto divisions = [](const nlohmann::json& station, const char* label) {
      const auto found = station.find("divisions_to_next");
      if (found == station.end()) return 1;
      if (!found->is_number_integer())
        throw std::invalid_argument(std::string(label) + " divisions_to_next must be an integer");
      const int result = found->get<int>();
      if (result < 1)
        throw std::invalid_argument(std::string(label) + " divisions_to_next must be positive");
      return result;
    };
    const double x0 = coordinate(first, "x");
    const double x1 = coordinate(second, "x");
    const double x2 = coordinate(penultimate, "x");
    const double x3 = coordinate(last, "x");
    const int inletDivisions = divisions(first, "inlet");
    const int outletDivisions = divisions(penultimate, "outlet");
    const double inletX = x0 + (x1 - x0) / static_cast<double>(inletDivisions);
    const double outletX = x3 - (x3 - x2) / static_cast<double>(outletDivisions);
    if (!(inletX < outletX))
      throw std::invalid_argument("generic cut inlet and outlet planes must be strictly ordered");
    options.inlet.point = {inletX, 0.0, 0.0};
    options.inlet.normal = {1.0, 0.0, 0.0};
    options.inlet.keepPositive = true;
    options.outlet.point = {outletX, 0.0, 0.0};
    options.outlet.normal = {1.0, 0.0, 0.0};
    options.outlet.keepPositive = false;
    haveInletPoint = haveInletNormal = haveOutletPoint = haveOutletNormal = true;
    units = config.value("units", units);
  }
  const bool anyPipeCutParameter =
      havePipeInletLength || havePipeDiffuserLength || havePipeOutletLength ||
      havePipeInletDivisions || havePipeOutletDivisions;
  if (anyPipeCutParameter) {
    if (havePipeInletLength != havePipeDiffuserLength ||
        havePipeInletLength != havePipeOutletLength ||
        havePipeInletLength != havePipeInletDivisions ||
        havePipeInletLength != havePipeOutletDivisions)
      throw std::invalid_argument(
          "variable-section-pipe cut requires all five length/division parameters");
    if (!std::isfinite(pipeInletLength) || !std::isfinite(pipeDiffuserLength) ||
        !std::isfinite(pipeOutletLength) || pipeInletLength <= 0.0 ||
        pipeDiffuserLength <= 0.0 || pipeOutletLength <= 0.0 ||
        pipeInletDivisions < 1 || pipeOutletDivisions < 1)
      throw std::invalid_argument("variable-section-pipe cut parameters must be positive and finite");
    if (!configPath.empty())
      throw std::invalid_argument("cut accepts either --config or variable-section-pipe parameters, not both");
    const double inletX =
        -pipeInletLength + pipeInletLength / static_cast<double>(pipeInletDivisions);
    const double outletX =
        pipeDiffuserLength + pipeOutletLength -
        pipeOutletLength / static_cast<double>(pipeOutletDivisions);
    if (!(inletX < outletX))
      throw std::invalid_argument("variable-section-pipe cut planes must be strictly ordered");
    options.inlet.point = {inletX, 0.0, 0.0};
    options.inlet.normal = {1.0, 0.0, 0.0};
    options.inlet.keepPositive = true;
    options.outlet.point = {outletX, 0.0, 0.0};
    options.outlet.normal = {1.0, 0.0, 0.0};
    options.outlet.keepPositive = false;
    haveInletPoint = haveInletNormal = haveOutletPoint = haveOutletNormal = true;
  }
  if (!haveInletPoint || !haveInletNormal ||
      !haveOutletPoint || !haveOutletNormal) {
    throw std::invalid_argument(
        "cut requires either --config or inlet/outlet points and normals");
  }
  if (units != "m" && units != "mm" && units != "cm" && units != "in")
    throw std::invalid_argument("--units must be one of m, mm, cm, in");

  const auto root = find_repository_root();
  const auto target = std::filesystem::weakly_canonical(outputDirectory);
  const auto relative = target.lexically_relative(root);
  if (!relative.empty() && *relative.begin() != std::filesystem::path(".."))
    throw std::invalid_argument("cut output must be outside the current source working tree");

  const ONEFLOW::StlMesh source = ONEFLOW::StlMeshReader::Read(input.string());
  ONEFLOW::StlCutRequest request;
  request.planes = {
      ONEFLOW::StlCutPlane{options.inlet.point, options.inlet.normal,
                           options.inlet.keepPositive, "inlet"},
      ONEFLOW::StlCutPlane{options.outlet.point, options.outlet.normal,
                           options.outlet.keepPositive, "outlet"}};
  ONEFLOW::SetStlCutRegionAssignments(request, {
      {"inlet", "inlet_port", "inflow"},
      {"outlet", "outlet_port", "outflow"}});
  request.tolerance = options.tolerance;
  request.generateCaps = options.capBoundaries;
  const ONEFLOW::StlCutResult result =
      ONEFLOW::ExecuteStlCutRequest(source, request);
  ONEFLOW::StlCutExportOptions exportOptions;
  exportOptions.outputDirectory = outputDirectory;
  exportOptions.inputStl = input;
  exportOptions.operation = "generic_stl_surface_cut";
  exportOptions.regionFileNames = {
      {"inflow", "inflow.stl"}, {"outflow", "outflow.stl"}};
  exportOptions.subregionFileNames = {
      {"inlet_port", "inlet.stl"}, {"outlet_port", "outlet.stl"}};
  exportOptions.reportMetadata = {
      {"analytic_geometry_metadata_read", false},
      {"source_region_manifest_read", false},
      {"units", units},
      {"inlet_loop_vertex_count", result.planeResults.at("inlet").boundaryLoop.size()},
      {"outlet_loop_vertex_count", result.planeResults.at("outlet").boundaryLoop.size()},
      {"caps", {
          {"inlet_port", {
              {"generated", !result.planeResults.at("inlet").capReusedFromSource},
              {"reused_from_source", result.planeResults.at("inlet").capReusedFromSource},
              {"omitted", false}, {"region", "inflow"}}},
          {"outlet_port", {
              {"generated", !result.planeResults.at("outlet").capReusedFromSource},
              {"reused_from_source", result.planeResults.at("outlet").capReusedFromSource},
              {"omitted", false}, {"region", "outflow"}}}}}};
  const auto exported = ONEFLOW::ExportStlCutResult(
      source, request, result, exportOptions);
  if (implementationStage)
    implementationStage->Complete(
        "PASS", "Native C++ two-plane STL cutting and export completed.");
  std::cout << "PASS: generic circular cut wrote " << exported.closedSurfaceFile
            << " (" << result.closedSurface.triangles.size() << " triangles)\n";
  return 0;
}

int run_cut_three(int argc, char** argv) {
  std::filesystem::path implementationEvents;
  std::filesystem::path cutSurfaceExportEvents;
  std::string pipelineDefinitionId, executionId, parentExecutionId,
              rootExecutionId, componentId;
  std::filesystem::path input;
  std::filesystem::path outputDirectory;
  std::filesystem::path configuredRequestPath;
  std::optional<ONEFLOW::StlCutRequest> configuredRequest;
  bool configuredRequestHasTolerance = false;
  nlohmann::json configuredCaseMetadata = nlohmann::json::object();
  bool writeExportRequest = false;
  V leftPoint{}, leftNormal{1.0, 0.0, 0.0};
  V rightPoint{}, rightNormal{1.0, 0.0, 0.0};
  V branchPoint{}, branchNormal{0.0, 0.0, 1.0};
  bool haveLeftPoint = false, haveLeftNormal = false;
  bool haveRightPoint = false, haveRightNormal = false;
  bool haveBranchPoint = false, haveBranchNormal = false;
  bool leftKeepPositive = true, rightKeepPositive = false, branchKeepPositive = false;
  double tolerance = 0.0;
  bool haveTolerance = false;
  bool squareDuctDefaults = false;
  bool haveMainDiameter = false, haveBranchDiameter = false;
  bool haveMainInletLength = false, haveMainOutletLength = false;
  bool haveBranchInletLength = false;
  double mainDiameter = 0.0, branchDiameter = 0.0;
  double mainInletLength = 0.0, mainOutletLength = 0.0, branchInletLength = 0.0;
  double cutInsetDiameterFactor = 0.5;
  bool haveCutInsetDiameterFactor = false;
  std::string operatingMode = "main_left_branch_inlets";
  std::string stageId = "three_plane_cut";
  std::string units = "m";

  auto readVector = [&](int& index, const std::string& option) {
    V value{};
    for (double& component : value) {
      if (index + 1 >= argc)
        throw std::invalid_argument("missing three coordinates for " + option);
      component = std::stod(argv[++index]);
    }
    return value;
  };
  auto readKeep = [&](const std::string& option, bool& keepPositive) {
    if (option != "positive" && option != "negative")
      throw std::invalid_argument("keep direction must be positive or negative");
    keepPositive = option == "positive";
  };

  for (int i = 2; i < argc; ++i) {
    const std::string option = argv[i];
    auto value = [&]() {
      if (i + 1 >= argc)
        throw std::invalid_argument("missing value for " + option);
      return std::string(argv[++i]);
    };
    if (option == "--input") input = value();
    else if (option == "--output-directory") outputDirectory = value();
    else if (option == "--request") configuredRequestPath = value();
    else if (option == "--events") implementationEvents = value();
    else if (option == "--export-events") cutSurfaceExportEvents = value();
    else if (option == "--stage-id") stageId = value();
    else if (option == "--pipeline-definition-id") pipelineDefinitionId = value();
    else if (option == "--execution-id") executionId = value();
    else if (option == "--parent-execution-id") parentExecutionId = value();
    else if (option == "--root-execution-id") rootExecutionId = value();
    else if (option == "--component-id") componentId = value();
    else if (option == "--export-request") writeExportRequest = true;
    else if (option == "--main-left-point") {
      leftPoint = readVector(i, option); haveLeftPoint = true;
    } else if (option == "--main-left-normal") {
      leftNormal = readVector(i, option); haveLeftNormal = true;
    } else if (option == "--main-left-keep") {
      readKeep(value(), leftKeepPositive);
    } else if (option == "--main-right-point") {
      rightPoint = readVector(i, option); haveRightPoint = true;
    } else if (option == "--main-right-normal") {
      rightNormal = readVector(i, option); haveRightNormal = true;
    } else if (option == "--main-right-keep") {
      readKeep(value(), rightKeepPositive);
    } else if (option == "--branch-point") {
      branchPoint = readVector(i, option); haveBranchPoint = true;
    } else if (option == "--branch-normal") {
      branchNormal = readVector(i, option); haveBranchNormal = true;
    } else if (option == "--branch-keep") {
      readKeep(value(), branchKeepPositive);
    } else if (option == "--main-diameter") {
      mainDiameter = std::stod(value()); haveMainDiameter = true;
    } else if (option == "--branch-diameter") {
      branchDiameter = std::stod(value()); haveBranchDiameter = true;
    } else if (option == "--main-inlet-length") {
      mainInletLength = std::stod(value()); haveMainInletLength = true;
    } else if (option == "--main-outlet-length") {
      mainOutletLength = std::stod(value()); haveMainOutletLength = true;
    } else if (option == "--branch-inlet-length") {
      branchInletLength = std::stod(value()); haveBranchInletLength = true;
    } else if (option == "--cut-inset-diameter-factor") {
      cutInsetDiameterFactor = std::stod(value()); haveCutInsetDiameterFactor = true;
    } else if (option == "--operating-mode") {
      operatingMode = value();
    } else if (option == "--case") {
      const std::string caseName = value();
      if (caseName != "square_duct")
        throw std::invalid_argument("unsupported three-plane cut case: " + caseName);
      squareDuctDefaults = true;
    } else if (option == "--tolerance") {
      tolerance = std::stod(value());
      haveTolerance = true;
    } else if (option == "--units") {
      units = value();
    } else {
      throw std::invalid_argument("unknown three-plane cut option: " + option);
    }
  }

  if (input.empty() || outputDirectory.empty())
    throw std::invalid_argument("cut-three requires --input and --output-directory");
  if (!configuredRequestPath.empty()) {
    if (squareDuctDefaults || haveLeftPoint || haveLeftNormal ||
        haveRightPoint || haveRightNormal || haveBranchPoint || haveBranchNormal ||
        haveMainDiameter || haveBranchDiameter || haveMainInletLength ||
        haveMainOutletLength || haveBranchInletLength) {
      throw std::invalid_argument(
          "a JSON cut request cannot be combined with legacy plane or geometry arguments");
    }
    configuredRequestPath = fs::absolute(configuredRequestPath);
    configuredRequest = ONEFLOW::ReadStlCutRequestJson(configuredRequestPath.string());
    const nlohmann::json requestDocument =
        nlohmann::json::parse(read_bytes(configuredRequestPath));
    configuredRequestHasTolerance = requestDocument.contains("tolerance");
    if (requestDocument.contains("case_metadata")) {
      if (!requestDocument.at("case_metadata").is_object())
        throw std::invalid_argument("cut request case_metadata must be a JSON object");
      configuredCaseMetadata = requestDocument.at("case_metadata");
    }
    if (configuredRequest->planes.size() != 3)
      throw std::invalid_argument(
          "the cut-three compatibility adapter requires exactly three named planes");
    if (!configuredRequest->generateCaps)
      throw std::invalid_argument("the cut-three compatibility adapter requires generated caps");
    if (ONEFLOW::GetStlCutRegionAssignments(*configuredRequest).size() != 3)
      throw std::invalid_argument(
          "the cut-three compatibility adapter requires one region assignment per plane");
    std::set<std::string> assignedPlanes;
    std::set<std::string> parentRegions;
    for (const auto& assignment : ONEFLOW::GetStlCutRegionAssignments(*configuredRequest)) {
      assignedPlanes.insert(assignment.planeName);
      parentRegions.insert(assignment.parentRegion);
    }
    if (assignedPlanes.size() != 3 ||
        !assignedPlanes.contains("main_left") ||
        !assignedPlanes.contains("main_right") ||
        !assignedPlanes.contains("branch") ||
        parentRegions != std::set<std::string>{"inflow", "outflow"}) {
      throw std::invalid_argument(
          "cut-three JSON requests must map all three named ports to inflow/outflow regions");
    }
    std::map<std::string, ONEFLOW::StlCutPlane> planesByName;
    for (const auto& plane : configuredRequest->planes)
      planesByName.emplace(plane.name, plane);
    const auto assignPlane = [&](const std::string& name, V& point, V& normal,
                                 bool& keepPositive, bool& havePoint, bool& haveNormal) {
      const auto found = planesByName.find(name);
      if (found == planesByName.end())
        throw std::invalid_argument("cut-three JSON request is missing plane: " + name);
      point = found->second.point;
      normal = found->second.normal;
      keepPositive = found->second.keepPositive;
      havePoint = haveNormal = true;
    };
    assignPlane("main_left", leftPoint, leftNormal, leftKeepPositive,
                haveLeftPoint, haveLeftNormal);
    assignPlane("main_right", rightPoint, rightNormal, rightKeepPositive,
                haveRightPoint, haveRightNormal);
    assignPlane("branch", branchPoint, branchNormal, branchKeepPositive,
                haveBranchPoint, haveBranchNormal);
    tolerance = configuredRequest->tolerance;
    haveTolerance = configuredRequestHasTolerance;
  }
  if (squareDuctDefaults) {
    if (haveLeftPoint || haveLeftNormal || haveRightPoint || haveRightNormal ||
        haveBranchPoint || haveBranchNormal)
      throw std::invalid_argument("square_duct cut planes are defined by the native case contract");
    leftPoint = {-2.0, 0.0, 0.0};
    leftNormal = {1.0, 0.0, 0.0};
    rightPoint = {2.0, 0.0, 0.0};
    rightNormal = {1.0, 0.0, 0.0};
    branchPoint = {0.0, 0.0, 2.5};
    branchNormal = {0.0, 0.0, 1.0};
    haveLeftPoint = haveLeftNormal = true;
    haveRightPoint = haveRightNormal = true;
    haveBranchPoint = haveBranchNormal = true;
  }
  const bool haveAnyTjunctionGeometry =
      haveMainDiameter || haveBranchDiameter || haveMainInletLength ||
      haveMainOutletLength || haveBranchInletLength || haveCutInsetDiameterFactor;
  if (haveAnyTjunctionGeometry) {
    if (squareDuctDefaults || haveLeftPoint || haveLeftNormal ||
        haveRightPoint || haveRightNormal || haveBranchPoint || haveBranchNormal)
      throw std::invalid_argument(
          "parameter-derived T-junction planes cannot be combined with explicit planes or --case");
    if (!haveMainDiameter || !haveBranchDiameter || !haveMainInletLength ||
        !haveMainOutletLength || !haveBranchInletLength)
      throw std::invalid_argument(
          "parameter-derived T-junction planes require both diameters and all three port lengths");
    const auto requirePositiveFinite = [](double value, const char* label) {
      if (!std::isfinite(value) || value <= 0.0)
        throw std::invalid_argument(std::string(label) + " must be positive and finite");
    };
    requirePositiveFinite(mainDiameter, "--main-diameter");
    requirePositiveFinite(branchDiameter, "--branch-diameter");
    requirePositiveFinite(mainInletLength, "--main-inlet-length");
    requirePositiveFinite(mainOutletLength, "--main-outlet-length");
    requirePositiveFinite(branchInletLength, "--branch-inlet-length");
    if (!std::isfinite(cutInsetDiameterFactor) || cutInsetDiameterFactor < 0.0)
      throw std::invalid_argument(
          "--cut-inset-diameter-factor must be finite and non-negative");
    const double mainInset = cutInsetDiameterFactor * mainDiameter;
    const double branchInset = cutInsetDiameterFactor * branchDiameter;
    if (!std::isfinite(mainInset) || !std::isfinite(branchInset))
      throw std::invalid_argument("cut inset distances must be finite");
    leftPoint = {-mainInletLength + mainInset, 0.0, 0.0};
    rightPoint = {mainOutletLength - mainInset, 0.0, 0.0};
    branchPoint = {0.0, 0.0, branchInletLength - branchInset};
    if (!(leftPoint[0] < rightPoint[0]) || branchPoint[2] <= 0.0)
      throw std::invalid_argument(
          "cut inset collapses or reverses one or more T-junction ports");
    leftNormal = {1.0, 0.0, 0.0};
    rightNormal = {1.0, 0.0, 0.0};
    branchNormal = {0.0, 0.0, 1.0};
    leftKeepPositive = true;
    rightKeepPositive = false;
    branchKeepPositive = false;
    haveLeftPoint = haveLeftNormal = true;
    haveRightPoint = haveRightNormal = true;
    haveBranchPoint = haveBranchNormal = true;
  }
  if (!haveLeftPoint || !haveLeftNormal || !haveRightPoint || !haveRightNormal ||
      !haveBranchPoint || !haveBranchNormal)
    throw std::invalid_argument(
        "cut-three requires point/normal for all ports, --case square_duct, or complete T-junction dimensions");
  if (operatingMode != "main_left_branch_inlets" &&
      operatingMode != "main_inlets" && operatingMode != "branch_inlet")
    throw std::invalid_argument("unsupported three-port T-junction operating mode");
  if (haveTolerance && (!std::isfinite(tolerance) || tolerance <= 0.0))
    throw std::invalid_argument("three-plane cut tolerance must be positive and finite");
  if (units != "m" && units != "mm" && units != "cm" && units != "in")
    throw std::invalid_argument("--units must be one of m, mm, cm, in");
  for (const double coordinate : {
      leftPoint[0], leftPoint[1], leftPoint[2],
      rightPoint[0], rightPoint[1], rightPoint[2],
      branchPoint[0], branchPoint[1], branchPoint[2]}) {
    if (!std::isfinite(coordinate))
      throw std::invalid_argument("three-plane cut points must be finite");
  }

  auto normalize = [](const V& normal, const char* label) {
    const double length = norm(normal);
    if (!std::isfinite(length) || length <= 1.0e-15)
      throw std::invalid_argument(std::string("invalid ") + label + " normal");
    return mul(normal, 1.0 / length);
  };
  leftNormal = normalize(leftNormal, "main-left");
  rightNormal = normalize(rightNormal, "main-right");
  branchNormal = normalize(branchNormal, "branch");

  input = std::filesystem::absolute(input);
  outputDirectory = std::filesystem::absolute(outputDirectory);
  const auto root = find_repository_root();
  const auto target = std::filesystem::weakly_canonical(outputDirectory);
  const auto relative = target.lexically_relative(root);
  if (!relative.empty() && *relative.begin() != std::filesystem::path(".."))
    throw std::invalid_argument("cut output must be outside the current source working tree");

  std::optional<ONEFLOW::PipelineExecutionContext> executionContext;
  std::optional<ONEFLOW::PipelineExecutionContext> exportExecutionContext;
  if (!executionId.empty() || !pipelineDefinitionId.empty() ||
      !parentExecutionId.empty() || !rootExecutionId.empty() || !componentId.empty()) {
    executionContext = ONEFLOW::PipelineExecutionContext{
        pipelineDefinitionId, executionId, parentExecutionId,
        rootExecutionId, componentId};
    executionContext->Validate();
    exportExecutionContext = executionContext->CreateChild(
        "oneflow.mesh.stl.cut_surface_export", "cut_surface_export");
  }
  ImplementationStageScope implementationStage(
      implementationEvents, stageId,
      "Native C++ three-plane STL cutting started.",
      executionContext ? &*executionContext : nullptr);
  const ONEFLOW::StlMesh source = ONEFLOW::StlMeshReader::Read(input.string());
  const bool toleranceDerived = !haveTolerance;
  double float32Ulp = 0.0;
  double representationError = 0.0;
  double arithmeticError = 0.0;
  double protectedFeature = 0.0;
  double arithmeticScale = 0.0;
  double boundingBoxDiagonal = 0.0;
  double coordinateMagnitude = 0.0;
  for (const auto& triangle : source.triangles) {
    for (const V& point : triangle.vertices) {
      for (const double coordinate : point) {
        if (!std::isfinite(coordinate))
          throw std::runtime_error("source STL contains a non-finite coordinate");
        coordinateMagnitude = std::max(coordinateMagnitude, std::abs(coordinate));
      }
    }
  }
  if (!haveTolerance) {
    if (source.triangles.empty())
      throw std::runtime_error("cannot derive cut tolerance from an empty STL");
    V lower{std::numeric_limits<double>::infinity(),
            std::numeric_limits<double>::infinity(),
            std::numeric_limits<double>::infinity()};
    V upper{-std::numeric_limits<double>::infinity(),
            -std::numeric_limits<double>::infinity(),
            -std::numeric_limits<double>::infinity()};
    double minimumEdge = std::numeric_limits<double>::infinity();
    double minimumAltitude = std::numeric_limits<double>::infinity();
    for (const auto& triangle : source.triangles) {
      for (const V& point : triangle.vertices) {
        for (std::size_t axis = 0; axis < 3; ++axis) {
          lower[axis] = std::min(lower[axis], point[axis]);
          upper[axis] = std::max(upper[axis], point[axis]);

        }
      }
      const V a = triangle.vertices[0];
      const V b = triangle.vertices[1];
      const V d = triangle.vertices[2];
      const double ab = norm(sub(b, a));
      const double bd = norm(sub(d, b));
      const double da = norm(sub(a, d));
      const double longest = std::max({ab, bd, da});
      const double twiceArea = norm(cross(sub(b, a), sub(d, a)));
      if (!std::isfinite(longest) || !std::isfinite(twiceArea) ||
          longest <= 0.0 || twiceArea <= 0.0)
        throw std::runtime_error("source STL contains a degenerate triangle");
      minimumEdge = std::min({minimumEdge, ab, bd, da});
      minimumAltitude = std::min(minimumAltitude, twiceArea / longest);
    }
    boundingBoxDiagonal = norm(sub(upper, lower));
    if (coordinateMagnitude > 0.0) {
      int exponent = 0;
      std::frexp(coordinateMagnitude, &exponent);
      float32Ulp = std::max(
          std::ldexp(1.0, exponent - 24),
          static_cast<double>(std::numeric_limits<float>::denorm_min()));
    }
    representationError = 0.5 * float32Ulp;
    arithmeticScale = std::max(boundingBoxDiagonal, coordinateMagnitude);
    if (!std::isfinite(arithmeticScale) || arithmeticScale <= 0.0)
      throw std::runtime_error("cannot derive cut tolerance from a degenerate STL coordinate scale");
    const double arithmeticUlp = std::nextafter(
        arithmeticScale, std::numeric_limits<double>::infinity()) - arithmeticScale;
    arithmeticError = 8.0 * arithmeticUlp;
    tolerance = std::max(representationError, arithmeticError);
    protectedFeature = std::min(minimumEdge, minimumAltitude);
    if (!std::isfinite(tolerance) || tolerance <= 0.0 ||
        !std::isfinite(protectedFeature) || protectedFeature <= 0.0 ||
        tolerance >= 0.1 * protectedFeature)
      throw std::runtime_error(
          "derived cut tolerance is incompatible with binary STL precision and source edge/altitude scales");
    std::cout << "Derived native cut tolerance " << std::setprecision(17)
              << tolerance << " (float32 representation bound " << representationError
              << ", double arithmetic bound " << arithmeticError
              << "); minimum protected edge/altitude " << protectedFeature << "\n";
  }
  // This T-junction command is a case-specific request adapter only.
  // All clipping and cap construction go through ExecuteStlCutRequest();
  // PlaneSetStlCutter remains the single internal clipping kernel.
  ONEFLOW::StlCutRequest cutRequest;
  if (configuredRequest) {
    cutRequest = *configuredRequest;
    cutRequest.tolerance = tolerance;
  } else {
    cutRequest.tolerance = tolerance;
    cutRequest.generateCaps = true;
    cutRequest.planes = {
        ONEFLOW::StlCutPlane{leftPoint, leftNormal, leftKeepPositive, "main_left"},
        ONEFLOW::StlCutPlane{rightPoint, rightNormal, rightKeepPositive, "main_right"},
        ONEFLOW::StlCutPlane{branchPoint, branchNormal, branchKeepPositive, "branch"}};
    if (operatingMode == "main_left_branch_inlets") {
      ONEFLOW::SetStlCutRegionAssignments(cutRequest, {
          {"main_left", "main_left_inflow", "inflow"},
          {"branch", "branch_inflow", "inflow"},
          {"main_right", "main_right_outflow", "outflow"}});
    } else if (operatingMode == "main_inlets") {
      ONEFLOW::SetStlCutRegionAssignments(cutRequest, {
          {"main_left", "main_left_inflow", "inflow"},
          {"main_right", "main_right_inflow", "inflow"},
          {"branch", "branch_outflow", "outflow"}});
    } else {
      ONEFLOW::SetStlCutRegionAssignments(cutRequest, {
          {"main_left", "main_left_outflow", "outflow"},
          {"main_right", "main_right_outflow", "outflow"},
          {"branch", "branch_inflow", "inflow"}});
    }
  }

  const ONEFLOW::StlCutResult cutResult =
      ONEFLOW::ExecuteStlCutRequest(source, cutRequest);
  const ONEFLOW::StlMesh& wall = cutResult.wall;

  struct NamedPatch {
    std::string parent;
    ONEFLOW::StlMesh mesh;
  };
  std::map<std::string, NamedPatch> subregions;
  for (const auto& assignment : ONEFLOW::GetStlCutRegionAssignments(cutRequest)) {
    const auto& planeResult = cutResult.planeResults.at(assignment.planeName);
    if (planeResult.cap.triangles.empty())
      throw std::runtime_error(
          "native PlaneSet cut produced an empty cap: " + assignment.subregionName);
    NamedPatch patch;
    patch.parent = assignment.parentRegion;
    patch.mesh = planeResult.cap;
    patch.mesh.header = assignment.subregionName;
    subregions.emplace(assignment.subregionName, std::move(patch));
  }

  ONEFLOW::StlMesh inflow;
  ONEFLOW::StlMesh outflow;
  inflow.header = "oneflow_oecd_nea_vattenfall_inflow";
  outflow.header = "oneflow_oecd_nea_vattenfall_outflow";
  for (const auto& [name, patch] : subregions) {
    auto& aggregate = patch.parent == "inflow" ? inflow : outflow;
    aggregate.triangles.insert(
        aggregate.triangles.end(),
        patch.mesh.triangles.begin(), patch.mesh.triangles.end());
  }
  if (inflow.triangles.empty() || outflow.triangles.empty())
    throw std::runtime_error("native PlaneSet cut must produce inflow and outflow patches");

  const ONEFLOW::StlMesh& closed = cutResult.closedSurface;

  std::filesystem::create_directories(outputDirectory);
  const auto closedPath = outputDirectory / "closed_surface.stl";
  const auto requestPath = outputDirectory / "surface_export_request.json";

  if (writeExportRequest) {
    auto findPortPatch = [&](const std::string& prefix) -> const ONEFLOW::StlMesh& {
      for (const auto& [name, patch] : subregions) {
        if (name.rfind(prefix + "_", 0) == 0) return patch.mesh;
      }
      throw std::runtime_error("native three-plane cut is missing port patch: " + prefix);
    };
    std::ofstream request(requestPath);
    if (!request) throw std::runtime_error("cannot write T-junction surface export request");
    request << std::setprecision(17)
      << "{\n  \"schema\": \"oneflow.tjunction-surface-export-request\",\n"
      << "  \"version\": 1,\n"
      << "  \"output\": \"" << json_escape(closedPath.string()) << "\",\n"
      << "  \"operating_mode\": \"" << operatingMode << "\",\n"
      << "  \"wall_faces\": ";
    auto writeFaces = [&](const ONEFLOW::StlMesh& patch) {
      request << "[";
      for (std::size_t faceIndex = 0; faceIndex < patch.triangles.size(); ++faceIndex) {
        if (faceIndex) request << ",";
        request << "[";
        for (std::size_t vertexIndex = 0; vertexIndex < 3; ++vertexIndex) {
          if (vertexIndex) request << ",";
          const V& point = patch.triangles[faceIndex].vertices[vertexIndex];
          request << "[" << point[0] << "," << point[1] << "," << point[2] << "]";
        }
        request << "]";
      }
      request << "]";
    };
    writeFaces(wall);
    request << ",\n  \"port_faces\": {\n    \"main_left\": ";
    writeFaces(findPortPatch("main_left"));
    request << ",\n    \"main_right\": ";
    writeFaces(findPortPatch("main_right"));
    request << ",\n    \"branch\": ";
    writeFaces(findPortPatch("branch"));
    request << "\n  }\n}\n";
    if (!request) throw std::runtime_error("failed writing T-junction surface export request");
  }

  ONEFLOW::StlCutExportOptions exportOptions;
  exportOptions.outputDirectory = outputDirectory;
  exportOptions.inputStl = input;
  exportOptions.requestJson = configuredRequestPath;
  exportOptions.operation = "native_cpp_generic_multi_plane_stl_surface_cut";
  exportOptions.regionFileNames = {
      {"inflow", "inflow.stl"}, {"outflow", "outflow.stl"}};
  for (const auto& assignment : ONEFLOW::GetStlCutRegionAssignments(cutRequest))
    exportOptions.subregionFileNames[assignment.subregionName] =
        assignment.subregionName + ".stl";
  exportOptions.reportMetadata = {
      {"analytic_geometry_metadata_read", false},
      {"source_region_manifest_read", false},
      {"operating_mode", operatingMode},
      {"cut_plane_definition", configuredRequest
          ? "json_plane_request"
          : (haveAnyTjunctionGeometry
              ? "native_tjunction_parameters" : "explicit_point_normal")},
      {"tolerance_derivation", toleranceDerived
          ? "binary_stl_float32_ulp_and_source_edge_altitude_guard" : "explicit"},
      {"float32_coordinate_ulp", float32Ulp},
      {"coordinate_magnitude", coordinateMagnitude},
      {"bounding_box_diagonal", boundingBoxDiagonal},
      {"arithmetic_scale", arithmeticScale},
      {"representation_error_bound", representationError},
      {"arithmetic_error_bound", arithmeticError},
      {"protected_minimum_feature", protectedFeature}};
  if (writeExportRequest)
    exportOptions.reportMetadata["artifacts"]["surface_export_request"] =
        "surface_export_request.json";

  nlohmann::json cuttingPlanes = nlohmann::json::object();
  for (const auto& plane : cutRequest.planes) {
    cuttingPlanes[plane.name] = {
        {"point", plane.point}, {"normal", plane.normal},
        {"keep", plane.keepPositive ? "positive" : "negative"}};
  }
  exportOptions.reportMetadata["cutting_planes"] = std::move(cuttingPlanes);
  if (configuredCaseMetadata.contains("cut_inset_diameter_factor"))
    exportOptions.reportMetadata["cut_inset_diameter_factor"] =
        configuredCaseMetadata.at("cut_inset_diameter_factor");
  else if (!configuredRequest && haveAnyTjunctionGeometry)
    exportOptions.reportMetadata["cut_inset_diameter_factor"] = cutInsetDiameterFactor;
  if (configuredCaseMetadata.contains("geometry_parameters"))
    exportOptions.reportMetadata["geometry_parameters"] =
        configuredCaseMetadata.at("geometry_parameters");
  else if (!configuredRequest && haveAnyTjunctionGeometry)
    exportOptions.reportMetadata["geometry_parameters"] = {
        {"main_diameter", mainDiameter},
        {"branch_diameter", branchDiameter},
        {"main_inlet_length", mainInletLength},
        {"main_outlet_length", mainOutletLength},
        {"branch_inlet_length", branchInletLength}};
  ImplementationStageScope cutSurfaceExportStage(
      cutSurfaceExportEvents.empty() ? implementationEvents : cutSurfaceExportEvents,
      "cut_surface_export",
      "Native C++ cut-surface artifact export started.",
      exportExecutionContext ? &*exportExecutionContext : nullptr);
  const auto exported = ONEFLOW::ExportStlCutResult(
      source, cutRequest, cutResult, exportOptions);
  cutSurfaceExportStage.Complete(
      "PASS", "Shared native C++ cut-surface artifact export completed.");

  if (writeExportRequest) {
    std::cout << "PASS: native C++ three-plane cut produced shared-exporter request "
              << requestPath << " (" << closed.triangles.size() << " triangles)\n";
  } else {
    std::cout << "PASS: native C++ three-plane cut wrote " << closedPath
              << " (" << closed.triangles.size() << " triangles)\n";
  }
  implementationStage.Complete(
      "PASS", "Native C++ three-plane STL cutting completed.");
  return 0;
}


int run_cut_request(int argc, char** argv) {
  fs::path inputPath, requestPath, outputDirectory, implementationEvents,
      cutSurfaceExportEvents;
  std::string implementationId = "generic_planar_cut.cpp";
  std::string stageId = "surface_cut";
  for (int i = 2; i < argc; ++i) {
    const std::string option = argv[i];
    if (i + 1 >= argc)
      throw std::invalid_argument("missing value for " + option);
    const std::string value = argv[++i];
    if (option == "--input") inputPath = value;
    else if (option == "--request") requestPath = value;
    else if (option == "--output-directory") outputDirectory = value;
    else if (option == "--events") implementationEvents = value;
    else if (option == "--export-events") cutSurfaceExportEvents = value;
    else if (option == "--implementation-id") implementationId = value;
    else if (option == "--stage-id") stageId = value;
    else throw std::invalid_argument("unknown cut-request option: " + option);
  }
  if (inputPath.empty() || requestPath.empty() || outputDirectory.empty())
    throw std::invalid_argument(
        "cut-request requires --input, --request and --output-directory");
  if (implementationId.empty() || stageId.empty())
    throw std::invalid_argument("cut-request implementation and stage IDs must not be empty");

  inputPath = fs::absolute(inputPath);
  requestPath = fs::absolute(requestPath);
  outputDirectory = fs::absolute(outputDirectory);
  if (!implementationEvents.empty()) implementationEvents = fs::absolute(implementationEvents);
  if (!cutSurfaceExportEvents.empty())
    cutSurfaceExportEvents = fs::absolute(cutSurfaceExportEvents);
  const fs::path root = find_repository_root();
  const fs::path relative = fs::weakly_canonical(outputDirectory).lexically_relative(root);
  if (!relative.empty() && *relative.begin() != fs::path(".."))
    throw std::invalid_argument(
        "cut-request output must be outside the current source working tree");

  std::unique_ptr<ImplementationStageScope> implementationStage;
  if (!implementationEvents.empty())
    implementationStage = std::make_unique<ImplementationStageScope>(
        implementationEvents, stageId,
        "Generic native C++ PlaneSet STL cut started.", nullptr, implementationId);

  const ONEFLOW::StlCutRequest request =
      ONEFLOW::ReadStlCutRequestJson(requestPath.string());
  const ONEFLOW::StlMesh source = ONEFLOW::StlMeshReader::Read(inputPath.string());
  const ONEFLOW::StlCutResult result =
      ONEFLOW::ExecuteStlCutRequest(source, request);
  ONEFLOW::StlCutExportOptions exportOptions;
  exportOptions.outputDirectory = outputDirectory;
  exportOptions.inputStl = inputPath;
  exportOptions.requestJson = requestPath;
  exportOptions.operation = "generic_cpp_plane_set_stl_surface_cut";
  exportOptions.regionFileNames = {
      {"inflow", "region_inflow.stl"}, {"outflow", "region_outflow.stl"}};
  // This entry point consumes only the source STL and explicit plane request.
  // Record the guarantee explicitly: independent validation rejects omissions.
  exportOptions.reportMetadata = {
      {"analytic_geometry_metadata_read", false},
      {"source_region_manifest_read", false}};
  std::unique_ptr<ImplementationStageScope> cutSurfaceExportStage;
  if (!cutSurfaceExportEvents.empty())
    cutSurfaceExportStage = std::make_unique<ImplementationStageScope>(
        cutSurfaceExportEvents, "cut_surface_export",
        "Native C++ cut-surface artifact export started.", nullptr, implementationId);
  const auto exported = ONEFLOW::ExportStlCutResult(
      source, request, result, exportOptions);
  if (cutSurfaceExportStage)
    cutSurfaceExportStage->Complete(
        "PASS", "Shared native C++ cut-surface artifact export completed.");
  const auto closedPath = exported.closedSurfaceFile;
  std::cout << "PASS: generic C++ PlaneSet cut wrote " << closedPath
            << " using " << request.planes.size() << " configured planes\\n";
  if (implementationStage)
    implementationStage->Complete(
        "PASS", "Generic native C++ PlaneSet STL cut and export completed.");
  return 0;
}

int run_validate_square_tee(int argc, char** argv) {
  std::filesystem::path meshPath, outputPath;
  std::string mode = "main_left_branch_inlets";
  for (int i = 2; i < argc; ++i) {
    const std::string option = argv[i];
    if (i + 1 >= argc) throw std::invalid_argument("missing value for " + option);
    const std::string value = argv[++i];
    if (option == "--mesh") meshPath = value;
    else if (option == "--output") outputPath = value;
    else if (option == "--operating-mode") mode = value;
    else throw std::invalid_argument("unknown square-tee validation option: " + option);
  }
  if (meshPath.empty()) throw std::invalid_argument("validate-square-tee requires --mesh");
  if (mode != "main_left_branch_inlets" && mode != "main_inlets" && mode != "branch_inlet")
    throw std::invalid_argument("unsupported square-tee operating mode");

  const ONEFLOW::GmshMesh mesh = ONEFLOW::ReadGmsh41AsciiMesh(read_bytes(meshPath));
  const ONEFLOW::GmshTetrahedralTopologyReport tetraTopology =
      ONEFLOW::ValidateGmshTetrahedralTopology(mesh);
  using Group = std::pair<int, std::string>;
  std::set<Group> actualGroups, expectedGroups{{2, "wall"}, {3, "fluid_domain"}};
  std::map<Group, std::size_t> groupCounts;
  for (const auto& item : mesh.physicalNames)
    actualGroups.emplace(item.first.first, item.second);
  if (mode == "main_left_branch_inlets") {
    expectedGroups.emplace(2, "main_left_inflow");
    expectedGroups.emplace(2, "main_right_outflow");
    expectedGroups.emplace(2, "branch_inflow");
  } else if (mode == "main_inlets") {
    expectedGroups.emplace(2, "main_left_inflow");
    expectedGroups.emplace(2, "main_right_inflow");
    expectedGroups.emplace(2, "branch_outflow");
  } else {
    expectedGroups.emplace(2, "main_left_outflow");
    expectedGroups.emplace(2, "main_right_outflow");
    expectedGroups.emplace(2, "branch_inflow");
  }
  for (const auto& element : mesh.elements) {
    if (element.entityDimension != 2 && element.entityDimension != 3) continue;
    const auto entity = mesh.entityPhysicalTags.find({element.entityDimension, element.entityTag});
    if (entity == mesh.entityPhysicalTags.end()) continue;
    for (const long long tag : entity->second) {
      const auto name = mesh.physicalNames.find({element.entityDimension, tag});
      if (name == mesh.physicalNames.end())
        throw std::runtime_error("Gmsh element references an unnamed Physical Group");
      ++groupCounts[{element.entityDimension, name->second}];
    }
  }
  if (actualGroups != expectedGroups)
    throw std::runtime_error("Square-tee Physical Groups do not match the native case contract");
  for (const auto& group : expectedGroups)
    if (groupCounts[group] == 0)
      throw std::runtime_error("Square-tee Physical Group is empty: " + group.second);

  using Point = std::array<double, 3>;
  auto pointFor = [&](long long tag) -> Point {
    const auto found = mesh.nodeTagToIndex.find(tag);
    if (found == mesh.nodeTagToIndex.end())
      throw std::runtime_error("Surface element references an unknown Gmsh node");
    return mesh.nodes.at(found->second).coordinates;
  };
  std::map<std::string, double> areas{
      {"y_min",0.0},{"y_max",0.0},{"x_min",0.0},{"x_max",0.0},
      {"z_min",0.0},{"z_main_top",0.0},{"branch_x_min",0.0},
      {"branch_x_max",0.0},{"branch_top",0.0}};
  Point lower{std::numeric_limits<double>::infinity(),std::numeric_limits<double>::infinity(),
              std::numeric_limits<double>::infinity()};
  Point upper{-std::numeric_limits<double>::infinity(),-std::numeric_limits<double>::infinity(),
              -std::numeric_limits<double>::infinity()};
  double coordinateMagnitude=0.0;
  std::vector<std::array<Point,3>> triangles;
  std::size_t tetrahedra=0, volumeElements=0;
  for (const auto& element : mesh.elements) {
    if (element.entityDimension==3) {
      ++volumeElements;
      if (element.type==4) ++tetrahedra;
    }
    if (element.entityDimension!=2) continue;
    if (element.type!=2 || element.nodeTags.size()!=3)
      throw std::runtime_error("Square-tee validation requires first-order TRI_3 boundary elements");
    std::array<Point,3> tri{pointFor(element.nodeTags[0]),pointFor(element.nodeTags[1]),
                           pointFor(element.nodeTags[2])};
    for (const Point& p : tri) for (std::size_t axis=0;axis<3;++axis) {
      lower[axis]=std::min(lower[axis],p[axis]);
      upper[axis]=std::max(upper[axis],p[axis]);
      coordinateMagnitude=std::max(coordinateMagnitude,std::abs(p[axis]));
    }
    triangles.push_back(tri);
  }
  if (triangles.empty() || tetrahedra==0 || volumeElements!=tetrahedra)
    throw std::runtime_error("Square-tee mesh must contain TRI_3 boundary and TETRA_4 volume elements");
  const Point extent{upper[0]-lower[0],upper[1]-lower[1],upper[2]-lower[2]};
  const double scale=std::max(norm(extent),coordinateMagnitude);
  const double tolerance=std::max(128.0*std::numeric_limits<double>::epsilon()*scale,1.0e-10*scale);
  auto near=[&](double a,double b){return std::abs(a-b)<=tolerance;};
  std::vector<Point> boundaryNodes;
  for (const auto& tri : triangles) {
    const Point a=tri[0], b=tri[1], d=tri[2];
    const double area=0.5*norm(cross(sub(b,a),sub(d,a)));
    if (!std::isfinite(area)||area<=0.0)
      throw std::runtime_error("MSH contains a degenerate boundary triangle");
    std::array<double,3> xs{a[0],b[0],d[0]}, ys{a[1],b[1],d[1]}, zs{a[2],b[2],d[2]};
    auto allNear=[&](const std::array<double,3>& values,double expected) {
      return std::all_of(values.begin(),values.end(),[&](double value){return near(value,expected);});
    };
    std::string category;
    if(allNear(ys,-0.5)) category="y_min";
    else if(allNear(ys,0.5)) category="y_max";
    else if(allNear(xs,-2.0)) category="x_min";
    else if(allNear(xs,2.0)) category="x_max";
    else if(allNear(zs,-0.5)) category="z_min";
    else if(allNear(zs,2.5)) category="branch_top";
    else if(allNear(zs,0.5)) {
      const auto [minX,maxX]=std::minmax_element(xs.begin(),xs.end());
      if(*maxX<=-0.5+tolerance || *minX>=0.5-tolerance) category="z_main_top";
    }
    if(category.empty() && allNear(xs,-0.5) &&
       *std::min_element(zs.begin(),zs.end())>=0.5-tolerance) category="branch_x_min";
    if(category.empty() && allNear(xs,0.5) &&
       *std::min_element(zs.begin(),zs.end())>=0.5-tolerance) category="branch_x_max";
    if(category.empty())
      throw std::runtime_error("MSH boundary triangle is not on an analytic square-tee face");
    areas[category]+=area;
    boundaryNodes.insert(boundaryNodes.end(),tri.begin(),tri.end());
  }
  const std::map<std::string,double> expectedAreas{
      {"y_min",6.0},{"y_max",6.0},{"x_min",1.0},{"x_max",1.0},
      {"z_min",4.0},{"z_main_top",3.0},{"branch_x_min",2.0},
      {"branch_x_max",2.0},{"branch_top",1.0}};
  for(const auto& [name,expected]:expectedAreas)
    if(std::abs(areas[name]-expected)>std::max(tolerance*100.0,expected*1.0e-8))
      throw std::runtime_error("Square-tee analytic face area mismatch: "+name);

  const std::array<std::pair<double,double>,8> corners{{
      {-2.0,-0.5},{2.0,-0.5},{2.0,0.5},{0.5,0.5},
      {0.5,2.5},{-0.5,2.5},{-0.5,0.5},{-2.0,0.5}}};
  for(const auto& [x,z]:corners) for(const double y:{-0.5,0.5}) {
    const bool found=std::any_of(boundaryNodes.begin(),boundaryNodes.end(),[&](const Point& p){
      return std::abs(p[0]-x)<=tolerance && std::abs(p[1]-y)<=tolerance &&
             std::abs(p[2]-z)<=tolerance;
    });
    if(!found) throw std::runtime_error("Square-tee sharp boundary corner is missing from the MSH mesh");
  }
  const std::array<std::pair<std::string,double>,6> expectedBounds{{
      {"xmin",-2.0},{"xmax",2.0},{"ymin",-0.5},{"ymax",0.5},{"zmin",-0.5},{"zmax",2.5}}};
  const std::array<double,6> bounds{lower[0],upper[0],lower[1],upper[1],lower[2],upper[2]};
  for(std::size_t i=0;i<bounds.size();++i)
    if(!near(bounds[i],expectedBounds[i].second))
      throw std::runtime_error("Square-tee analytic coordinate bound mismatch: "+expectedBounds[i].first);

  double totalArea=0.0;
  for(const auto& item:areas) totalArea+=item.second;
  std::ostringstream report;
  report<<std::setprecision(17)<<"{\n  \"status\": \"PASS\",\n"
      <<"  \"geometry\": \"analytic_square_duct_pipe_tee\",\n"
      <<"  \"boundary_triangle_count\": "<<triangles.size()<<",\n"
      <<"  \"tetrahedron_elements\": "<<tetrahedra<<",\n"
      <<"  \"geometry_tolerance\": "<<tolerance<<",\n"
      <<"  \"boundary_area\": "<<totalArea<<",\n  \"face_areas\": {";
  std::size_t index=0;
  for(const auto& item:areas){if(index++)report<<",";report<<"\n    \""<<item.first<<"\": "<<item.second;}
  report<<"\n  },\n  \"coordinate_bounds\": {\"xmin\": "<<lower[0]<<", \"xmax\": "<<upper[0]
      <<", \"ymin\": "<<lower[1]<<", \"ymax\": "<<upper[1]
      <<", \"zmin\": "<<lower[2]<<", \"zmax\": "<<upper[2]<<"},\n"
      <<"  \"physical_groups\": [";
  index=0;
  for(const auto& group:expectedGroups){
    if(index++)report<<",";
    report<<"{\"dimension\": "<<group.first<<", \"name\": \""<<json_escape(group.second)
          <<"\", \"element_count\": "<<groupCounts[group]<<"}";
  }
  report<<"],\n  \"mesh_summary\": {\"node_count\": "<<mesh.nodes.size()
      <<", \"element_count\": "<<mesh.elements.size()<<", \"triangle_elements\": "<<triangles.size()
      <<", \"tetrahedron_elements\": "<<tetrahedra
      <<", \"boundary_face_count\": "<<tetraTopology.boundaryFaceCount
      <<", \"internal_face_count\": "<<tetraTopology.internalFaceCount<<"}\n}\n";
  if(!outputPath.empty()){
    std::ofstream output(outputPath);
    if(!output)throw std::runtime_error("cannot write square-tee validation report");
    output<<report.str();
    if(!output)throw std::runtime_error("failed writing square-tee validation report");
  } else std::cout<<report.str();
  std::cout<<"PASS: native C++ square-tee MSH and analytic boundary validation\n";
  return 0;
}

int run_convert_stl(int argc, char** argv) {
  std::string input, output, format;
  for (int i = 2; i < argc; ++i) {
    const std::string option = argv[i];
    if (i + 1 >= argc) throw std::invalid_argument("missing value for " + option);
    const std::string value = argv[++i];
    if (option == "--input") input = value;
    else if (option == "--output") output = value;
    else if (option == "--format") format = value;
    else throw std::invalid_argument("unknown convert-stl option: " + option);
  }
  if (input.empty() || output.empty() || format.empty())
    throw std::invalid_argument("convert-stl requires --input, --output and --format");
  ONEFLOW::StlFormat target;
  if (format == "ascii") target = ONEFLOW::StlFormat::ASCII;
  else if (format == "binary") target = ONEFLOW::StlFormat::Binary;
  else throw std::invalid_argument("--format must be ascii or binary");
  ONEFLOW::ConvertStlFile(input, output, target);
  std::cout << "PASS: converted STL " << input << " -> " << output
            << " (" << format << ")\n";
  return 0;
}

int run_inspect_stl(int argc, char** argv) {
  std::string input, output;
  fs::path implementationEvents;
  std::string implementationId = "oecd_nea_vattenfall.generic_planar_cut";
  std::string stageId = "stl_shell_inspection";
  std::string pipelineDefinitionId, executionId, parentExecutionId,
              rootExecutionId, componentId;
  double topologyWeldTolerance = 1.0e-9;
  bool requireClosed = false;
  for (int i = 2; i < argc; ++i) {
    const std::string option = argv[i];
    if (i + 1 >= argc) throw std::invalid_argument("missing value for " + option);
    const std::string value = argv[++i];
    if (option == "--input") input = value;
    else if (option == "--output") output = value;
    else if (option == "--events") implementationEvents = value;
    else if (option == "--implementation-id") implementationId = value;
    else if (option == "--stage-id") stageId = value;
    else if (option == "--pipeline-definition-id") pipelineDefinitionId = value;
    else if (option == "--execution-id") executionId = value;
    else if (option == "--parent-execution-id") parentExecutionId = value;
    else if (option == "--root-execution-id") rootExecutionId = value;
    else if (option == "--component-id") componentId = value;
    else if (option == "--topology-weld-tolerance")
      topologyWeldTolerance = std::stod(value);
    else if (option == "--require-closed") {
      if (value != "true" && value != "false")
        throw std::invalid_argument("--require-closed must be true or false");
      requireClosed = value == "true";
    } else throw std::invalid_argument("unknown inspect-stl option: " + option);
  }
  if (input.empty())
    throw std::invalid_argument("inspect-stl requires --input and accepts optional --output");
  if (!output.empty()) {
    const auto inputPath = std::filesystem::weakly_canonical(
        std::filesystem::absolute(input));
    const auto outputPath = std::filesystem::weakly_canonical(
        std::filesystem::absolute(output));
    std::error_code equivalentError;
    if (inputPath == outputPath ||
        (std::filesystem::exists(output) &&
         std::filesystem::equivalent(input, output, equivalentError) &&
         !equivalentError))
      throw std::invalid_argument(
          "STL inspection report path must differ from the input STL path");
  }

  std::optional<ONEFLOW::PipelineExecutionContext> executionContext;
  if (!executionId.empty() || !pipelineDefinitionId.empty() ||
      !parentExecutionId.empty() || !rootExecutionId.empty() || !componentId.empty()) {
    executionContext = ONEFLOW::PipelineExecutionContext{
        pipelineDefinitionId, executionId, parentExecutionId,
        rootExecutionId, componentId};
    executionContext->Validate();
  }
  ImplementationStageScope implementationStage(
      implementationEvents, stageId,
      "Native C++ STL shell inspection started.",
      executionContext ? &*executionContext : nullptr, implementationId);
  const ONEFLOW::StlMesh mesh = ONEFLOW::StlMeshReader::Read(input);
  ONEFLOW::StlMeshInspectionOptions inspectionOptions;
  inspectionOptions.topologyWeldTolerance = topologyWeldTolerance;
  const ONEFLOW::StlMeshInspectionReport report =
      ONEFLOW::InspectStlMesh(mesh, inspectionOptions);
  if (requireClosed &&
      (!report.topologyEvaluated || !report.topology.IsClosedTwoManifold()))
    throw std::runtime_error(
        "STL shell validation failed: expected a closed two-manifold surface");
  std::ostringstream json;
  json << std::setprecision(17)
       << "{\n"
       << "  \"schema\": \"oneflow.stl-inspection-report\",\n"
       << "  \"version\": 1,\n"
       << "  \"input\": \"" << json_escape(input) << "\",\n"
       << "  \"format_scope\": \"ASCII_or_Binary_STL\",\n"
       << "  \"triangle_count\": " << report.triangleCount << ",\n"
       << "  \"has_bounds\": " << (report.hasBounds ? "true" : "false") << ",\n";
  auto writeVector = [&](const char* name, const std::array<double, 3>& value) {
    json << "  \"" << name << "\": ["
         << value[0] << ", " << value[1] << ", " << value[2] << "],\n";
  };
  writeVector("bounds_min", report.minimum);
  writeVector("bounds_max", report.maximum);
  json << "  \"surface_area\": " << report.surfaceArea << ",\n"
       << "  \"degenerate_triangle_count\": " << report.degenerateTriangleCount << ",\n"
       << "  \"zero_normal_count\": " << report.zeroNormalCount << ",\n"
       << "  \"non_unit_normal_count\": " << report.nonUnitNormalCount << ",\n"
       << "  \"normal_winding_mismatch_count\": "
       << report.normalWindingMismatchCount << ",\n"
       << "  \"nonzero_attribute_facet_count\": "
       << report.nonzeroAttributeFacetCount << ",\n"
       << "  \"attribute_value_counts\": {";
  bool first = true;
  for (const auto& entry : report.attributeValueCounts) {
    if (!first) json << ",";
    json << "\n    \"" << entry.first << "\": " << entry.second;
    first = false;
  }
  if (!first) json << "\n  ";
  json << "},\n"
       << "  \"topology_assessment\": \""
       << (report.topologyEvaluated ? "evaluated" : "unavailable") << "\",\n"
       << "  \"topology_weld_tolerance\": " << topologyWeldTolerance << ",\n"
       << "  \"topology\": {\n"
       << "    \"welded_vertex_count\": " << report.topology.weldedVertexCount << ",\n"
       << "    \"edge_count\": " << report.topology.edgeCount << ",\n"
       << "    \"boundary_edge_count\": " << report.topology.boundaryEdgeCount << ",\n"
       << "    \"non_manifold_edge_count\": " << report.topology.nonManifoldEdgeCount << ",\n"
       << "    \"connected_component_count\": " << report.topology.connectedComponentCount << ",\n"
       << "    \"duplicate_triangle_count\": " << report.topology.duplicateTriangleCount << ",\n"
       << "    \"euler_characteristic\": " << report.topology.eulerCharacteristic << ",\n"
       << "    \"signed_volume\": " << report.topology.signedVolume << ",\n"
       << "    \"is_closed_two_manifold\": "
       << (report.topologyEvaluated && report.topology.IsClosedTwoManifold() ? "true" : "false") << ",\n"
       << "    \"is_closed_genus_zero_shell\": "
       << (report.topologyEvaluated && report.topology.IsClosedGenusZeroShell() ? "true" : "false") << ",\n"
       << "    \"has_consistent_outward_orientation\": "
       << (report.topologyEvaluated && report.topology.HasConsistentOutwardOrientation() ? "true" : "false") << "\n"
       << "  },\n";
  if (!report.topologyEvaluated)
    json << "  \"topology_error\": \"" << json_escape(report.topologyError) << "\",\n";
  json << "  \"cfd_readiness\": \"not_assessed\"\n"
       << "}\n";

  const std::string document = json.str();
  if (!output.empty()) {
    const std::filesystem::path outputPath(output);
    if (!outputPath.parent_path().empty())
      std::filesystem::create_directories(outputPath.parent_path());
    std::ofstream reportFile(outputPath, std::ios::binary);
    if (!reportFile) throw std::runtime_error("cannot open STL inspection report: " + output);
    reportFile << document;
    reportFile.close();
    if (!reportFile) throw std::runtime_error("failed writing STL inspection report: " + output);
  }
  implementationStage.Complete(
      "PASS", "Native C++ STL shell inspection completed.");
  std::cout << document;
  return 0;
}

int run_export_tjunction(int argc, char** argv) {
  std::string request, result;
  for (int i = 2; i < argc; ++i) {
    const std::string option = argv[i];
    if (i + 1 >= argc) throw std::invalid_argument("missing value for " + option);
    const std::string value = argv[++i];
    if (option == "--request") request = value;
    else if (option == "--result") result = value;
    else throw std::invalid_argument("unknown export-tjunction option: " + option);
  }
  if (request.empty() || result.empty())
    throw std::invalid_argument("export-tjunction requires --request and --result");
  ONEFLOW::ExportTjunctionSurfaceRequest(request, result);
  std::cout << "PASS: native C++ T-junction surface exporter wrote " << result << "\n";
  return 0;
}


int run_export_tjunction_msh(int argc, char** argv) {
  std::string meshFile, outputStl, resultFile, mshVersion = "4.1";
  std::string operatingMode = "main_left_branch_inlets";
  for (int i = 2; i < argc; ++i) {
    const std::string option = argv[i];
    if (i + 1 >= argc) throw std::invalid_argument("missing value for " + option);
    const std::string value = argv[++i];
    if (option == "--mesh") meshFile = value;
    else if (option == "--output") outputStl = value;
    else if (option == "--result") resultFile = value;
    else if (option == "--msh-version") mshVersion = value;
    else if (option == "--operating-mode") operatingMode = value;
    else throw std::invalid_argument("unknown export-tjunction-msh option: " + option);
  }
  if (meshFile.empty() || outputStl.empty() || resultFile.empty())
    throw std::invalid_argument(
        "export-tjunction-msh requires --mesh, --output and --result");

  std::ifstream input(meshFile, std::ios::binary);
  if (!input) throw std::runtime_error("Cannot open T-junction source MSH: " + meshFile);
  const std::string content{
      std::istreambuf_iterator<char>{input},
      std::istreambuf_iterator<char>{}};
  if (input.bad()) throw std::runtime_error("Failed reading T-junction source MSH: " + meshFile);

  ONEFLOW::GmshMesh mesh;
  if (mshVersion == "4.1") mesh = ONEFLOW::ReadGmsh41AsciiMesh(content);
  else if (mshVersion == "2.2") mesh = ONEFLOW::ReadGmsh22AsciiMesh(content);
  else throw std::invalid_argument("export-tjunction-msh supports MSH 4.1 or 2.2");

  ONEFLOW::ExportTjunctionSurfaceMesh(mesh, outputStl, operatingMode, resultFile);
  std::cout << "PASS: native C++ MSH-to-STL T-junction export wrote "
            << outputStl << "\n";
  return 0;
}


int run_export_named_surface_msh(int argc, char** argv) {
  std::string meshFile, outputStl, mshVersion = "4.1";
  std::string implementationEvents, implementationId, stageId;
  std::vector<ONEFLOW::NamedSurfaceExportGroup> groups;
  for (int i = 2; i < argc; ++i) {
    const std::string option = argv[i];
    if (i + 1 >= argc) throw std::invalid_argument("missing value for " + option);
    const std::string value = argv[++i];
    if (option == "--mesh") meshFile = value;
    else if (option == "--output") outputStl = value;
    else if (option == "--msh-version") mshVersion = value;
    else if (option == "--implementation-events") implementationEvents = value;
    else if (option == "--implementation-id") implementationId = value;
    else if (option == "--stage-id") stageId = value;
    else if (option == "--map-group") {
      const std::size_t equals = value.find('=');
      if (equals == std::string::npos || equals == 0 || equals + 1 == value.size())
        throw std::invalid_argument("--map-group expects physical-name=region[:subregion]");
      const std::size_t colon = value.find(':', equals + 1);
      groups.push_back({
          value.substr(0, equals),
          value.substr(equals + 1, colon == std::string::npos
              ? std::string::npos : colon - equals - 1),
          colon == std::string::npos ? std::string{} : value.substr(colon + 1)});
    } else throw std::invalid_argument("unknown export-named-surface-msh option: " + option);
  }
  if (meshFile.empty() || outputStl.empty() || groups.empty())
    throw std::invalid_argument(
        "export-named-surface-msh requires --mesh, --output, and at least one --map-group");
  if ((implementationId.empty()) != (stageId.empty()))
    throw std::invalid_argument("implementation ID and stage ID must be supplied together");

  std::ifstream input(meshFile, std::ios::binary);
  if (!input) throw std::runtime_error("Cannot open named surface source MSH: " + meshFile);
  const std::string content{
      std::istreambuf_iterator<char>{input}, std::istreambuf_iterator<char>{}};
  if (input.bad()) throw std::runtime_error("Failed reading named surface source MSH: " + meshFile);
  ONEFLOW::GmshMesh mesh;
  if (mshVersion == "4.1") mesh = ONEFLOW::ReadGmsh41AsciiMesh(content);
  else if (mshVersion == "2.2") mesh = ONEFLOW::ReadGmsh22AsciiMesh(content);
  else throw std::invalid_argument("export-named-surface-msh supports MSH 4.1 or 2.2");

  std::optional<ImplementationStageScope> stage;
  if (!implementationEvents.empty()) {
    if (implementationId.empty() || stageId.empty())
      throw std::invalid_argument(
          "implementation ID and stage ID are required with --implementation-events");
    stage.emplace(implementationEvents, stageId,
        "Native C++ named surface STL export started.", nullptr, implementationId);
  }
  ONEFLOW::ExportNamedSurfaceMesh(mesh, outputStl, groups);
  if (stage) stage->Complete("PASS", "Native C++ named surface STL export completed.");
  std::cout << "PASS: native C++ named surface MSH export wrote " << outputStl << "\n";
  return 0;
}


int run_circular_tee_occ_stl_volume(int argc, char** argv) {
  namespace fs = std::filesystem;
  std::string geometryFile, surfaceMeshFile, stlFile, meshFile, gmshExecutable;
  std::string exportResultFile, reportFile, eventsFile, workingDirectory;
  std::string mshVersion = "4.1";
  std::string operatingMode = "main_left_branch_inlets";
  double meshSize = 3.0;

  for (int i = 2; i < argc; ++i) {
    const std::string option = argv[i];
    if (i + 1 >= argc) throw std::invalid_argument("missing value for " + option);
    const std::string value = argv[++i];
    if (option == "--geometry-output") geometryFile = value;
    else if (option == "--surface-mesh") surfaceMeshFile = value;
    else if (option == "--stl") stlFile = value;
    else if (option == "--msh") meshFile = value;
    else if (option == "--gmsh") gmshExecutable = value;
    else if (option == "--surface-export-result") exportResultFile = value;
    else if (option == "--report") reportFile = value;
    else if (option == "--events") eventsFile = value;
    else if (option == "--working-directory") workingDirectory = value;
    else if (option == "--msh-version") mshVersion = value;
    else if (option == "--operating-mode") operatingMode = value;
    else if (option == "--mesh-size") meshSize = std::stod(value);
    else throw std::invalid_argument("unknown circular-tee-occ-stl-volume option: " + option);
  }

  if (geometryFile.empty() || surfaceMeshFile.empty() || stlFile.empty() ||
      meshFile.empty() || gmshExecutable.empty())
    throw std::invalid_argument(
        "circular-tee-occ-stl-volume requires --geometry-output, --surface-mesh, "
        "--stl, --msh and --gmsh");
  if (!std::isfinite(meshSize) || meshSize <= 0.0)
    throw std::invalid_argument("Circular T-junction mesh size must be positive and finite");
  if (mshVersion != "4.1" && mshVersion != "2.2")
    throw std::invalid_argument("Circular T-junction volume mesh supports MSH 4.1 or 2.2");

  fs::path repositoryRoot = fs::current_path();
  while (!repositoryRoot.empty() &&
         !(fs::exists(repositoryRoot / "grid") && fs::exists(repositoryRoot / "codes"))) {
    const fs::path parent = repositoryRoot.parent_path();
    if (parent == repositoryRoot) break;
    repositoryRoot = parent;
  }
  if (repositoryRoot.empty() ||
      !(fs::exists(repositoryRoot / "grid") && fs::exists(repositoryRoot / "codes")))
    throw std::runtime_error("Cannot locate the OneFLOW repository root");

  const auto requireExternal = [&](const std::string& value, const char* label) {
    const fs::path absolute = fs::absolute(value).lexically_normal();
    const fs::path relative = absolute.lexically_relative(repositoryRoot);
    if (!relative.empty() && *relative.begin() != fs::path(".."))
      throw std::invalid_argument(std::string(label) + " must be outside the OneFLOW source tree");
  };
  for (const auto& item : {
      std::pair<const std::string*, const char*>{&geometryFile, "geometry output"},
      {&surfaceMeshFile, "source surface mesh"},
      {&stlFile, "STL output"},
      {&meshFile, "volume mesh output"}})
    requireExternal(*item.first, item.second);

  if (exportResultFile.empty()) exportResultFile = stlFile + ".export-result.json";
  if (reportFile.empty()) reportFile = meshFile + ".report.json";
  if (eventsFile.empty()) {
    const fs::path meshPath = fs::absolute(meshFile).lexically_normal();
    fs::path caseDirectory = meshPath.parent_path();
    if (caseDirectory.filename() == "results") caseDirectory = caseDirectory.parent_path();
    eventsFile = (caseDirectory / "events" / (meshPath.stem().string() + ".events.jsonl")).string();
  }
  requireExternal(exportResultFile, "surface export result");
  requireExternal(reportFile, "volume mesh report");
  requireExternal(eventsFile, "volume mesh events");

  fs::create_directories(fs::absolute(geometryFile).parent_path());
  fs::create_directories(fs::absolute(surfaceMeshFile).parent_path());
  fs::create_directories(fs::absolute(stlFile).parent_path());
  fs::create_directories(fs::absolute(meshFile).parent_path());

  std::vector<std::string> sourceArguments{
      "OneFLOW_Geometry_CLI", "circular-tee-occ-surface",
      "--geometry-output", geometryFile,
      "--output", surfaceMeshFile,
      "--gmsh", gmshExecutable,
      "--mesh-size", std::to_string(meshSize),
      "--operating-mode", operatingMode,
      "--terminal-extension", "0",
      "--mesh-size-from-curvature", "true"};
  std::vector<char*> sourceArgv;
  sourceArgv.reserve(sourceArguments.size());
  for (std::string& argument : sourceArguments) sourceArgv.push_back(argument.data());
  const int sourceStatus = RunCircularTeeOccSurfaceCommand(
      static_cast<int>(sourceArgv.size()), sourceArgv.data());
  if (sourceStatus != 0)
    throw std::runtime_error("Native C++ OCC source-surface generation failed");

  std::ifstream surfaceInput(surfaceMeshFile, std::ios::binary);
  if (!surfaceInput)
    throw std::runtime_error("Cannot open native OCC source surface MSH: " + surfaceMeshFile);
  const std::string surfaceContent{
      std::istreambuf_iterator<char>{surfaceInput},
      std::istreambuf_iterator<char>{}};
  if (surfaceInput.bad())
    throw std::runtime_error("Failed reading native OCC source surface MSH: " + surfaceMeshFile);
  const ONEFLOW::GmshMesh sourceSurface =
      ONEFLOW::ReadGmsh41AsciiMesh(surfaceContent);

  ONEFLOW::ExportTjunctionSurfaceMesh(
      sourceSurface, stlFile, operatingMode, exportResultFile);

  ONEFLOW::NativeStlVolumeMeshOptions volumeOptions;
  volumeOptions.stlFile = stlFile;
  volumeOptions.regionManifestFile =
      (fs::absolute(stlFile).parent_path() / "region_manifest.json").string();
  volumeOptions.meshSizeMin = meshSize;
  volumeOptions.meshSizeMax = meshSize;
  volumeOptions.volumeMesh.gmshExecutable = gmshExecutable;
  volumeOptions.volumeMesh.mshVersion = mshVersion;
  volumeOptions.volumeMesh.meshFile = meshFile;
  volumeOptions.volumeMesh.workingDirectory = workingDirectory;
  volumeOptions.volumeMesh.reportFile = reportFile;
  volumeOptions.volumeMesh.eventsFile = eventsFile;

  const ONEFLOW::NativeVolumeMeshResult result =
      ONEFLOW::GenerateAndValidateNativeStlVolumeMesh(volumeOptions);
  std::cout << "Native C++ Circular T-junction OCC-to-STL volume mesh: "
            << result.status << "\n"
            << "  Surface STL: " << stlFile << "\n"
            << "  MSH: " << result.meshFile << "\n"
            << "  Nodes: " << result.nodeCount << "\n"
            << "  Elements: " << result.elementCount << "\n"
            << "  TETRA_4: " << result.tetrahedronCount << "\n"
            << "  Physical groups: " << result.physicalGroupCount << "\n"
            << "  Report: " << result.reportFile << "\n";
  return 0;
}




int run_circular_tee_occ_native_case(int argc, char** argv) {
  namespace fs = std::filesystem;
  fs::path caseDirectory;
  std::string gmshExecutable;
  std::string operatingMode = "main_left_branch_inlets";
  double meshSize = 3.0;
  for (int i = 2; i < argc; ++i) {
    const std::string option = argv[i];
    if (option == "--help") {
      std::cout << "circular-tee-occ-native-case --case-directory <dir> "
                   "--gmsh <executable> [--mesh-size <mm>] "
                   "[--operating-mode <mode>]\\n";
      return 0;
    }
    if (i + 1 >= argc) throw std::invalid_argument("missing value for " + option);
    const std::string value = argv[++i];
    if (option == "--case-directory") caseDirectory = value;
    else if (option == "--gmsh") gmshExecutable = value;
    else if (option == "--mesh-size") meshSize = std::stod(value);
    else if (option == "--operating-mode") operatingMode = value;
    else throw std::invalid_argument("unknown OCC Native Case option: " + option);
  }
  if (caseDirectory.empty() || gmshExecutable.empty())
    throw std::invalid_argument(
        "circular-tee-occ-native-case requires --case-directory and --gmsh");
  if (!std::isfinite(meshSize) || meshSize <= 0.0)
    throw std::invalid_argument("OCC Native mesh size must be positive and finite");
  if (operatingMode != "main_left_branch_inlets" &&
      operatingMode != "main_inlets" && operatingMode != "branch_inlet")
    throw std::invalid_argument("unsupported T-junction operating mode");

  caseDirectory = fs::absolute(caseDirectory).lexically_normal();
  const fs::path repositoryRoot = find_repository_root_from_executable(argv[0]);
  require_external_case_directory(caseDirectory, repositoryRoot);
  // The GUI starts the process in its Case workspace. Existing route helpers
  // resolve repository-relative contracts from cwd, so scope the root here.
  ScopedWorkingDirectory workingDirectory(repositoryRoot);

  const fs::path inputDirectory = caseDirectory / "input";
  const fs::path resultsDirectory = caseDirectory / "results";
  fs::create_directories(inputDirectory);
  fs::create_directories(resultsDirectory);
  const fs::path geometryFile = inputDirectory / "circular_tee_occ_native.geo";
  const fs::path meshFile = resultsDirectory / "circular_tee.msh";

  std::vector<std::string> arguments{
      "OneFLOW_Geometry_CLI", "circular-tee-occ-native",
      "--geometry-output", geometryFile.string(),
      "--output", meshFile.string(),
      "--gmsh", gmshExecutable,
      "--mesh-size", std::to_string(meshSize),
      "--operating-mode", operatingMode};
  std::vector<char*> forwardedArgv;
  for (std::string& argument : arguments) forwardedArgv.push_back(argument.data());
  if (RunCircularTeeOccNativeCommand(
          static_cast<int>(forwardedArgv.size()), forwardedArgv.data()) != 0)
    throw std::runtime_error("Native C++ OCC BooleanUnion meshing failed");

  std::ifstream meshInput(meshFile, std::ios::binary);
  if (!meshInput) throw std::runtime_error("Cannot open generated OCC Native MSH4 mesh");
  const std::string meshContent{
      std::istreambuf_iterator<char>{meshInput}, std::istreambuf_iterator<char>{}};
  if (meshInput.bad()) throw std::runtime_error("Failed reading generated OCC Native MSH4 mesh");
  const ONEFLOW::GmshMesh mesh = ONEFLOW::ReadGmsh41AsciiMesh(meshContent);
  std::set<std::string> actualGroups;
  for (const auto& entry : mesh.physicalNames) actualGroups.insert(entry.second);
  std::set<std::string> expectedGroups{"wall", "fluid_domain"};
  if (operatingMode == "main_left_branch_inlets") {
    expectedGroups.insert("main_left_inflow");
    expectedGroups.insert("branch_inflow");
    expectedGroups.insert("main_right_outflow");
  } else if (operatingMode == "main_inlets") {
    expectedGroups.insert("main_left_inflow");
    expectedGroups.insert("main_right_inflow");
    expectedGroups.insert("branch_outflow");
  } else {
    expectedGroups.insert("main_left_outflow");
    expectedGroups.insert("main_right_outflow");
    expectedGroups.insert("branch_inflow");
  }
  if (actualGroups != expectedGroups)
    throw std::runtime_error("OCC Native MSH4 physical groups do not match the selected T-junction operating mode");
  const ONEFLOW::GmshTetrahedralTopologyReport topology =
      ONEFLOW::ValidateGmshTetrahedralTopology(mesh);
  const ONEFLOW::GmshMeshReadReport meshMetrics =
      ONEFLOW::BuildGmshMeshReadReport(mesh);

  nlohmann::json nativeReport{
      {"status", "success"},
      {"validated", true},
      {"implementation", "native_cpp"},
      {"operating_mode", operatingMode},
      {"msh_version", "4.1"},
      {"tetrahedron_count", topology.tetrahedronCount},
      {"tetrahedral_topology", {
          {"boundary_face_count", topology.boundaryFaceCount},
          {"internal_face_count", topology.internalFaceCount},
          {"surface_triangle_count", topology.surfaceTriangleCount}}},
      {"mesh_metrics", nlohmann::json::parse(
          ONEFLOW::GmshMeshReadReportToJson(meshMetrics))},
      {"physical_groups", nlohmann::json::array()}};
  for (const auto& name : actualGroups)
    nativeReport["physical_groups"].push_back(name);
  std::ofstream report(resultsDirectory / "circular_tee.native-report.json");
  if (!report) throw std::runtime_error("Cannot write OCC Native route report");
  report << nativeReport.dump(2) << '\n';
  if (!report) throw std::runtime_error("Failed writing OCC Native route report");
  std::cout << "PASS: native C++ OCC Native route validated " << topology.tetrahedronCount
            << " TETRA_4 elements and " << actualGroups.size()
            << " Physical Groups.\n";
  return 0;
}

int run_circular_tee_occ_stl_volume_case(int argc, char** argv) {
  namespace fs = std::filesystem;
  fs::path caseDirectory;
  std::string gmshExecutable;
  std::string operatingMode = "main_left_branch_inlets";
  std::string mshVersion = "4.1";
  double meshSize = 3.0;
  for (int i = 2; i < argc; ++i) {
    const std::string option = argv[i];
    if (option == "--help") {
      std::cout << "circular-tee-occ-stl-volume-case --case-directory <dir> "
                   "--gmsh <executable> [--mesh-size <mm>] "
                   "[--operating-mode <mode>] [--msh-version 4.1|2.2]\\n";
      return 0;
    }
    if (i + 1 >= argc) throw std::invalid_argument("missing value for " + option);
    const std::string value = argv[++i];
    if (option == "--case-directory") caseDirectory = value;
    else if (option == "--gmsh") gmshExecutable = value;
    else if (option == "--mesh-size") meshSize = std::stod(value);
    else if (option == "--operating-mode") operatingMode = value;
    else if (option == "--msh-version") mshVersion = value;
    else throw std::invalid_argument("unknown OCC-to-STL Case option: " + option);
  }
  if (caseDirectory.empty() || gmshExecutable.empty())
    throw std::invalid_argument(
        "circular-tee-occ-stl-volume-case requires --case-directory and --gmsh");
  if (!std::isfinite(meshSize) || meshSize <= 0.0)
    throw std::invalid_argument("OCC-to-STL mesh size must be positive and finite");

  caseDirectory = fs::absolute(caseDirectory).lexically_normal();
  const fs::path repositoryRoot = find_repository_root_from_executable(argv[0]);
  require_external_case_directory(caseDirectory, repositoryRoot);
  // Reuse repository-relative route helpers while restoring the GUI cwd on exit.
  ScopedWorkingDirectory workingDirectory(repositoryRoot);

  const fs::path inputDirectory = caseDirectory / "input";
  const fs::path resultsDirectory = caseDirectory / "results";
  const fs::path eventsDirectory = caseDirectory / "events";
  fs::create_directories(inputDirectory);
  fs::create_directories(resultsDirectory);
  fs::create_directories(eventsDirectory);

  std::vector<std::string> arguments{
      "OneFLOW_Geometry_CLI", "circular-tee-occ-stl-volume",
      "--geometry-output", (inputDirectory / "circular_tee_occ.geo").string(),
      "--surface-mesh", (inputDirectory / "circular_tee_occ.surface.msh").string(),
      "--stl", (inputDirectory / "circular_tee_occ.stl").string(),
      "--msh", (resultsDirectory / "circular_tee.msh").string(),
      "--gmsh", gmshExecutable,
      "--mesh-size", std::to_string(meshSize),
      "--operating-mode", operatingMode,
      "--msh-version", mshVersion,
      "--working-directory", resultsDirectory.string(),
      "--report", (resultsDirectory / "circular_tee.report.json").string(),
      "--events", (eventsDirectory / "volume_mesh.events.jsonl").string()};
  std::vector<char*> forwardedArgv;
  for (std::string& argument : arguments) forwardedArgv.push_back(argument.data());
  return run_circular_tee_occ_stl_volume(
      static_cast<int>(forwardedArgv.size()), forwardedArgv.data());
}

int run_circular_tee_generic_planar_cut_volume(int argc, char** argv) {
  namespace fs = std::filesystem;
  fs::path caseDirectory;
  std::string gmshExecutable;
  std::string operatingMode = "main_left_branch_inlets";
  std::string mshVersion = "4.1";
  double meshSize = 3.0;
  double cutInsetDiameterFactor = 0.0;

  for (int i = 2; i < argc; ++i) {
    const std::string option = argv[i];
    if (option == "--help") {
      std::cout << "circular-tee-generic-planar-cut-volume --case-directory <dir> "
                   "--gmsh <executable> [--mesh-size <mm>] "
                   "[--operating-mode <mode>] "
                   "[--cut-inset-diameter-factor <factor>] [--containment-tolerance <m|auto>] "
               "[--msh-version 4.1|2.2]\\n";
      return 0;
    }
    if (i + 1 >= argc) throw std::invalid_argument("missing value for " + option);
    const std::string value = argv[++i];
    if (option == "--case-directory") caseDirectory = value;
    else if (option == "--gmsh") gmshExecutable = value;
    else if (option == "--mesh-size") meshSize = std::stod(value);
    else if (option == "--operating-mode") operatingMode = value;
    else if (option == "--cut-inset-diameter-factor") cutInsetDiameterFactor = std::stod(value);
    else if (option == "--msh-version") mshVersion = value;
    else throw std::invalid_argument("unknown generic planar-cut volume option: " + option);
  }

  if (caseDirectory.empty() || gmshExecutable.empty())
    throw std::invalid_argument(
        "circular-tee-generic-planar-cut-volume requires --case-directory and --gmsh");
  if (!std::isfinite(meshSize) || meshSize <= 0.0)
    throw std::invalid_argument("generic planar-cut mesh size must be positive and finite");
  if (!std::isfinite(cutInsetDiameterFactor) || cutInsetDiameterFactor < 0.0)
    throw std::invalid_argument("cut inset diameter factor must be finite and non-negative");
  if (operatingMode != "main_left_branch_inlets" &&
      operatingMode != "main_inlets" && operatingMode != "branch_inlet")
    throw std::invalid_argument("unsupported T-junction operating mode");
  if (mshVersion != "4.1" && mshVersion != "2.2")
    throw std::invalid_argument("generic planar-cut volume mesh supports MSH 4.1 or 2.2");

  caseDirectory = fs::absolute(caseDirectory).lexically_normal();
  const fs::path repositoryRoot = find_repository_root_from_executable(argv[0]);
  require_external_case_directory(caseDirectory, repositoryRoot);
  // The GUI starts the process in its Case workspace. Existing route helpers
  // resolve repository-relative contracts from cwd, so scope the root here.
  ScopedWorkingDirectory workingDirectory(repositoryRoot);

  const fs::path inputDirectory = caseDirectory / "input";
  const fs::path resultsDirectory = caseDirectory / "results";
  const fs::path eventsDirectory = caseDirectory / "events";
  const fs::path cutDirectory = inputDirectory / "generic_planar_cut";
  fs::create_directories(inputDirectory);
  fs::create_directories(resultsDirectory);
  fs::create_directories(eventsDirectory);

  const fs::path sourceGeometry = inputDirectory / "generic_planar_cut_source.geo";
  const fs::path sourceMesh = inputDirectory / "generic_planar_cut_source.surface.msh";
  const fs::path sourceStl = inputDirectory / "generic_planar_cut_source.stl";
  const fs::path volumeMesh = resultsDirectory / "circular_tee.msh";

  std::vector<std::string> sourceArguments{
      "OneFLOW_Geometry_CLI", "circular-tee-occ-surface",
      "--geometry-output", sourceGeometry.string(),
      "--output", sourceMesh.string(),
      "--gmsh", gmshExecutable,
      "--mesh-size", std::to_string(meshSize),
      "--operating-mode", operatingMode,
      "--terminal-extension", "0",
      "--mesh-size-from-curvature", "false"};
  std::vector<char*> sourceArgv;
  for (std::string& argument : sourceArguments) sourceArgv.push_back(argument.data());
  if (RunCircularTeeOccSurfaceCommand(
          static_cast<int>(sourceArgv.size()), sourceArgv.data()) != 0)
    throw std::runtime_error("Native C++ OCC source-surface generation failed");

  std::ifstream sourceInput(sourceMesh, std::ios::binary);
  if (!sourceInput)
    throw std::runtime_error("Cannot open native OCC source MSH: " + sourceMesh.string());
  const std::string sourceContent{
      std::istreambuf_iterator<char>{sourceInput}, std::istreambuf_iterator<char>{}};
  if (sourceInput.bad())
    throw std::runtime_error("Failed reading native OCC source MSH: " + sourceMesh.string());
  const ONEFLOW::GmshMesh sourceSurface = ONEFLOW::ReadGmsh41AsciiMesh(sourceContent);
  const fs::path sourceExportResult = inputDirectory / "source_surface_export_result.json";
  ONEFLOW::ExportTjunctionSurfaceMesh(
      sourceSurface, sourceStl.string(), operatingMode, sourceExportResult.string());

  std::vector<std::string> cutArguments{
      "OneFLOW_Geometry_CLI", "cut-three",
      "--input", sourceStl.string(),
      "--output-directory", cutDirectory.string(),
      "--operating-mode", operatingMode,
      "--tolerance", "1e-8",
      "--units", "mm",
      "--main-diameter", "20",
      "--branch-diameter", "16",
      "--main-inlet-length", "30",
      "--main-outlet-length", "30",
      "--branch-inlet-length", "40",
      "--cut-inset-diameter-factor", std::to_string(cutInsetDiameterFactor)};
  std::vector<char*> cutArgv;
  for (std::string& argument : cutArguments) cutArgv.push_back(argument.data());
  if (run_cut_three(static_cast<int>(cutArgv.size()), cutArgv.data()) != 0)
    throw std::runtime_error("Native C++ generic three-plane cut failed");

  ONEFLOW::NativeStlVolumeMeshOptions volumeOptions;
  volumeOptions.stlFile = (cutDirectory / "closed_surface.stl").string();
  volumeOptions.regionManifestFile = (cutDirectory / "region_manifest.json").string();
  volumeOptions.meshSizeMin = meshSize;
  volumeOptions.meshSizeMax = meshSize;
  volumeOptions.volumeMesh.gmshExecutable = gmshExecutable;
  volumeOptions.volumeMesh.mshVersion = mshVersion;
  volumeOptions.volumeMesh.meshFile = volumeMesh.string();
  volumeOptions.volumeMesh.workingDirectory = resultsDirectory.string();
  volumeOptions.volumeMesh.reportFile = (resultsDirectory / "circular_tee.report.json").string();
  volumeOptions.volumeMesh.eventsFile = (eventsDirectory / "volume_mesh.events.jsonl").string();

  ONEFLOW::TjunctionContainmentOptions containment;
  containment.mainDiameter = 20.0;
  containment.branchDiameter = 16.0;
  containment.mainInletLength = 30.0;
  containment.mainOutletLength = 30.0;
  containment.branchInletLength = 40.0;
  containment.geometryId = "circular_duct_t_junction_generic_planar_cut";
  volumeOptions.volumeMesh.validators.push_back(
      std::make_shared<ONEFLOW::TjunctionContainmentValidator>(std::move(containment)));

  const ONEFLOW::NativeVolumeMeshResult result =
      ONEFLOW::GenerateAndValidateNativeStlVolumeMesh(volumeOptions);
  std::cout << "Native C++ Circular T-junction Generic Planar Cut: "
            << result.status << "\\n"
            << "  Source STL: " << sourceStl << "\\n"
            << "  Cut STL: " << volumeOptions.stlFile << "\\n"
            << "  MSH: " << result.meshFile << "\\n"
            << "  Nodes: " << result.nodeCount << "\\n"
            << "  Elements: " << result.elementCount << "\\n"
            << "  TETRA_4: " << result.tetrahedronCount << "\\n"
            << "  Physical groups: " << result.physicalGroupCount << "\\n"
            << "  Report: " << result.reportFile << "\\n";
  return 0;
}


void refresh_route_event_directory(const fs::path& eventsDirectory) {
  fs::create_directories(eventsDirectory);
  // Refresh only direct files owned by this route invocation. Nested
  // stage/component evidence belongs to its producer and must survive.
  for (const auto& entry : fs::directory_iterator(eventsDirectory)) {
    if (!entry.is_regular_file()) continue;
    const std::string filename = entry.path().filename().string();
    const std::string suffix = ".events.jsonl";
    if (filename.size() >= suffix.size() &&
        filename.compare(filename.size() - suffix.size(), suffix.size(), suffix) == 0) {
      fs::remove(entry.path());
    } else if (filename == "implementation_execution.log") {
      fs::remove(entry.path());
    }
  }
}

int run_pipe_bend_occ_to_stl_case(int argc, char** argv) {
  fs::path caseDirectory;
  std::string gmshExecutable;
  double meshSize = 0.25;
  std::string mshVersion = "4.1";
  for (int i = 2; i < argc; ++i) {
    const std::string option = argv[i];
    if (option == "--help") {
      std::cout << "pipe-bend-occ-to-stl-case --case-directory <dir> --gmsh <executable> "
                   "[--mesh-size <m>] [--msh-version 4.1|2.2]\\n";
      return 0;
    }
    if (i + 1 >= argc) throw std::invalid_argument("missing value for " + option);
    const std::string value = argv[++i];
    if (option == "--case-directory") caseDirectory = value;
    else if (option == "--gmsh") gmshExecutable = value;
    else if (option == "--mesh-size") meshSize = std::stod(value);
    else if (option == "--msh-version") mshVersion = value;
    else throw std::invalid_argument("unknown Pipe Bend OCC-to-STL option: " + option);
  }
  if (caseDirectory.empty() || gmshExecutable.empty())
    throw std::invalid_argument("pipe-bend-occ-to-stl-case requires --case-directory and --gmsh");
  if (!std::isfinite(meshSize) || meshSize <= 0.0)
    throw std::invalid_argument("Pipe Bend mesh size must be positive and finite");
  if (mshVersion != "4.1" && mshVersion != "2.2")
    throw std::invalid_argument("Pipe Bend volume MSH version must be 4.1 or 2.2");

  caseDirectory = fs::absolute(caseDirectory).lexically_normal();
  const fs::path repositoryRoot = find_repository_root_from_executable(argv[0]);
  require_external_case_directory(caseDirectory, repositoryRoot);
  const fs::path inputDirectory = caseDirectory / "input";
  const fs::path resultsDirectory = caseDirectory / "results";
  const fs::path eventsDirectory = caseDirectory / "events";
  fs::create_directories(inputDirectory);
  fs::create_directories(resultsDirectory);
  refresh_route_event_directory(eventsDirectory);

  const std::string implementationId = "pipe_bend.90_degree.occ_to_stl";
  const fs::path implementationEvents = eventsDirectory / "implementation.events.jsonl";
  const fs::path geometryFile = inputDirectory / "pipe_bend_90_degree_occ.geo";
  const fs::path surfaceMeshFile = inputDirectory / "pipe_bend_90_degree_occ_surface.msh";
  const fs::path stlFile = inputDirectory / "pipe_bend_90_degree_occ.stl";
  const fs::path volumeMeshFile = resultsDirectory / "pipe_bend_90_degree.msh";
  for (const fs::path& stale : {
      geometryFile, surfaceMeshFile, stlFile,
      stlFile.parent_path() / "region_manifest.json",
      stlFile.parent_path() / (stlFile.stem().string() + ".geometry.json"),
      resultsDirectory / "pipe_bend_90_degree.geo",
      volumeMeshFile,
      resultsDirectory / "pipe_bend_90_degree.report.json",
      eventsDirectory / "volume_mesh.events.jsonl",
      resultsDirectory / "occ_route.report.json"})
    fs::remove(stale);

  {
    ImplementationStageScope stage(
        implementationEvents, "source_geometry_generation",
        "Native C++ OCC geometry and source surface mesh generation started.",
        nullptr, implementationId);
    const fs::path executable = fs::absolute(argv[0]).lexically_normal();
    const auto geometryResult = ONEFLOW::RunProcess(
        executable.string(),
        {"pipe-bend-occ-geo", "--output", geometryFile.string(),
         "--mesh-size", std::to_string(meshSize), "--msh-version", mshVersion},
        repositoryRoot.string());
    if (!geometryResult.started || geometryResult.exitCode != 0)
      throw std::runtime_error("Native C++ Pipe Bend OCC geometry generation failed: " +
          geometryResult.errorMessage + geometryResult.output);

    const auto surfaceResult = ONEFLOW::RunProcess(
        gmshExecutable,
        {geometryFile.string(), "-2", "-format", mshVersion == "4.1" ? "msh4" : "msh2", "-o", surfaceMeshFile.string()},
        caseDirectory.string());
    if (!surfaceResult.started || surfaceResult.exitCode != 0)
      throw std::runtime_error("Gmsh Pipe Bend OCC surface meshing failed: " +
          surfaceResult.errorMessage + surfaceResult.output);
    if (!fs::is_regular_file(surfaceMeshFile) || fs::file_size(surfaceMeshFile) == 0)
      throw std::runtime_error("Gmsh did not create the Pipe Bend OCC surface MSH");
    stage.Complete("PASS", "Native C++ OCC geometry and source surface mesh generation completed.");
  }

  {
    ImplementationStageScope stage(
        implementationEvents, "surface_export",
        "Native C++ named physical surface export started.",
        nullptr, implementationId);
    std::ifstream input(surfaceMeshFile, std::ios::binary);
    if (!input) throw std::runtime_error("Cannot open Pipe Bend OCC surface MSH");
    const std::string content{
        std::istreambuf_iterator<char>{input}, std::istreambuf_iterator<char>{}};
    if (input.bad()) throw std::runtime_error("Failed reading Pipe Bend OCC surface MSH");
    const ONEFLOW::GmshMesh mesh = mshVersion == "4.1" ? ONEFLOW::ReadGmsh41AsciiMesh(content) : ONEFLOW::ReadGmsh22AsciiMesh(content);
    ONEFLOW::ExportNamedSurfaceMesh(mesh, stlFile.string(), {
        {"wall", "wall", ""},
        {"inflow", "inflow", "inlet_port"},
        {"outflow", "outflow", "outlet_port"}
    });

    auto hashFile = [](const fs::path& path) {
      std::ifstream stream(path, std::ios::binary);
      if (!stream) throw std::runtime_error("Cannot read file for SHA-256: " + path.string());
      const std::string bytes{
          std::istreambuf_iterator<char>{stream}, std::istreambuf_iterator<char>{}};
      if (stream.bad()) throw std::runtime_error("Failed reading file for SHA-256: " + path.string());
      return ONEFLOW::ComputeSha256(bytes);
    };
    nlohmann::json regionManifest;
    {
      std::ifstream stream(inputDirectory / "region_manifest.json");
      if (!stream) throw std::runtime_error("Cannot read exported Pipe Bend region manifest");
      stream >> regionManifest;
    }
    nlohmann::json geometryManifest{
        {"schema", "oneflow.stl-geometry-manifest"},
        {"version", 1},
        {"asset_id", "geometry.pipe_bend.90_degree.occ_to_stl"},
        {"geometry", "pipe_bend_90_degree"},
        {"geometry_source", "occ_to_stl"},
        {"units", "m"},
        {"parameters", {
            {"radius", 0.5}, {"bend_radius", 1.0}, {"inlet_length", 1.5},
            {"outlet_length", 1.5}, {"angle_degrees", 90.0}, {"bend_divisions", 24}
        }},
        {"generator", {
            {"name", "gmsh_opencascade_sweep"}, {"version", "1.0"},
            {"source", "OneFLOW_Geometry_CLI"}
        }},
        {"surface_mesh", {
            {"file", surfaceMeshFile.filename().string()},
            {"sha256", hashFile(surfaceMeshFile)}
        }},
        {"stl_file", stlFile.filename().string()},
        {"stl_sha256", hashFile(stlFile)},
        {"region_manifest", "region_manifest.json"},
        {"region_triangle_counts", {
            {"wall", regionManifest["regions"]["wall"]["triangle_count"]},
            {"inflow", regionManifest["regions"]["inflow"]["triangle_count"]},
            {"outflow", regionManifest["regions"]["outflow"]["triangle_count"]}
        }}
    };
    std::ofstream geometryStream(stlFile.parent_path() /
        (stlFile.stem().string() + ".geometry.json"));
    if (!geometryStream) throw std::runtime_error("Cannot write Pipe Bend geometry manifest");
    geometryStream << geometryManifest.dump(2) << std::endl;
    if (!geometryStream) throw std::runtime_error("Failed writing Pipe Bend geometry manifest");
    stage.Complete("PASS", "Native C++ named physical surface export completed.");
  }

  {
    ImplementationStageScope stage(
        implementationEvents, "surface_validation",
        "Native C++ closed-shell and region-manifest validation started.",
        nullptr, implementationId);
    const ONEFLOW::StlMesh surface = ONEFLOW::StlMeshReader::Read(stlFile.string());
    ONEFLOW::StlMeshInspectionOptions inspectionOptions;
    inspectionOptions.topologyWeldTolerance = 1.0e-9;
    const auto inspection = ONEFLOW::InspectStlMesh(surface, inspectionOptions);
    if (!inspection.topologyEvaluated ||
        !inspection.topology.IsClosedGenusZeroShell() ||
        !inspection.topology.HasConsistentOutwardOrientation())
      throw std::runtime_error("Exported Pipe Bend STL is not a closed, outward-oriented genus-zero shell");
    (void)ONEFLOW::ReadAndValidateStlSurfaceRegionManifest(
        inputDirectory / "region_manifest.json", stlFile, 1.0e-10);
    stage.Complete("PASS", "Native C++ closed-shell and region-manifest validation completed.");
  }

  ONEFLOW::NativeStlVolumeMeshOptions volumeOptions;
  volumeOptions.stlFile = stlFile.string();
  volumeOptions.regionManifestFile = (inputDirectory / "region_manifest.json").string();
  volumeOptions.meshSizeMin = meshSize;
  volumeOptions.meshSizeMax = meshSize;
  volumeOptions.surfaceAngleDegrees = 40.0;
  volumeOptions.curveAngleDegrees = 180.0;
  volumeOptions.volumeMesh.gmshExecutable = gmshExecutable;
  volumeOptions.volumeMesh.mshVersion = mshVersion;
  volumeOptions.volumeMesh.meshFile = volumeMeshFile.string();
  volumeOptions.volumeMesh.workingDirectory = caseDirectory.string();
  volumeOptions.volumeMesh.reportFile =
      (resultsDirectory / "pipe_bend_90_degree.report.json").string();
  volumeOptions.volumeMesh.eventsFile =
      (eventsDirectory / "volume_mesh.events.jsonl").string();
  volumeOptions.volumeMesh.implementationId = implementationId;
  volumeOptions.volumeMesh.stageId = "volume_mesh_generation";
  // NativeVolumeMeshPipeline owns this stage lifecycle and its event stream.
  // Avoid emitting a duplicate CLI-level volume_mesh_generation lifecycle.
  ONEFLOW::NativeVolumeMeshResult volumeResult =
      ONEFLOW::GenerateAndValidateNativeStlVolumeMesh(volumeOptions);

  nlohmann::json routeReport{
      {"schema", "oneflow.pipe-bend-route-report"},
      {"version", 1},
      {"geometry_variant", "90_degree"},
      {"geometry_source", "occ_to_stl"},
      {"geometry", geometryFile.string()},
      {"surface_mesh", surfaceMeshFile.string()},
      {"stl", stlFile.string()},
      {"mesh", volumeResult.meshFile},
      {"mesh_report", volumeResult.reportFile},
      {"validated", true},
      {"mesh_summary", {
          {"node_count", volumeResult.nodeCount},
          {"element_count", volumeResult.elementCount},
          {"tetrahedron_count", volumeResult.tetrahedronCount},
          {"physical_group_count", volumeResult.physicalGroupCount}
      }}
  };
  const fs::path routeReportPath = resultsDirectory / "occ_route.report.json";
  std::ofstream reportStream(routeReportPath);
  if (!reportStream) throw std::runtime_error("Cannot write Pipe Bend OCC-to-STL route report");
  reportStream << routeReport.dump(2) << std::endl;
  if (!reportStream) throw std::runtime_error("Failed writing Pipe Bend OCC-to-STL route report");

  std::cout << "PASS: native C++ 90-degree Pipe Bend OCC-to-STL generated "
            << volumeResult.meshFile << std::endl;
  return 0;
}

int run_mesh_stl_volume(int argc, char** argv) {
  ONEFLOW::NativeStlVolumeMeshOptions options;
  auto& volume = options.volumeMesh;
  ONEFLOW::TjunctionContainmentOptions tJunction;
  fs::path implementationEvents;
  std::string pipelineDefinitionId, executionId, parentExecutionId,
              rootExecutionId, componentId;
  bool hasTjunctionContract = false;
  for (int i = 2; i < argc; ++i) {
    const std::string option = argv[i];
    if (option == "--preserve-port-subregions") {
      options.preservePortSubregions = true;
      continue;
    }
    if (option == "--triangle-provenance") {
      options.useTriangleProvenance = true;
      continue;
    }
    if (i + 1 >= argc) throw std::invalid_argument("missing value for " + option);
    const std::string value = argv[++i];
    if (option == "--stl") options.stlFile = value;
    else if (option == "--region-manifest") options.regionManifestFile = value;
    else if (option == "--msh") volume.meshFile = value;
    else if (option == "--gmsh") volume.gmshExecutable = value;
    else if (option == "--msh-version") volume.mshVersion = value;
    else if (option == "--working-directory") volume.workingDirectory = value;
    else if (option == "--report") volume.reportFile = value;
    else if (option == "--events") volume.eventsFile = value;
    else if (option == "--implementation-events") implementationEvents = value;
    else if (option == "--implementation-id") volume.implementationId = value;
    else if (option == "--stage-id") volume.stageId = value;
    else if (option == "--pipeline-definition-id") pipelineDefinitionId = value;
    else if (option == "--execution-id") executionId = value;
    else if (option == "--parent-execution-id") parentExecutionId = value;
    else if (option == "--root-execution-id") rootExecutionId = value;
    else if (option == "--component-id") componentId = value;
    else if (option == "--mesh-size-min") options.meshSizeMin = std::stod(value);
    else if (option == "--mesh-size-max") options.meshSizeMax = std::stod(value);
    else if (option == "--surface-angle-degrees") options.surfaceAngleDegrees = std::stod(value);
    else if (option == "--curve-angle-degrees") options.curveAngleDegrees = std::stod(value);
    else if (option == "--topology-tolerance") options.topologyTolerance = std::stod(value);
    else if (option == "--tjunction-main-diameter") { tJunction.mainDiameter = std::stod(value); hasTjunctionContract = true; }
    else if (option == "--tjunction-branch-diameter") { tJunction.branchDiameter = std::stod(value); hasTjunctionContract = true; }
    else if (option == "--tjunction-main-inlet-length") { tJunction.mainInletLength = std::stod(value); hasTjunctionContract = true; }
    else if (option == "--tjunction-main-outlet-length") { tJunction.mainOutletLength = std::stod(value); hasTjunctionContract = true; }
    else if (option == "--tjunction-branch-inlet-length") { tJunction.branchInletLength = std::stod(value); hasTjunctionContract = true; }
    else if (option == "--tjunction-containment-tolerance") { tJunction.tolerance = std::stod(value); hasTjunctionContract = true; }
    else if (option == "--tjunction-geometry-id") { tJunction.geometryId = value; hasTjunctionContract = true; }
    else throw std::invalid_argument("unknown mesh-stl-volume option: " + option);
  }
  if (hasTjunctionContract) volume.validators.push_back(std::make_shared<ONEFLOW::TjunctionContainmentValidator>(std::move(tJunction)));
  std::optional<ONEFLOW::PipelineExecutionContext> adapterExecutionContext;
  if (!executionId.empty() || !pipelineDefinitionId.empty() ||
      !parentExecutionId.empty() || !rootExecutionId.empty() || !componentId.empty()) {
    adapterExecutionContext = ONEFLOW::PipelineExecutionContext{
        pipelineDefinitionId, executionId, parentExecutionId,
        rootExecutionId, componentId};
    adapterExecutionContext->Validate();
    volume.executionContext = adapterExecutionContext->CreateChild(
        "oneflow.mesh.native_volume_mesh", "native_volume_mesh");
  }
  if (!implementationEvents.empty())
    append_implementation_event(implementationEvents, "volume_mesh_generation",
                                "stage_start", "RUNNING",
                                "Native C++ STL volume mesh generation started.",
                                adapterExecutionContext ? &*adapterExecutionContext : nullptr,
                                volume.implementationId);
  const ONEFLOW::NativeVolumeMeshResult result = [&]() {
    try {
      auto generated = ONEFLOW::GenerateAndValidateNativeStlVolumeMesh(options);
      if (!implementationEvents.empty())
        append_implementation_event(implementationEvents, "volume_mesh_generation",
                                    "stage_end", "PASS",
                                    "Native C++ STL volume mesh generation completed.",
                                    adapterExecutionContext ? &*adapterExecutionContext : nullptr,
                                    volume.implementationId);
      return generated;
    } catch (const std::exception& error) {
      if (!implementationEvents.empty()) {
        try {
          append_implementation_event(implementationEvents, "volume_mesh_generation",
                                      "stage_end", "FAIL", error.what(),
                                      adapterExecutionContext ? &*adapterExecutionContext : nullptr,
                                      volume.implementationId);
        } catch (...) {}
      }
      throw;
    }
  }();
  std::cout << "Native C++ STL volume mesh: " << result.status << "\\n"
            << "  MSH: " << result.meshFile << "\\n"
            << "  Nodes: " << result.nodeCount << "\\n"
            << "  Elements: " << result.elementCount << "\\n"
            << "  TETRA_4: " << result.tetrahedronCount << "\\n"
            << "  Physical groups: " << result.physicalGroupCount << "\\n"
            << "  Report: " << result.reportFile << "\\n"
            << "  Events: " << result.eventsFile << "\\n";
  return 0;
}

int run_mesh_volume(int argc, char** argv) {
  ONEFLOW::NativeVolumeMeshOptions options;
  options.interruptionRequested = [] { return g_implementationInterrupted != 0; };
  ONEFLOW::TjunctionContainmentOptions tJunction;
  bool hasTjunctionContract = false;
  std::vector<std::string> requiredGroups;
  std::string pipelineDefinitionId, executionId, parentExecutionId,
              rootExecutionId, componentId;
  for (int i = 2; i < argc; ++i) {
    const std::string option = argv[i];
    if (option == "--exact-physical-groups") {
      options.exactPhysicalGroups = true;
      continue;
    }
    if (i + 1 >= argc) throw std::invalid_argument("missing value for " + option);
    const std::string value = argv[++i];
    if (option == "--geo") options.geometryFile = value;
    else if (option == "--msh") options.meshFile = value;
    else if (option == "--gmsh") options.gmshExecutable = value;
    else if (option == "--msh-version") options.mshVersion = value;
    else if (option == "--working-directory") options.workingDirectory = value;
    else if (option == "--report") options.reportFile = value;
    else if (option == "--events") options.eventsFile = value;
    else if (option == "--implementation-id") options.implementationId = value;
    else if (option == "--stage-id") options.stageId = value;
    else if (option == "--pipeline-definition-id") pipelineDefinitionId = value;
    else if (option == "--execution-id") executionId = value;
    else if (option == "--parent-execution-id") parentExecutionId = value;
    else if (option == "--root-execution-id") rootExecutionId = value;
    else if (option == "--component-id") componentId = value;
    else if (option == "--require-group") requiredGroups.push_back(value);
    else if (option == "--tjunction-main-diameter") { tJunction.mainDiameter = std::stod(value); hasTjunctionContract = true; }
    else if (option == "--tjunction-branch-diameter") { tJunction.branchDiameter = std::stod(value); hasTjunctionContract = true; }
    else if (option == "--tjunction-main-inlet-length") { tJunction.mainInletLength = std::stod(value); hasTjunctionContract = true; }
    else if (option == "--tjunction-main-outlet-length") { tJunction.mainOutletLength = std::stod(value); hasTjunctionContract = true; }
    else if (option == "--tjunction-branch-inlet-length") { tJunction.branchInletLength = std::stod(value); hasTjunctionContract = true; }
    else if (option == "--tjunction-containment-tolerance") { tJunction.tolerance = std::stod(value); hasTjunctionContract = true; }
    else throw std::invalid_argument("unknown mesh-volume option: " + option);
  }
  if (hasTjunctionContract) options.validators.push_back(std::make_shared<ONEFLOW::TjunctionContainmentValidator>(std::move(tJunction)));
  if (!pipelineDefinitionId.empty() || !executionId.empty() ||
      !parentExecutionId.empty() || !rootExecutionId.empty() || !componentId.empty()) {
    options.executionContext = ONEFLOW::PipelineExecutionContext{
        pipelineDefinitionId, executionId, parentExecutionId,
        rootExecutionId, componentId};
    options.executionContext->Validate();
  }
  options.requiredPhysicalGroups = std::move(requiredGroups);
  const ONEFLOW::NativeVolumeMeshResult result =
      ONEFLOW::GenerateAndValidateNativeVolumeMesh(options);
  std::cout << "Native C++ volume mesh: " << result.status << "\n"
            << "  MSH 4.1: " << result.meshFile << "\n"
            << "  Nodes: " << result.nodeCount << "\n"
            << "  Elements: " << result.elementCount << "\n"
            << "  TETRA_4: " << result.tetrahedronCount << "\n"
            << "  Physical groups: " << result.physicalGroupCount << "\n"
            << "  Report: " << result.reportFile << "\n"
            << "  Events: " << result.eventsFile << "\n";
  return 0;
}

int invoke_cli_handler(
    int (*handler)(int, char**),
    const std::vector<std::string>& arguments) {
  std::vector<std::string> storage = arguments;
  std::vector<char*> forwarded;
  forwarded.reserve(storage.size());
  for (std::string& argument : storage) forwarded.push_back(argument.data());
  return handler(static_cast<int>(forwarded.size()), forwarded.data());
}

nlohmann::json read_json_file(const fs::path& path) {
  std::ifstream input(path);
  if (!input) throw std::runtime_error("cannot open JSON evidence: " + path.string());
  nlohmann::json value;
  input >> value;
  if (input.bad()) throw std::runtime_error("failed reading JSON evidence: " + path.string());
  return value;
}

void write_json_file(const fs::path& path, const nlohmann::json& value) {
  std::ofstream output(path);
  if (!output) throw std::runtime_error("cannot create JSON evidence: " + path.string());
  output << value.dump(2) << '\n';
  if (!output) throw std::runtime_error("failed writing JSON evidence: " + path.string());
}

int run_rectangular_diffuser_occ_native_case(int argc, char** argv) {
  const std::string implementationId =
      "stl_to_gmsh.variable_section_duct.rectangular_straight_diffuser.occ_native.cpp";
  fs::path caseDirectory, configPath, gmshExecutable;
  std::optional<double> meshSizeOverride;
  try {
    for (int i = 2; i < argc; ++i) {
      const std::string option = argv[i];
      if (i + 1 >= argc) throw std::invalid_argument("missing value for " + option);
      const std::string value = argv[++i];
      if (option == "--case-directory") caseDirectory = value;
      else if (option == "--config") configPath = value;
      else if (option == "--gmsh") gmshExecutable = value;
      else if (option == "--mesh-size") meshSizeOverride = std::stod(value);
      else throw std::invalid_argument("unknown rectangular diffuser OCC Native option: " + option);
    }
    if (caseDirectory.empty() || configPath.empty() || gmshExecutable.empty())
      throw std::invalid_argument(
          "rectangular-diffuser-occ-native-case requires --case-directory, --config and --gmsh");

    caseDirectory = fs::absolute(caseDirectory).lexically_normal();
    configPath = fs::absolute(configPath).lexically_normal();
    const fs::path repositoryRoot = find_repository_root_from_executable(argv[0]);
    require_external_case_directory(caseDirectory, repositoryRoot);
    const fs::path eventsDirectory = caseDirectory / "events";
    const fs::path inputDirectory = caseDirectory / "input";
    const fs::path resultsDirectory = caseDirectory / "results";
    fs::create_directories(caseDirectory);
    refresh_route_event_directory(eventsDirectory);
    fs::create_directories(inputDirectory);
    fs::create_directories(resultsDirectory);

    const fs::path preflightEvents = eventsDirectory / "implementation_preflight.events.jsonl";
    {
      ImplementationStageScope stage(
          preflightEvents, "implementation_preflight",
          "Native C++ rectangular diffuser configuration preflight started.",
          nullptr, implementationId);
      if (!fs::is_regular_file(configPath))
        throw std::runtime_error("rectangular diffuser configuration does not exist: " +
                                 configPath.string());
      const nlohmann::json config = read_json_file(configPath);
      if (!config.is_object() ||
          config.value("schema", std::string{}) != "oneflow.rectangular-diffuser" ||
          config.value("version", 0) != 1)
        throw std::invalid_argument("unsupported rectangular diffuser configuration schema/version");
      const auto& geometry = config.at("geometry");
      if (geometry.value("kind", std::string{}) != "straight_rectangular_diffuser" ||
          geometry.value("axis", std::string("x")) != "x" ||
          geometry.value("interpolation", std::string("linear")) != "linear")
        throw std::invalid_argument("unsupported straight rectangular diffuser geometry contract");
      const auto& stations = geometry.at("stations");
      if (!stations.is_array() || stations.size() < 2)
        throw std::invalid_argument("rectangular diffuser requires at least two geometry stations");
      double previousX = -std::numeric_limits<double>::infinity();
      for (const auto& station : stations) {
        const double x = station.at("x").get<double>();
        const double yMin = station.at("y_min").get<double>();
        const double yMax = station.at("y_max").get<double>();
        const double zMin = station.at("z_min").get<double>();
        const double zMax = station.at("z_max").get<double>();
        if (!std::isfinite(x) || !std::isfinite(yMin) || !std::isfinite(yMax) ||
            !std::isfinite(zMin) || !std::isfinite(zMax) ||
            !(yMin < yMax) || !(zMin < zMax) || !(x > previousX))
          throw std::invalid_argument(
              "rectangular diffuser stations must be finite, ordered and have positive cross-sections");
        previousX = x;
        if (station.contains("divisions_to_next") &&
            station.at("divisions_to_next").get<int>() <= 0)
          throw std::invalid_argument("station divisions_to_next must be positive");
      }
      const double configuredMeshSize = config.value("discretization", nlohmann::json::object())
          .value("mesh_size", 0.005);
      const double effectiveMeshSize = meshSizeOverride.value_or(configuredMeshSize);
      if (!std::isfinite(effectiveMeshSize) || effectiveMeshSize <= 0.0)
        throw std::invalid_argument("mesh_size must be finite and positive");
      if (config.contains("units")) {
        const std::string units = config.at("units").get<std::string>();
        if (units != "m" && units != "mm" && units != "cm" && units != "in")
          throw std::invalid_argument("diffuser units must be one of m, mm, cm, in");
      }
      if (config.contains("validation")) {
        const double tolerance = config.at("validation")
            .value("relative_volume_tolerance", 0.01);
        if (!std::isfinite(tolerance) || tolerance <= 0.0)
          throw std::invalid_argument(
              "relative_volume_tolerance must be finite and positive");
      }
      stage.Complete("PASS", "Native C++ rectangular diffuser configuration preflight completed.");
    }

    const fs::path geometryFile =
        inputDirectory / "rectangular_straight_diffuser_occ_native.geo";
    const fs::path meshFile = resultsDirectory / "rectangular_straight_diffuser.msh";
    const fs::path meshReport = resultsDirectory / "rectangular_straight_diffuser.volume-mesh.report.json";
    const fs::path routeReport = resultsDirectory / "rectangular_straight_diffuser.cpp-route-report.json";
    const fs::path geometryEvents = eventsDirectory / "occ_geometry_generation.events.jsonl";
    const std::string effectiveMeshSize = meshSizeOverride
        ? std::to_string(*meshSizeOverride) : std::string{};

    {
      ImplementationStageScope stage(
          geometryEvents, "occ_geometry_generation",
          "Native C++ OpenCASCADE diffuser geometry generation started.",
          nullptr, implementationId);
      std::vector<std::string> arguments{
          "OneFLOW_Geometry_CLI", "rectangular-diffuser-occ-geo",
          "--config", configPath.string(),
          "--output", geometryFile.string()};
      if (!effectiveMeshSize.empty()) {
        arguments.emplace_back("--mesh-size");
        arguments.push_back(effectiveMeshSize);
      }
      const int status = invoke_cli_handler(RunRectangularDiffuserOccGeoCommand, arguments);
      if (status != 0)
        throw std::runtime_error("Native C++ OCC diffuser geometry generation failed.");
      if (!fs::is_regular_file(geometryFile) || fs::file_size(geometryFile) == 0)
        throw std::runtime_error("Native C++ OCC geometry stage produced no GEO file.");
      stage.Complete("PASS", "Native C++ OpenCASCADE diffuser geometry generation completed.");
    }

    const fs::path volumeEvents = eventsDirectory / "volume_mesh_generation.events.jsonl";
    const std::vector<std::string> volumeArguments{
        "OneFLOW_Geometry_CLI", "mesh-volume",
        "--geo", geometryFile.string(),
        "--msh", meshFile.string(),
        "--gmsh", gmshExecutable.string(),
        "--msh-version", "4.1",
        "--working-directory", caseDirectory.string(),
        "--report", meshReport.string(),
        "--events", volumeEvents.string(),
        "--implementation-id", implementationId,
        "--stage-id", "volume_mesh_generation",
        "--exact-physical-groups",
        "--require-group", "wall:2",
        "--require-group", "inflow:2",
        "--require-group", "outflow:2",
        "--require-group", "fluid_domain:3"};
    if (invoke_cli_handler(run_mesh_volume, volumeArguments) != 0)
      throw std::runtime_error("Native C++ OCC volume mesh generation/validation failed.");

    const nlohmann::json nativeReport = read_json_file(meshReport);
    if (nativeReport.value("status", std::string{}) != "success" ||
        nativeReport.value("validated", false) != true)
      throw std::runtime_error("Native C++ volume mesh report did not record validated success.");
    if (!fs::is_regular_file(meshFile) || fs::file_size(meshFile) == 0)
      throw std::runtime_error("Native C++ volume mesh stage produced no MSH 4.1 file.");

    const nlohmann::json routeReportDocument{
        {"schema", "oneflow.straight-rectangular-diffuser.cpp-route-validation"},
        {"version", 1},
        {"route", "occ_native"},
        {"implementation_mode", "CPP"},
        {"implementation", "native_cpp_occ_geometry_and_native_cpp_volume_pipeline"},
        {"implementation_id", implementationId},
        {"configuration_file", configPath.string()},
        {"geometry_file", geometryFile.string()},
        {"mesh_file", meshFile.string()},
        {"native_volume_mesh_report", meshReport.string()},
        {"mesh_summary", nativeReport.value("mesh_metrics", nlohmann::json::object())},
        {"physical_groups", nativeReport.value("physical_groups", nlohmann::json::array())},
        {"validated", true}};
    write_json_file(routeReport, routeReportDocument);
    std::cout << "PASS: Native C++ Straight Rectangular Diffuser OCC Native: "
              << meshFile << std::endl;
    return 0;
  } catch (const std::exception& error) {
    std::cerr << "Native C++ Straight Rectangular Diffuser OCC Native failed: "
              << error.what() << std::endl;
    return 2;
  }
}

int run_oecd_nea_vattenfall_case(
    int argc, char** argv, const std::string& route) {
  std::optional<ONEFLOW::PipelineExecutionContext> pipelineRoot;
  fs::path pipelineEvents;
  try {
    const bool occNative = route == "occ_native";
    const bool genericPlanarCut = route == "generic_planar_cut";
    const bool manualStlAlias = route == "manual_stl";
    if (!occNative && !genericPlanarCut && !manualStlAlias &&
        route != "occ_to_stl")
      throw std::invalid_argument("unsupported OECD/NEA-Vattenfall route: " + route);

    fs::path caseDirectory;
    std::string gmshExecutable;
    std::string operatingMode = "main_left_branch_inlets";
    std::string mshVersion = "4.1";
    double sourceMeshSize = occNative ? 0.05 : 0.03;
    double volumeMeshSize = genericPlanarCut ? 0.06 : 0.05;
    double cutInsetDiameterFactor = 0.5;
    std::string containmentTolerance = genericPlanarCut ? "1.0e-6" : "auto";

    for (int i = 2; i < argc; ++i) {
      const std::string option = argv[i];
      if (option == "--help") {
        std::cout
            << "OneFLOW_Geometry_CLI " << argv[1]
            << " --case-directory <dir> --gmsh <executable> "
               "[--operating-mode main_left_branch_inlets|main_inlets|branch_inlet] "
               "[--mesh-size <m>] [--volume-mesh-size <m>] "
               "[--cut-inset-diameter-factor <factor>] [--containment-tolerance <m|auto>] "
               "[--msh-version 4.1|2.2]\n";
        return 0;
      }
      if (i + 1 >= argc) throw std::invalid_argument("missing value for " + option);
      const std::string value = argv[++i];
      if (option == "--case-directory") caseDirectory = value;
      else if (option == "--gmsh") gmshExecutable = value;
      else if (option == "--operating-mode") operatingMode = value;
      else if (option == "--mesh-size") sourceMeshSize = std::stod(value);
      else if (option == "--volume-mesh-size") volumeMeshSize = std::stod(value);
      else if (option == "--cut-inset-diameter-factor")
        cutInsetDiameterFactor = std::stod(value);
      else if (option == "--containment-tolerance")
        containmentTolerance = value;
      else if (option == "--msh-version") mshVersion = value;
      else throw std::invalid_argument("unknown OECD/NEA route option: " + option);
    }

    if (caseDirectory.empty() || gmshExecutable.empty())
      throw std::invalid_argument(
          "OECD/NEA route requires --case-directory and --gmsh");
    if (operatingMode != "main_left_branch_inlets" &&
        operatingMode != "main_inlets" && operatingMode != "branch_inlet")
      throw std::invalid_argument("unsupported OECD/NEA T-junction operating mode");
    if (!std::isfinite(sourceMeshSize) || sourceMeshSize <= 0.0 ||
        !std::isfinite(volumeMeshSize) || volumeMeshSize <= 0.0)
      throw std::invalid_argument("OECD/NEA source and volume mesh sizes must be positive and finite");
    if (!std::isfinite(cutInsetDiameterFactor) || cutInsetDiameterFactor < 0.0)
      throw std::invalid_argument("cut inset diameter factor must be finite and non-negative");
    if (containmentTolerance != "auto") {
      std::size_t parsed = 0;
      const double value = std::stod(containmentTolerance, &parsed);
      if (parsed != containmentTolerance.size() || !std::isfinite(value) || value <= 0.0)
        throw std::invalid_argument("containment tolerance must be positive and finite, or auto");
    }
    if (mshVersion != "4.1" && mshVersion != "2.2")
      throw std::invalid_argument("--msh-version must be 4.1 or 2.2");
    if (!genericPlanarCut && cutInsetDiameterFactor != 0.5)
      throw std::invalid_argument(
          "--cut-inset-diameter-factor is only configurable for Generic Planar Cut");

    caseDirectory = fs::absolute(caseDirectory).lexically_normal();
    const fs::path repositoryRoot = find_repository_root_from_executable(argv[0]);
    require_external_case_directory(caseDirectory, repositoryRoot);
    ScopedWorkingDirectory workingDirectory(repositoryRoot);

    const fs::path benchmarkPath =
        repositoryRoot /
        "grid/stl_to_gmsh/3d/pipe_tee/oecd_nea_vattenfall/automatic_tetrahedra/benchmark.json";
    const nlohmann::json benchmark = read_json_file(benchmarkPath);
    const auto& geometry = benchmark.at("geometry");
    const double mainDiameter =
        geometry.at("main_pipe").at("inner_diameter").get<double>();
    const double branchDiameter =
        geometry.at("branch_pipe").at("inner_diameter").get<double>();
    const double mainInlet =
        geometry.at("main_pipe").at("inlet_length").get<double>();
    const double mainOutlet =
        geometry.at("main_pipe").at("outlet_length").get<double>();
    const double branchInlet =
        geometry.at("branch_pipe").at("inlet_length").get<double>();

    const fs::path inputDirectory = caseDirectory / "input";
    const fs::path eventsDirectory = caseDirectory / "events";
    const fs::path resultsDirectory = caseDirectory / "results";
    fs::remove_all(inputDirectory);
    fs::remove_all(resultsDirectory);
    fs::create_directories(inputDirectory);
    refresh_route_event_directory(eventsDirectory);
    fs::create_directories(resultsDirectory);

    const std::string routeImplementationId = "oecd_nea_vattenfall." + route;
    pipelineRoot = ONEFLOW::PipelineExecutionContext::CreateRoot(
        "oneflow.mesh_validation.pipe_tee.oecd_nea_vattenfall." + route,
        route);
    pipelineEvents = eventsDirectory / (route + ".events.jsonl");
    append_implementation_event(pipelineEvents, route,
        "stage_start", "RUNNING",
        "Native C++ OECD/NEA " + route + " root execution started.",
        &*pipelineRoot, routeImplementationId);

    const fs::path sourceStl = inputDirectory / (
        genericPlanarCut ? "oecd_nea_vattenfall_generic_source.stl"
                         : "pipe_tee_oecd_nea_vattenfall.stl");
    fs::path sourceGeo = sourceStl;
    sourceGeo.replace_extension(".geo");
    const fs::path sourceSurfaceMesh =
        inputDirectory / (sourceStl.stem().string() + ".surface.msh");
    const fs::path mesh =
        resultsDirectory / "pipe_tee_oecd_nea_vattenfall.msh";
    fs::path meshReport = mesh;
    meshReport.replace_extension(".report.json");
    const std::string volumeStageId =
        genericPlanarCut ? "volume_mesh_generation" : "native_volume_mesh";
    const fs::path meshEvents = eventsDirectory / (volumeStageId + ".events.jsonl");

    const fs::path generatorSource =
        repositoryRoot /
        "grid/stl_to_gmsh/3d/pipe_tee/oecd_nea_vattenfall/geometry/cpp/generate_pipe_tee.cpp";
    const std::vector<std::string> sourceArguments{
        "OneFLOW_Geometry_CLI", "oecd-nea-vattenfall-tee",
        "--output", sourceStl.string(),
        "--gmsh", gmshExecutable,
        "--generator-source", generatorSource.string(),
        "--mesh-size", std::to_string(sourceMeshSize),
        "--msh-version", mshVersion,
        "--main-diameter", std::to_string(mainDiameter),
        "--branch-diameter", std::to_string(branchDiameter),
        "--main-inlet-length", std::to_string(mainInlet),
        "--main-outlet-length", std::to_string(mainOutlet),
        "--branch-inlet-length", std::to_string(branchInlet),
        "--operating-mode", operatingMode};
    std::optional<ONEFLOW::PipelineExecutionContext> sourceExecution;
    const std::string sourceStageId =
        genericPlanarCut ? "source_stl_generation" : "source_geometry_producer";
    sourceExecution = pipelineRoot->CreateChild(
        "oneflow.geometry.oecd_nea_vattenfall.source_geometry",
        sourceStageId);
    std::optional<ImplementationStageScope> sourceStage;
    sourceStage.emplace(eventsDirectory / (sourceStageId + ".events.jsonl"),
        sourceStageId,
        "Native C++ OECD/NEA source geometry generation started.",
        sourceExecution ? &*sourceExecution : nullptr, routeImplementationId);
    const int sourceStatus = invoke_cli_handler(RunOECDNEAVattenfallTeeCommand, sourceArguments);
    if (sourceStage)
      sourceStage->Complete(sourceStatus == 0 ? "PASS" : "FAIL",
          "Native C++ OECD/NEA source geometry generation completed.");
    if (sourceStatus != 0)
      throw std::runtime_error("native C++ OECD/NEA OCC source generation failed");
    if (!fs::is_regular_file(sourceStl) || fs::file_size(sourceStl) == 0 ||
        !fs::is_regular_file(sourceGeo) ||
        !fs::is_regular_file(sourceSurfaceMesh))
      throw std::runtime_error("native C++ OECD/NEA source geometry artifacts are incomplete");

    std::vector<std::string> volumeArguments;
    std::vector<std::string> cutArguments;
    fs::path volumeSurface = sourceStl;
    fs::path volumeManifest = inputDirectory / "region_manifest.json";
    nlohmann::json cutReport;
    nlohmann::json cutManifest;
    nlohmann::json cutInspection;

    if (occNative) {
      volumeArguments = {
          "OneFLOW_Geometry_CLI", "mesh-volume",
          "--geo", sourceGeo.string(),
          "--msh", mesh.string(),
          "--gmsh", gmshExecutable,
          "--msh-version", mshVersion,
          "--working-directory", caseDirectory.string(),
          "--report", meshReport.string(),
          "--events", meshEvents.string(),
          "--implementation-id", routeImplementationId,
          "--stage-id", volumeStageId,
          "--exact-physical-groups",
          "--tjunction-main-diameter", std::to_string(mainDiameter),
          "--tjunction-branch-diameter", std::to_string(branchDiameter),
          "--tjunction-main-inlet-length", std::to_string(mainInlet),
          "--tjunction-main-outlet-length", std::to_string(mainOutlet),
          "--tjunction-branch-inlet-length", std::to_string(branchInlet)};
      const auto volumeExecution = pipelineRoot->CreateChild(
          "oneflow.mesh.occ.native_volume_mesh", "native_volume_mesh");
      volumeArguments.insert(volumeArguments.end(), {
          "--pipeline-definition-id", volumeExecution.pipelineDefinitionId,
          "--execution-id", volumeExecution.executionId,
          "--parent-execution-id", volumeExecution.parentExecutionId,
          "--root-execution-id", volumeExecution.rootExecutionId,
          "--component-id", volumeExecution.componentId});
      std::vector<std::string> portGroups;
      if (operatingMode == "main_left_branch_inlets")
        portGroups = {"main_left_inflow", "main_right_outflow", "branch_inflow"};
      else if (operatingMode == "main_inlets")
        portGroups = {"main_left_inflow", "main_right_inflow", "branch_outflow"};
      else
        portGroups = {"main_left_outflow", "main_right_outflow", "branch_inflow"};
      volumeArguments.emplace_back("--require-group");
      volumeArguments.emplace_back("wall:2");
      for (const auto& group : portGroups) {
        volumeArguments.emplace_back("--require-group");
        volumeArguments.emplace_back(group + ":2");
      }
      volumeArguments.emplace_back("--require-group");
      volumeArguments.emplace_back("fluid_domain:3");
      if (invoke_cli_handler(run_mesh_volume, volumeArguments) != 0)
        throw std::runtime_error("native C++ OECD/NEA OCC Native volume meshing failed");
    } else {
      if (genericPlanarCut) {
        const fs::path cutDirectory = inputDirectory / "generic_planar_cut";
        fs::remove_all(cutDirectory);
        const double mainInset = cutInsetDiameterFactor * mainDiameter;
        const double branchInset = cutInsetDiameterFactor * branchDiameter;
        const std::array<double, 3> mainLeftPoint{
            -mainInlet + mainInset, 0.0, 0.0};
        const std::array<double, 3> mainRightPoint{
            mainOutlet - mainInset, 0.0, 0.0};
        const std::array<double, 3> branchPoint{
            0.0, 0.0, branchInlet - branchInset};
        if (!(mainLeftPoint[0] < mainRightPoint[0]) || branchPoint[2] <= 0.0)
          throw std::invalid_argument(
              "OECD/NEA Generic Planar Cut inset collapses or reverses a port");
        std::map<std::string, std::pair<std::string, std::string>> regionByPlane;
        if (operatingMode == "main_left_branch_inlets") {
          regionByPlane = {
              {"main_left", {"inflow", "main_left_inflow"}},
              {"main_right", {"outflow", "main_right_outflow"}},
              {"branch", {"inflow", "branch_inflow"}}};
        } else if (operatingMode == "main_inlets") {
          regionByPlane = {
              {"main_left", {"inflow", "main_left_inflow"}},
              {"main_right", {"inflow", "main_right_inflow"}},
              {"branch", {"outflow", "branch_outflow"}}};
        } else {
          regionByPlane = {
              {"main_left", {"outflow", "main_left_outflow"}},
              {"main_right", {"outflow", "main_right_outflow"}},
              {"branch", {"inflow", "branch_inflow"}}};
        }
        const nlohmann::json cutRequestDocument{
            {"schema", "oneflow.generic-multi-plane-cut-request"},
            {"version", 1},
            {"planes", nlohmann::json::array({
                {{"name", "main_left"}, {"point", mainLeftPoint},
                 {"normal", {1.0, 0.0, 0.0}}, {"keep_positive", true},
                 {"boundary", {{"subregion_name", regionByPlane.at("main_left").second},
                               {"parent_region", regionByPlane.at("main_left").first}}}},
                {{"name", "main_right"}, {"point", mainRightPoint},
                 {"normal", {1.0, 0.0, 0.0}}, {"keep_positive", false},
                 {"boundary", {{"subregion_name", regionByPlane.at("main_right").second},
                               {"parent_region", regionByPlane.at("main_right").first}}}},
                {{"name", "branch"}, {"point", branchPoint},
                 {"normal", {0.0, 0.0, 1.0}}, {"keep_positive", false},
                 {"boundary", {{"subregion_name", regionByPlane.at("branch").second},
                               {"parent_region", regionByPlane.at("branch").first}}}}})},
            {"case_metadata", {
                {"cut_inset_diameter_factor", cutInsetDiameterFactor},
                {"geometry_parameters", {
                    {"main_diameter", mainDiameter},
                    {"branch_diameter", branchDiameter},
                    {"main_inlet_length", mainInlet},
                    {"main_outlet_length", mainOutlet},
                    {"branch_inlet_length", branchInlet}}}}},
            {"tolerance", 1.0e-7},
            {"generate_caps", true}};
        fs::create_directories(cutDirectory);
        const fs::path cutRequestPath =
            cutDirectory / "generic_plane_request.json";
        {
          std::ofstream requestFile(cutRequestPath);
          if (!requestFile)
            throw std::runtime_error("cannot write OECD/NEA generic plane request JSON");
          requestFile << cutRequestDocument.dump(2) << '\n';
          if (!requestFile)
            throw std::runtime_error("failed writing OECD/NEA generic plane request JSON");
        }
        cutArguments = {
            "OneFLOW_Geometry_CLI", "cut-three",
            "--input", sourceStl.string(),
            "--output-directory", cutDirectory.string(),
            "--request", cutRequestPath.string(),
            "--stage-id", "surface_cut",
            "--operating-mode", operatingMode,
            "--units", "m"};
        const auto cutExecution = pipelineRoot->CreateChild(
            "oneflow.mesh.stl.surface_cut", "surface_cut");
        const fs::path cutEvents = eventsDirectory / "surface_cut.events.jsonl";
        const fs::path cutSurfaceExportEvents =
            eventsDirectory / "cut_surface_export.events.jsonl";
        cutArguments.insert(cutArguments.end(), {
            "--events", cutEvents.string(),
            "--export-events", cutSurfaceExportEvents.string(),
            "--pipeline-definition-id", cutExecution.pipelineDefinitionId,
            "--execution-id", cutExecution.executionId,
            "--parent-execution-id", cutExecution.parentExecutionId,
            "--root-execution-id", cutExecution.rootExecutionId,
            "--component-id", cutExecution.componentId});
        if (invoke_cli_handler(run_cut_three, cutArguments) != 0)
          throw std::runtime_error("native C++ OECD/NEA three-plane STL cut failed");

        volumeSurface = cutDirectory / "closed_surface.stl";
        volumeManifest = cutDirectory / "region_manifest.json";
        const fs::path cutReportPath = cutDirectory / "cut_report.json";
        const fs::path inspectionPath =
            cutDirectory / "closed_surface.inspection.json";
        const fs::path surfaceValidationReportPath =
            cutDirectory / "surface_validation.report.json";
        const auto surfaceValidationExecution = pipelineRoot->CreateChild(
            "oneflow.mesh.stl.surface_validation", "surface_validation");
        ImplementationStageScope surfaceValidationStage(
            eventsDirectory / "surface_validation.events.jsonl",
            "surface_validation",
            "Native C++ Generic Planar Cut surface validation started.",
            &surfaceValidationExecution, routeImplementationId);
        if (!fs::is_regular_file(volumeSurface) ||
            !fs::is_regular_file(volumeManifest) ||
            !fs::is_regular_file(cutReportPath))
          throw std::runtime_error("native C++ OECD/NEA cut artifact set is incomplete");

        cutReport = read_json_file(cutReportPath);
        cutManifest = read_json_file(volumeManifest);
        if (cutReport.value("analytic_geometry_metadata_read", true) ||
            cutReport.value("source_region_manifest_read", true) ||
            !cutReport.value("closed_surface_is_closed", false))
          throw std::runtime_error("Generic Planar Cut violated its blind-input closed-shell contract");
        if (cutManifest.value("closed_surface_sha256", std::string{}) !=
            sha256(read_bytes(volumeSurface)))
          throw std::runtime_error("Generic Planar Cut region manifest checksum is stale");

        const auto& regions = cutManifest.at("regions");
        for (const char* name : {"wall", "inflow", "outflow"}) {
          if (!regions.contains(name) ||
              regions.at(name).value("triangle_count", 0) <= 0)
            throw std::runtime_error(
                std::string("Generic Planar Cut produced an empty or missing region: ") + name);
        }
        const auto& subregions = cutManifest.at("subregions");
        const std::map<std::string, std::string> expectedParents =
            operatingMode == "main_left_branch_inlets"
                ? std::map<std::string, std::string>{
                      {"main_left", "inflow"}, {"main_right", "outflow"},
                      {"branch", "inflow"}}
                : operatingMode == "main_inlets"
                ? std::map<std::string, std::string>{
                      {"main_left", "inflow"}, {"main_right", "inflow"},
                      {"branch", "outflow"}}
                : std::map<std::string, std::string>{
                      {"main_left", "outflow"}, {"main_right", "outflow"},
                      {"branch", "inflow"}};
        for (const auto& [port, expectedParent] : expectedParents) {
          bool found = false;
          for (auto item = subregions.begin(); item != subregions.end(); ++item) {
            if (item.key().rfind(port + "_", 0) != 0) continue;
            found = true;
            if (item.value().value("parent_region", std::string{}) != expectedParent)
              throw std::runtime_error(
                  "Generic Planar Cut port subregion has the wrong parent region: " + port);
          }
          if (!found)
            throw std::runtime_error("Generic Planar Cut manifest is missing port subregion: " + port);
        }

        // Independently reconstruct the requested planes from the original
        // benchmark dimensions. Never derive expected values from cut_report.
        const std::map<std::string, std::array<double, 3>> expectedPoints{
            {"main_left", {-mainInlet + mainInset, 0.0, 0.0}},
            {"main_right", {mainOutlet - mainInset, 0.0, 0.0}},
            {"branch", {0.0, 0.0, branchInlet - branchInset}}};
        const std::map<std::string, std::array<double, 3>> expectedNormals{
            {"main_left", {1.0, 0.0, 0.0}},
            {"main_right", {1.0, 0.0, 0.0}},
            {"branch", {0.0, 0.0, 1.0}}};
        const std::map<std::string, std::string> expectedKeep{
            {"main_left", "positive"}, {"main_right", "negative"},
            {"branch", "negative"}};
        const auto& reportedPlanes = cutReport.at("cutting_planes");
        if (reportedPlanes.size() != expectedPoints.size())
          throw std::runtime_error("Generic Planar Cut report has an unexpected number of planes");
        constexpr double planeTolerance = 1.0e-10;
        for (const auto& [name, expectedPoint] : expectedPoints) {
          if (!reportedPlanes.contains(name))
            throw std::runtime_error("Generic Planar Cut report is missing plane: " + name);
          const auto& actual = reportedPlanes.at(name);
          for (std::size_t axis = 0; axis < 3; ++axis) {
            if (std::abs(actual.at("point").at(axis).get<double>() - expectedPoint[axis]) > planeTolerance ||
                std::abs(actual.at("normal").at(axis).get<double>() - expectedNormals.at(name)[axis]) > planeTolerance)
              throw std::runtime_error("Generic Planar Cut report plane differs from original request: " + name);
          }
          if (actual.value("keep", std::string{}) != expectedKeep.at(name))
            throw std::runtime_error("Generic Planar Cut report keep-side differs from original request: " + name);
        }

        std::vector<std::string> inspectArguments{
            "OneFLOW_Geometry_CLI", "inspect-stl",
            "--input", volumeSurface.string(),
            "--output", inspectionPath.string()};
        const auto inspectionExecution = pipelineRoot->CreateChild(
            "oneflow.mesh.stl.shell_inspection", "stl_shell_inspection");
        const fs::path inspectionEvents =
            eventsDirectory / "stl_shell_inspection.events.jsonl";
        inspectArguments.insert(inspectArguments.end(), {
            "--events", inspectionEvents.string(),
            "--pipeline-definition-id", inspectionExecution.pipelineDefinitionId,
            "--execution-id", inspectionExecution.executionId,
            "--parent-execution-id", inspectionExecution.parentExecutionId,
            "--root-execution-id", inspectionExecution.rootExecutionId,
            "--component-id", inspectionExecution.componentId});
        if (invoke_cli_handler(run_inspect_stl, inspectArguments) != 0)
          throw std::runtime_error("native C++ Generic Planar Cut shell inspection failed");
        cutInspection = read_json_file(inspectionPath);
        const auto& topology = cutInspection.at("topology");
        if (cutInspection.value("topology_assessment", std::string{}) != "evaluated" ||
            cutInspection.value("triangle_count", 0) <= 0 ||
            cutInspection.value("degenerate_triangle_count", 0) != 0 ||
            !topology.value("is_closed_two_manifold", false) ||
            !topology.value("is_closed_genus_zero_shell", false) ||
            !topology.value("has_consistent_outward_orientation", false) ||
            topology.value("connected_component_count", 0) != 1)
          throw std::runtime_error(
              "Generic Planar Cut failed independent native closed-shell inspection");

        const auto validatedManifest =
            ONEFLOW::ReadAndValidateStlSurfaceRegionManifest(volumeManifest, volumeSurface);
        if (validatedManifest.regions.size() != 3 ||
            validatedManifest.subregions.size() != expectedParents.size())
          throw std::runtime_error(
              "Generic Planar Cut region manifest does not match the required region/subregion contract");
        nlohmann::json surfaceValidationReport{
            {"schema", "oneflow.surface-validation-report"},
            {"version", 1},
            {"status", "PASS"},
            {"implementation_id", routeImplementationId},
            {"stage_id", "surface_validation"},
            {"language", "cpp"},
            {"blind_input", {
                {"analytic_geometry_metadata_read", false},
                {"source_region_manifest_read", false}}},
            {"closed_surface", {
                {"file", volumeSurface.string()},
                {"sha256", validatedManifest.closedSurfaceSha256},
                {"triangle_count", cutInspection.value("triangle_count", 0)},
                {"topology", topology}}},
            {"regions", nlohmann::json::object()},
            {"subregions", nlohmann::json::object()},
            {"manifest_validation", "PASS"},
            {"plane_request_validation", "PASS"}};
        for (const auto& [name, artifact] : validatedManifest.regions)
          surfaceValidationReport["regions"][name] = {
              {"sha256", artifact.sha256},
              {"triangle_count", artifact.triangleCount}};
        for (const auto& [name, artifact] : validatedManifest.subregions)
          surfaceValidationReport["subregions"][name] = {
              {"sha256", artifact.sha256},
              {"triangle_count", artifact.triangleCount},
              {"parent_region", artifact.parentRegion}};
        write_json_file(surfaceValidationReportPath, surfaceValidationReport);
        surfaceValidationStage.Complete(
            "PASS", "Blind-input, native topology, and manifest partition validation passed.");
      }

      volumeArguments = {
          "OneFLOW_Geometry_CLI", "mesh-stl-volume",
          "--stl", volumeSurface.string(),
          "--region-manifest", volumeManifest.string(),
          "--msh", mesh.string(),
          "--gmsh", gmshExecutable,
          "--msh-version", mshVersion,
          "--report", meshReport.string(),
          "--events", meshEvents.string(),
          "--implementation-id", routeImplementationId,
          "--stage-id", volumeStageId,
          "--working-directory", caseDirectory.string(),
          "--mesh-size-min", std::to_string(volumeMeshSize),
          "--mesh-size-max", std::to_string(volumeMeshSize),
          "--surface-angle-degrees", "40",
          "--curve-angle-degrees", "180",
          "--tjunction-main-diameter", std::to_string(mainDiameter),
          "--tjunction-branch-diameter", std::to_string(branchDiameter),
          "--tjunction-main-inlet-length", std::to_string(mainInlet),
          "--tjunction-main-outlet-length", std::to_string(mainOutlet),
          "--tjunction-branch-inlet-length", std::to_string(branchInlet)};
      {
        const auto adapterExecution = pipelineRoot->CreateChild(
            "oneflow.mesh.stl.native_volume_mesh_adapter",
            "stl_volume_mesh_adapter");
        const fs::path adapterEvents =
            eventsDirectory / "stl_volume_mesh_adapter.events.jsonl";
        volumeArguments.insert(volumeArguments.end(), {
            "--implementation-events", adapterEvents.string(),
            "--pipeline-definition-id", adapterExecution.pipelineDefinitionId,
            "--execution-id", adapterExecution.executionId,
            "--parent-execution-id", adapterExecution.parentExecutionId,
            "--root-execution-id", adapterExecution.rootExecutionId,
            "--component-id", adapterExecution.componentId});
        if (containmentTolerance != "auto") {
          volumeArguments.emplace_back("--tjunction-containment-tolerance");
          volumeArguments.emplace_back(containmentTolerance);
        }
      }
      if (invoke_cli_handler(run_mesh_stl_volume, volumeArguments) != 0)
        throw std::runtime_error("native C++ OECD/NEA STL volume meshing failed");
    }

    if (!fs::is_regular_file(mesh) || fs::file_size(mesh) == 0 ||
        !fs::is_regular_file(meshReport))
      throw std::runtime_error("native C++ OECD/NEA volume mesh or report is missing");
    const nlohmann::json meshReportValue = read_json_file(meshReport);
    if (!meshReportValue.value("validated", false) ||
        meshReportValue.value("status", std::string{}) != "success")
      throw std::runtime_error("native C++ OECD/NEA volume mesh report did not confirm validation");

    nlohmann::json routeReport{
        {"schema", "oneflow.oecd-nea-vattenfall-tjunction.route-validation"},
        {"version", 1},
        {"status", "success"},
        {"validated", true},
        {"route", route},
        {"implementation",
            genericPlanarCut
                ? "native_cpp_occ_source_native_cpp_three_plane_cutter_native_cpp_stl_volume_mesher"
                : occNative
                    ? "native_cpp_oecd_nea_occ_volume_mesher"
                    : "native_cpp_oecd_nea_occ_source_native_cpp_stl_volume_mesher"},
        {"commands", {
            {"source_geometry", sourceArguments},
            {"native_volume_mesh", volumeArguments}}},
        {"geometry_variant", "oecd_nea_vattenfall"},
        {"operating_mode", operatingMode},
        {"geometry_parameters", {
            {"main_inner_diameter_m", mainDiameter},
            {"branch_inner_diameter_m", branchDiameter},
            {"main_left_terminal_x_m", -mainInlet},
            {"main_right_terminal_x_m", mainOutlet},
            {"branch_terminal_z_m", branchInlet}}},
        {"source_surface_mesh_size_m", sourceMeshSize},
        {"requested_volume_mesh_size_m", volumeMeshSize},
        {"source_geometry_file", sourceGeo.string()},
        {"source_surface_mesh", sourceSurfaceMesh.string()},
        {"source_surface_stl", sourceStl.string()},
        {"mesh_file", mesh.string()},
        {"native_volume_mesh_report", meshReportValue}};
    if (genericPlanarCut) {
      routeReport["commands"]["native_three_plane_cut"] = cutArguments;
      routeReport["commands"]["native_stl_volume_mesh"] = volumeArguments;
      routeReport["cut_inset_diameter_factor"] = cutInsetDiameterFactor;
      routeReport["cut_surface_stl"] = volumeSurface.string();
      routeReport["cut_report"] = cutReport;
      routeReport["cut_region_manifest"] = cutManifest;
      routeReport["cut_surface_inspection"] = cutInspection;
    }
    if (manualStlAlias) {
      routeReport["temporary_alias"] = true;
      routeReport["aliased_route"] = "occ_to_stl";
      routeReport["note"] =
          "This OECD/NEA Manual STL entry temporarily reuses the validated OCC-to-STL producer; it is not an independent Manual STL algorithm.";
    }
    const fs::path routeReportPath = resultsDirectory /
        (genericPlanarCut
             ? "oecd_nea_vattenfall_generic_planar_cut.route-report.json"
             : route + ".route-report.json");
    write_json_file(routeReportPath, routeReport);

    const std::size_t tetrahedra =
        meshReportValue.value("tetrahedral_topology", nlohmann::json::object())
            .value("tetrahedron_count", 0);
    std::cout << "PASS: native C++ OECD/NEA-Vattenfall " << route
              << " generated " << mesh << " with " << tetrahedra
              << " TETRA_4 elements.\n"
              << "  Report: " << meshReport << "\n"
              << "  Route evidence: " << routeReportPath << "\n";
    if (pipelineRoot)
      append_implementation_event(pipelineEvents, route,
          "stage_end", "PASS",
          "Native C++ OECD/NEA " + route + " root execution completed.",
          &*pipelineRoot, "oecd_nea_vattenfall." + route);
    return 0;
  } catch (const std::exception& error) {
    if (pipelineRoot) {
      try {
        append_implementation_event(pipelineEvents, route,
            "stage_end", "FAIL", error.what(), &*pipelineRoot,
            "oecd_nea_vattenfall." + route);
      } catch (...) {}
    }
    std::cerr << "Native C++ OECD/NEA-Vattenfall route failed: "
              << error.what() << '\n';
    return 2;
  }
}

int main(int argc,char** argv){
 std::signal(SIGINT, mark_implementation_interrupted);
 std::signal(SIGTERM, mark_implementation_interrupted);
 try{
  if(argc>1 && std::string(argv[1])=="crawford-y-junction-geometry")
    return RunCrawfordYJunctionGeometryCommand(argc,argv);
  if(argc>1 && std::string(argv[1])=="oecd-nea-vattenfall-occ-native-case")
    return run_oecd_nea_vattenfall_case(argc,argv,"occ_native");
  if(argc>1 && std::string(argv[1])=="oecd-nea-vattenfall-occ-to-stl-case")
    return run_oecd_nea_vattenfall_case(argc,argv,"occ_to_stl");
  if(argc>1 && std::string(argv[1])=="oecd-nea-vattenfall-manual-stl-alias-case")
    return run_oecd_nea_vattenfall_case(argc,argv,"manual_stl");
  if(argc>1 && std::string(argv[1])=="oecd-nea-vattenfall-generic-planar-cut-case")
    return run_oecd_nea_vattenfall_case(argc,argv,"generic_planar_cut");
  if(argc>1 && std::string(argv[1])=="convert-stl") return run_convert_stl(argc,argv);
  if(argc>1 && std::string(argv[1])=="mesh-volume") return run_mesh_volume(argc,argv);
  if(argc>1 && std::string(argv[1])=="rectangular-diffuser-occ-native-case")
    return run_rectangular_diffuser_occ_native_case(argc,argv);
  if(argc>1 && std::string(argv[1])=="pipe-bend-occ-to-stl-case") return run_pipe_bend_occ_to_stl_case(argc,argv);
  if(argc>1 && std::string(argv[1])=="mesh-stl-volume") return run_mesh_stl_volume(argc,argv);
  if(argc>1 && std::string(argv[1])=="circular-tee-occ-stl-volume") return run_circular_tee_occ_stl_volume(argc,argv);
  if(argc>1 && std::string(argv[1])=="circular-tee-occ-native-case") return run_circular_tee_occ_native_case(argc,argv);
  if(argc>1 && std::string(argv[1])=="circular-tee-occ-stl-volume-case") return run_circular_tee_occ_stl_volume_case(argc,argv);
  if(argc>1 && std::string(argv[1])=="circular-tee-generic-planar-cut-volume") return run_circular_tee_generic_planar_cut_volume(argc,argv);
  if(argc>1 && std::string(argv[1])=="inspect-stl") return run_inspect_stl(argc,argv);
  if(argc>1 && std::string(argv[1])=="export-tjunction") return run_export_tjunction(argc,argv);
  if(argc>1 && std::string(argv[1])=="export-tjunction-msh") return run_export_tjunction_msh(argc,argv);
  if(argc>1 && std::string(argv[1])=="export-named-surface-msh") return run_export_named_surface_msh(argc,argv);
  if(argc>1 && std::string(argv[1])=="oecd-nea-vattenfall-tee")
    return RunOECDNEAVattenfallTeeCommand(argc,argv);
  if(argc>1 && std::string(argv[1])=="circular-tee-occ-native")
    return RunCircularTeeOccNativeCommand(argc,argv);
  if(argc>1 && std::string(argv[1])=="circular-tee-occ-surface")
    return RunCircularTeeOccSurfaceCommand(argc,argv);
  if(argc>1 && std::string(argv[1])=="square-tee-stl")
    return RunSquarePipeTeeManualStlCommand(argc,argv);
  if(argc>1 && std::string(argv[1])=="square-tee-occ-geo")
    return RunSquarePipeTeeOccGeoCommand(argc,argv);
  if(argc>1 && std::string(argv[1])=="square-tee-export")
    return RunSquarePipeTeeOccExportCommand(argc,argv);
  int firstOption=1;
  if(argc>1 && std::string(argv[1])=="hexagonal-duct")
    return RunHexagonalDuctCommand(argc,argv);
  if(argc>1 && std::string(argv[1])=="hexagonal-duct-occ-geo")
    return RunHexagonalDuctOccGeoCommand(argc,argv);
  if(argc>1 && std::string(argv[1])=="rectangular-duct")
    return RunRectangularDuctCommand(argc,argv);
  if(argc>1 && std::string(argv[1])=="rectangular-duct-occ-geo")
    return RunRectangularDuctOccGeoCommand(argc,argv);
  if(argc>1 && std::string(argv[1])=="variable-section-pipe")
    return RunVariableSectionPipeCommand(argc,argv);
  if(argc>1 && std::string(argv[1])=="variable-section-pipe-occ-geo")
    return RunVariableSectionPipeOccGeoCommand(argc,argv);
  if(argc>1 && std::string(argv[1])=="rectangular-diffuser")
    return RunRectangularDiffuserCommand(argc,argv);
  if(argc>1 && std::string(argv[1])=="rectangular-diffuser-occ-geo")
    return RunRectangularDiffuserOccGeoCommand(argc,argv);
  if(argc>1 && std::string(argv[1])=="rectangular-c-bend-diffuser")
    return RunRectangularCBendDiffuserCommand(argc,argv);
  if(argc>1 && std::string(argv[1])=="rectangular-c-bend-diffuser-occ-geo")
    return RunRectangularCBendDiffuserOccGeoCommand(argc,argv);
  if(argc>1 && std::string(argv[1])=="cut-request") return run_cut_request(argc,argv);
   if(argc>1 && std::string(argv[1])=="cut") return run_cut(argc,argv);
  if(argc>1 && std::string(argv[1])=="cut-three") return run_cut_three(argc,argv);
  if(argc>1 && std::string(argv[1])=="validate-square-tee") return run_validate_square_tee(argc,argv);
  if(argc>1 && std::string(argv[1])=="pipe-bend-occ-geo") return run_occ_geo(argc,argv,"pipe-bend");
   if(argc>1 && std::string(argv[1])=="s-bend-occ-geo") return run_occ_geo(argc,argv,"s-bend");
   if(argc>1 && std::string(argv[1])=="occ-geo") return run_occ_geo(argc,argv,"pipe-bend");
  if(argc>1 && std::string(argv[1])=="list"){std::cout<<"pipe-bend\ns-bend\ncircular-pipe\nrectangular-duct\nhexagonal-duct\nrectangular-diffuser\nrectangular-c-bend-diffuser\nvariable-section-pipe\noecd-nea-vattenfall-tee\ncircular-tee-occ-native\ncircular-tee-occ-surface\n";return 0;}
  if(argc>1 && std::string(argv[1])=="--help"){std::cout<<"OneFLOWGeometry <geometry> [options] | cut-request --input <file.stl> --request <planes.json> --output-directory <dir> | cut --input <file.stl> --output-directory <dir> [--config <geometry.json> | --inlet-length <m> --diffuser-length <m> --outlet-length <m> --inlet-divisions <n> --outlet-divisions <n>] [--events <jsonl> --implementation-id <id> --stage-id <id>] | cut-three [T-junction adapter options] | validate-square-tee --mesh <file.msh> [--operating-mode <mode>] [--output <report.json>] | occ-geo --geometry <name> [options]\nGeometries: pipe-bend, s-bend, circular-pipe, rectangular-duct, hexagonal-duct, rectangular-diffuser, rectangular-c-bend-diffuser, variable-section-pipe\nOperations: oecd-nea-vattenfall-occ-native-case, oecd-nea-vattenfall-occ-to-stl-case, oecd-nea-vattenfall-manual-stl-alias-case, oecd-nea-vattenfall-generic-planar-cut-case, circular-tee-occ-native-case --case-directory <dir> --gmsh <executable> [--mesh-size <mm>], circular-tee-occ-stl-volume-case --case-directory <dir> --gmsh <executable> [--mesh-size <mm>], circular-tee-generic-planar-cut-volume --case-directory <dir> --gmsh <executable> [--mesh-size <mm>], mesh-volume --geo <file.geo>, mesh-stl-volume --stl <file.stl> --region-manifest <manifest.json> --msh <file.msh> --gmsh <executable> [--mesh-size-min <m> --mesh-size-max <m>], circular-tee-occ-stl-volume --geometry-output <file.geo> --surface-mesh <file.msh> --stl <file.stl> --msh <file.msh> --gmsh <executable> [--mesh-size <m>], mesh-volume --geo <file.geo> --msh <file.msh> --gmsh <executable> --msh-version 4.1|2.2 --report <report.json> --events <events.jsonl> [--require-group <name>], convert-stl --input <file> --output <file> --format ascii|binary, inspect-stl --input <file> [--output report.json] [--topology-weld-tolerance <value>] [--require-closed true|false], export-tjunction --request <json> --result <json>, export-tjunction-msh --mesh <file.msh> --output <file.stl> --result <result.json> [--msh-version 4.1|2.2] [--operating-mode <mode>], export-named-surface-msh --mesh <file.msh> --output <file.stl> --msh-version 4.1|2.2 --map-group <physical=region[:subregion]>, oecd-nea-vattenfall-tee, circular-tee-occ-native, circular-tee-occ-surface, square-tee-stl, square-tee-occ-geo, square-tee-export, rectangular-duct-occ-geo, hexagonal-duct-occ-geo, rectangular-diffuser-occ-geo, rectangular-c-bend-diffuser, rectangular-c-bend-diffuser-occ-geo, variable-section-pipe-occ-geo, cut, cut-three, occ-geo (inspectable OpenCASCADE GEO; pipe-bend and s-bend aliases retained)\n";return 0;}
  Config c;
  if(argc>1 && (std::string(argv[1])=="pipe-bend"||std::string(argv[1])=="s-bend"||std::string(argv[1])=="circular-pipe")){
    c.geometry=argv[1];firstOption=2;
    // Match SBendParameters and the Python geometry contract. The shorter
    // pipe-bend defaults are not valid for the S-bend cut-plane stations.
    // Apply geometry defaults before parsing options so explicit CLI overrides
    // remain authoritative.
    if(c.geometry=="s-bend"){
      c.inlet=3.0;
      c.outlet=3.0;
    }
  }
  const std::string defaultName = c.geometry=="pipe-bend" ? "pipe_bend_90_degree" :
      c.geometry=="s-bend" ? "pipe_bend_s_bend_constant_diameter" : "circular_pipe";
  std::filesystem::path output =
      default_user_data_root() / "mesh-generation" / "generated_stl" /
      defaultName / (defaultName + ".stl");
  for(int i=firstOption;i<argc;++i){std::string a=argv[i];auto val=[&](){if(i+1>=argc)throw std::invalid_argument("missing value for "+a);return std::string(argv[++i]);};
   if(a=="--output")output=val();
   else if(a=="--radius")c.radius=std::stod(val());
   else if(a=="--bend-radius")c.bend_radius=std::stod(val());
   else if(a=="--inlet-length")c.inlet=std::stod(val());
   else if(a=="--outlet-length")c.outlet=std::stod(val());
   else if(a=="--angle-degrees")c.angle=std::stod(val());
   else if(a=="--centerline-radius")c.centerline_radius=std::stod(val());
   else if(a=="--arc-angle-degrees")c.arc_angle=std::stod(val());
   else if(a=="--arc-divisions")c.arc_div=std::stoi(val());
   else if(a=="--length")c.length=std::stod(val());
   else if(a=="--circumferential-divisions")c.circum=std::stoi(val());
   else if(a=="--bend-divisions")c.bend=std::stoi(val());
   else if(a=="--inlet-divisions")c.inlet_div=std::stoi(val());
   else if(a=="--outlet-divisions")c.outlet_div=std::stoi(val());
   else if(a=="--axial-divisions")c.axial_div=std::stoi(val());
   else if(a=="--units")c.units=val();
   else throw std::invalid_argument("unknown option: "+a);
  }
  if(c.units!="m"&&c.units!="mm"&&c.units!="cm"&&c.units!="in")throw std::invalid_argument("units must be one of m, mm, cm, in");
  output=std::filesystem::absolute(output);
  auto root=find_repository_root();auto target=std::filesystem::weakly_canonical(output.parent_path());
  auto rel=target.lexically_relative(root);if(!rel.empty()&&*rel.begin()!=std::filesystem::path(".."))throw std::invalid_argument("output must be outside the current source working tree");
  auto [points,faces]=build(c);write(output,c,points,faces);
  std::cout<<"PASS: "<<output<<" ("<<points.size()<<" vertices, "<<faces.size()<<" triangles)\n";
 }catch(const std::exception& e){std::cerr<<"geometry generation failed: "<<e.what()<<'\n';return 2;}return 0;
}
