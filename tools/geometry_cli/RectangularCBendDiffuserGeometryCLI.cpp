#include "RectangularCBendDiffuserGeometryCLI.h"
#include "GeometryHash.h"
#include "RectangularCBendDiffuserGeometryConstructors.h"
#include "StlMeshIO.h"
#include "StlSurfaceTopology.h"
#include <nlohmann/json.hpp>
#include <algorithm>
#include <cmath>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <iomanip>
#include <sstream>
#include <array>
#include <vector>
#include <iterator>
#include <set>
#include <stdexcept>
#include <string>
namespace {
using Json=nlohmann::json;using namespace ONEFLOW;
std::string Read(const std::filesystem::path&p){std::ifstream f(p,std::ios::binary);if(!f)throw std::runtime_error("Cannot read "+p.string());return {std::istreambuf_iterator<char>(f),{}};}
std::string Hash(const std::filesystem::path&p){return ComputeSha256(Read(p));}
void Save(const std::filesystem::path&p,const Json&j){std::ofstream f(p);if(!f)throw std::runtime_error("Cannot write "+p.string());f<<j.dump(2)<<'\n';if(!f)throw std::runtime_error("Failed writing "+p.string());}

void CheckOutputOutsideSource(const std::filesystem::path& p) {
 for (auto root=std::filesystem::current_path(); !root.empty(); root=root.parent_path()) {
  if (std::filesystem::is_directory(root/"grid") && std::filesystem::is_directory(root/"codes")) {
   auto rel=std::filesystem::weakly_canonical(p.parent_path()).lexically_relative(root);
   if (!rel.empty() && *rel.begin()!=std::filesystem::path(".."))
    throw std::invalid_argument("Generated geometry must stay outside the source repository");
   return;
  }
  if (root.parent_path()==root) break;
 }
}

struct Input{RectangularCBendDiffuserParameters p;std::string units;Json definition;};
Input ReadConfig(const std::filesystem::path&path){std::ifstream f(path);if(!f)throw std::runtime_error("Cannot open C-bend contract: "+path.string());Json d;f>>d;
 if(d.value("schema",std::string{})!="oneflow.pipe-geometry"||d.value("version",0)!=1||d.value("id",std::string{})!="pipe_bend_c_bend_rectangular_diffuser")throw std::invalid_argument("Unsupported C-bend geometry contract");
 Input in;in.units=d.value("units",std::string("m"));if(in.units!="m"&&in.units!="mm"&&in.units!="cm"&&in.units!="in")throw std::invalid_argument("Unsupported C-bend units");
 const auto&g=d.at("geometry");const auto&c=g.at("centerline");const auto&s=g.at("cross_section");
 if(c.value("kind",std::string{})!="planar_circular_arcs"||s.value("kind",std::string{})!="rectangular"||s.at("parameters").value("profile",std::string{})!="piecewise_linear")throw std::invalid_argument("Expected planar circular arcs and piecewise-linear rectangular sections");
 in.p.centerlineRadius=c.at("parameters").at("centerline_radius").get<double>();in.p.arcAnglesDegrees=c.at("parameters").at("arc_angles_degrees").get<std::vector<double>>();
 for(const auto&v:s.at("parameters").at("station_width_height_pairs")){if(!v.is_array()||v.size()!=3)throw std::invalid_argument("Section stations must be [arc_length,width,height]");in.p.sectionStations.push_back({v[0].get<double>(),v[1].get<double>(),v[2].get<double>()});}
 in.p.arcDivisionsPerSegment=d.value("discretization",Json::object()).value("arc_divisions_per_segment",8);ValidateRectangularCBendDiffuserParameters(in.p);in.definition=d;return in;}
void WriteArtifacts(const std::filesystem::path&out,const Input&in,const StlSurfaceSweepResult&s,const StlSurfaceTopologyReport&t,double analytic){
 std::filesystem::create_directories(out.parent_path());StlMeshWriter::WriteASCII(out.string(),s.mesh);
 Json regions={{"schema","oneflow.stl-surface-regions"},{"version",1},{"closed_surface_file",out.filename().string()},{"closed_surface_sha256",Hash(out)},{"regions",Json::object()}},counts=Json::object();
 for(const std::string name:{"wall","inflow","outflow"}){StlMesh part;part.header="OneFLOW C-bend "+name;for(std::size_t i=0;i<s.mesh.triangles.size();++i)if(s.triangleRegions.at(i)==name)part.triangles.push_back(s.mesh.triangles[i]);if(part.triangles.empty())throw std::runtime_error("Empty semantic region "+name);
 auto path=out.parent_path()/(out.stem().string()+"."+name+".stl");StlMeshWriter::WriteASCII(path.string(),part);regions["regions"][name]={{"file",path.filename().string()},{"triangle_count",part.triangles.size()},{"sha256",Hash(path)}};counts[name]=part.triangles.size();}
 Save(out.parent_path()/"region_manifest.json",regions);std::set<std::array<double,3>>vertices;for(const auto&tri:s.mesh.triangles)for(const auto&v:tri.vertices)vertices.insert(v);
 Json stations=Json::array();for(const auto&v:in.p.sectionStations)stations.push_back({v.arcLength,v.width,v.height});
 Json parameters={{"centerline_radius",in.p.centerlineRadius},{"arc_angles_degrees",in.p.arcAnglesDegrees},{"station_width_height_pairs",stations},{"arc_divisions_per_segment",in.p.arcDivisionsPerSegment}};
 Json definition={{"kind","rectangular_c_bend_diffuser"},{"units",in.units},{"parameters",parameters}};
 double rel=std::abs(t.signedVolume-analytic)/analytic;
 Json m={{"schema","oneflow.stl-geometry-manifest"},{"version",1},{"asset_id","geometry.variable_section_duct.rectangular_c_bend_diffuser"},{"geometry","rectangular_c_bend_diffuser"},{"units",in.units},
 {"parameters",parameters},{"definition",definition},
 {"definition_sha256",ComputeSha256(definition.dump())},{"generator",{{"name","oneflow_rectangular_c_bend_cpp"},{"version","1.0"},{"source","RectangularCBendDiffuserGeometryCLI.cpp"},{"source_sha256",ComputeSha256(Read(std::filesystem::path(__FILE__)))}}},{"surface",{{"vertex_count",vertices.size()},{"triangle_count",s.mesh.triangles.size()},{"watertight",t.IsClosedTwoManifold()},{"signed_volume",t.signedVolume},{"analytic_volume",analytic},{"relative_volume_error",rel}}},
 {"region_manifest","region_manifest.json"},{"region_triangle_counts",counts},{"stl_file",out.filename().string()},{"stl_sha256",Hash(out)},
 {"intended_gmsh_physical_groups",{{"surface",{"wall","inflow","outflow"}},{"volume",{"fluid_domain"}}}}};
 auto sidecar=out;sidecar.replace_extension(".geometry.json");Save(sidecar,m);
}

std::string BuildOccGeoText(const Input& in,double meshSize,double mshVersion){
 const auto stations=BuildRectangularCBendDiffuserStations(in.p);
 std::ostringstream g;g<<std::setprecision(17);
 g<<"// Generated by the shared OneFLOW C++ rectangular C-bend geometry kernel.\n"
  <<"SetFactory(\"OpenCASCADE\");\n"
  <<"Mesh.MeshSizeMin = "<<meshSize<<";\nMesh.MeshSizeMax = "<<meshSize<<";\n"
  <<"Mesh.MshFileVersion = "<<mshVersion<<";\nMesh.Algorithm3D = 1;\n";
 int pointTag=1,curveTag=1,loopTag=1001;std::vector<int> loops;
 for(const auto& station:stations){
  std::array<double,3> binormal={
   station.tangent[1]*station.normal[2]-station.tangent[2]*station.normal[1],
   station.tangent[2]*station.normal[0]-station.tangent[0]*station.normal[2],
   station.tangent[0]*station.normal[1]-station.tangent[1]*station.normal[0]};
  std::vector<int> points,curves;
  for(const auto& profile:station.profile){
   std::array<double,3> xyz;
   for(int k=0;k<3;++k)xyz[k]=station.center[k]+profile.u*station.normal[k]+profile.v*binormal[k];
   g<<"Point("<<pointTag<<") = {"<<xyz[0]<<", "<<xyz[1]<<", "<<xyz[2]<<", "<<meshSize<<"};\n";
   points.push_back(pointTag++);
  }
  for(int i=0;i<4;++i){g<<"Line("<<curveTag<<") = {"<<points[i]<<", "<<points[(i+1)%4]<<"};\n";curves.push_back(curveTag++);}
  g<<"Curve Loop("<<loopTag<<") = {";for(std::size_t i=0;i<curves.size();++i){if(i)g<<", ";g<<curves[i];}g<<"};\n";
  loops.push_back(loopTag++);
 }
 g<<"ThruSections(1) = {";for(std::size_t i=0;i<loops.size();++i){if(i)g<<", ";g<<loops[i];}g<<"};\n"
  <<"fluid[] = {1};\nboundary[] = Abs(Boundary{ Volume{fluid[]}; });\n";
 const auto& first=in.p.sectionStations.front();const auto& last=in.p.sectionStations.back();
 const auto& a=stations.front().center;const auto& b=stations.back().center;
 const double eps=std::max(1.0e-6,meshSize*1.0e-3);
 g<<"inlet[] = Surface In BoundingBox{"<<a[0]-eps<<", "<<a[1]-first.width<<", "<<-first.height<<", "<<a[0]+eps<<", "<<a[1]+first.width<<", "<<first.height<<"};\n"
  <<"outlet[] = Surface In BoundingBox{"<<b[0]-last.width<<", "<<b[1]-eps<<", "<<-last.height<<", "<<b[0]+last.width<<", "<<b[1]+eps<<", "<<last.height<<"};\n"
  <<"wall[] = boundary[];\nwall[] -= inlet[];\nwall[] -= outlet[];\n"
  <<"Physical Surface(\"wall\", 1) = {wall[]};\n"
  <<"Physical Surface(\"inflow\", 2) = {inlet[]};\n"
  <<"Physical Surface(\"outflow\", 3) = {outlet[]};\n"
  <<"Physical Volume(\"fluid_domain\", 1) = {fluid[]};\n";
 return g.str();
}
}
int RunRectangularCBendDiffuserCommand(int argc,char**argv){try{std::filesystem::path config,out;for(int i=2;i<argc;++i){std::string a=argv[i];if(i+1>=argc)throw std::invalid_argument("Missing value for "+a);std::string v=argv[++i];if(a=="--config")config=v;else if(a=="--output")out=v;else throw std::invalid_argument("Unknown option "+a);}if(config.empty()||out.empty())throw std::invalid_argument("rectangular-c-bend-diffuser requires --config and --output");
 auto target=std::filesystem::absolute(out);CheckOutputOutsideSource(target);auto in=ReadConfig(config);auto swept=BuildRectangularCBendDiffuserSurface(in.p);auto topology=AnalyzeStlSurface(swept.mesh);double analytic=ComputeRectangularCBendDiffuserAnalyticVolume(in.p);
 if(!topology.IsClosedGenusZeroShell()||!topology.HasConsistentOutwardOrientation())throw std::runtime_error("C-bend sweep failed closed-shell/orientation validation");
 double error=std::abs(topology.signedVolume-analytic)/analytic;if(!std::isfinite(error)||error>0.01)throw std::runtime_error("C-bend triangulated volume differs from analytic volume by more than 1%");
 WriteArtifacts(target,in,swept,topology,analytic);std::cout<<"PASS: rectangular C-bend diffuser "<<target<<" ("<<swept.mesh.triangles.size()<<" triangles, volume "<<topology.signedVolume<<")\n";return 0;
 }catch(const std::exception&e){std::cerr<<"rectangular C-bend diffuser generation failed: "<<e.what()<<'\n';return 2;}}
int RunRectangularCBendDiffuserOccGeoCommand(int argc,char**argv){
 try{
  std::filesystem::path config,out;double meshSize=0.02,mshVersion=4.1;
  for(int i=2;i<argc;++i){std::string a=argv[i];if(i+1>=argc)throw std::invalid_argument("Missing value for "+a);std::string v=argv[++i];
   if(a=="--config")config=v;else if(a=="--output")out=v;else if(a=="--mesh-size")meshSize=std::stod(v);else if(a=="--msh-version")mshVersion=std::stod(v);else throw std::invalid_argument("Unknown C-bend OCC GEO option "+a);}
  if(config.empty()||out.empty())throw std::invalid_argument("rectangular-c-bend-diffuser-occ-geo requires --config and --output");
  if(!std::isfinite(meshSize)||meshSize<=0)throw std::invalid_argument("mesh-size must be finite and positive");
  if(!std::isfinite(mshVersion)||(std::abs(mshVersion-2.2)>1e-9&&std::abs(mshVersion-4.1)>1e-9))throw std::invalid_argument("msh-version must be 2.2 or 4.1");
  auto target=std::filesystem::absolute(out);CheckOutputOutsideSource(target);auto in=ReadConfig(config);
  std::filesystem::create_directories(target.parent_path());std::ofstream file(target);if(!file)throw std::runtime_error("Cannot write OCC GEO "+target.string());
  file<<BuildOccGeoText(in,meshSize,mshVersion);if(!file)throw std::runtime_error("Failed writing OCC GEO "+target.string());
  std::cout<<"PASS: rectangular C-bend OCC GEO "<<target<<" (MSH "<<mshVersion<<")\n";return 0;
 }catch(const std::exception&e){std::cerr<<"rectangular C-bend OCC GEO generation failed: "<<e.what()<<'\n';return 2;}
}
