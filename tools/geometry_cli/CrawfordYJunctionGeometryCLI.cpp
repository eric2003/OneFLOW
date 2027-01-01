#include "CrawfordYJunctionGeometryCLI.h"
#include <nlohmann/json.hpp>
#include <algorithm>
#include <cmath>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

namespace {
using json = nlohmann::json;
struct V { double x, y, z; };
V scale(V a, double s) { return {a.x*s,a.y*s,a.z*s}; }
std::string num(double x) {
  if (std::abs(x) < 1.0e-12) return "0";
  std::ostringstream o; o << std::setprecision(12) << x; return o.str();
}
std::string value(int argc, char** argv, const std::string& key, const std::string& fallback = {}) {
  for (int i=2;i<argc;++i) if (argv[i]==key) {
    if (i+1>=argc) throw std::invalid_argument("missing value for "+key);
    return argv[i+1];
  }
  if (!fallback.empty()) return fallback;
  throw std::invalid_argument("missing required option "+key);
}
}

int RunCrawfordYJunctionGeometryCommand(int argc, char** argv) {
 try {
  const auto benchmarkPath = value(argc,argv,"--benchmark");
  const auto outputPath = value(argc,argv,"--output");
  const auto flow = value(argc,argv,"--flow-configuration","dividing");
  const double mesh = std::stod(value(argc,argv,"--mesh-size-mm","5.08"));
  if (flow!="dividing" && flow!="combining")
    throw std::invalid_argument("flow configuration must be dividing or combining");
  if (!std::isfinite(mesh) || mesh<=0)
    throw std::invalid_argument("mesh size must be positive and finite");

  std::ifstream input(benchmarkPath);
  if (!input) throw std::runtime_error("cannot open Crawford benchmark: "+benchmarkPath);
  const json b=json::parse(input);
  if (b.value("schema",std::string{})!="oneflow.pipe-y-junction-benchmark")
    throw std::invalid_argument("unsupported Y-junction benchmark schema");
  const auto& g=b.at("geometry");
  const double d=g.at("diameter_mm").get<double>();
  const double includedAngle=g.at("included_angle_degrees").get<double>();
  if (!std::isfinite(d) || d<=0 || !std::isfinite(includedAngle) ||
      includedAngle<=0 || includedAngle>=180)
    throw std::invalid_argument("invalid Crawford diameter or included angle");
  if (!g.at("leg_diameters_equal").get<bool>() ||
      !g.at("symmetric_about_bisector").get<bool>() ||
      g.at("junction_corner_radius_mm").get<double>()!=0.0)
    throw std::invalid_argument("Crawford OCC core requires equal diameters, symmetry and sharp junction edges");
  const std::vector<std::string> ids={"leg_1","leg_2","leg_3"};
  if (g.at("port_identities").get<std::vector<std::string>>()!=ids)
    throw std::invalid_argument("benchmark port identities must be leg_1, leg_2, leg_3");
  const auto& orientation=g.at("centerline_orientation");
  if (orientation.at("reference_leg")!="leg_3" ||
      orientation.at("reference_direction")!="+X" ||
      orientation.at("geometry_plane")!="XY" ||
      orientation.at("symmetry_plane")!="XZ")
    throw std::invalid_argument("unsupported Crawford centerline orientation");

  const double radians=includedAngle*std::acos(-1.0)/360.0;
  const double radius=d/2.0, halfCore=4.0*d, eps=std::max(d*1.0e-7,1.0e-7);
  const std::vector<V> directions={{-std::cos(radians),std::sin(radians),0},
                                   {-std::cos(radians),-std::sin(radians),0},
                                   {1,0,0}};

  const auto& flowRoles=b.at("flow_configurations").at(flow).at("oneflow_roles");
  const auto& lengthData=g.at("computational_leg_lengths");
  if (lengthData.at("status")!="source_documented_cfd_domain_lengths")
    throw std::invalid_argument("benchmark CFD leg lengths are not source documented");
  const auto& lengthMapping=lengthData.at("configuration_mapping").at(flow);
  const double upstreamD=lengthData.at("upstream_legs").get<double>();
  const double downstreamD=lengthData.at("downstream_legs").get<double>();
  if (!std::isfinite(upstreamD) || !std::isfinite(downstreamD) ||
      upstreamD<=0 || downstreamD<=0)
    throw std::invalid_argument("invalid upstream/downstream CFD leg lengths");

  std::vector<std::string> boundaryRole(3), lengthRole(3);
  for (int i=0;i<3;++i) {
    const auto& id=ids[i];
    bool inflow=false;
    if (flow=="dividing") {
      inflow=flowRoles.at("inlet").get<std::string>()==id;
      const bool outlet=flowRoles.at("outlet_1").get<std::string>()==id ||
                        flowRoles.at("outlet_2").get<std::string>()==id;
      if (inflow==outlet) throw std::invalid_argument("dividing flow roles must map every port exactly once");
    } else {
      const auto inlets=flowRoles.at("inlet").get<std::vector<std::string>>();
      inflow=std::find(inlets.begin(),inlets.end(),id)!=inlets.end();
      const bool outlet=flowRoles.at("outlet").get<std::string>()==id;
      if (inflow==outlet) throw std::invalid_argument("combining flow roles must map every port exactly once");
    }
    boundaryRole[i]=inflow?"inflow":"outflow";
    lengthRole[i]=lengthMapping.at(id).get<std::string>();
    if (lengthRole[i]!="upstream" && lengthRole[i]!="downstream")
      throw std::invalid_argument("each CFD leg must map to upstream or downstream");
    if ((inflow && lengthRole[i]!="upstream") || (!inflow && lengthRole[i]!="downstream"))
      throw std::invalid_argument("benchmark CFD leg lengths disagree with its inlet/outlet roles");
  }
  if (std::count(boundaryRole.begin(),boundaryRole.end(),"inflow")!=(flow=="dividing"?1:2))
    throw std::invalid_argument("incorrect number of inlet ports in benchmark flow mapping");

  std::ofstream out(outputPath);
  if (!out) throw std::runtime_error("cannot create GEO output: "+outputPath);
  out << "SetFactory(\\"OpenCASCADE\\");\\nGeometry.OCCBooleanPreserveNumbering = 0;\\n"
      << "Mesh.MshFileVersion = 4.1;\\nMesh.MeshSizeMin = " << num(mesh*.5)
      << ";\\nMesh.MeshSizeMax = " << num(mesh)
      << ";\\nMesh.MeshSizeFromCurvature = 0;\\nMesh.MeshSizeExtendFromBoundary = 1;\\n"
      << "Mesh.Algorithm = 6;\\nMesh.Algorithm3D = 10;\\nMesh.Optimize = 1;\\n";
  for (int i=0;i<3;++i) {
    const double ld=(lengthRole[i]=="upstream"?upstreamD:downstreamD)*d;
    const V a=scale(directions[i],ld);
    out << "Cylinder(" << i+1 << ") = {0,0,0," << num(a.x) << "," << num(a.y)
        << ",0," << num(radius) << "};\\n";
  }
  for (int i=0;i<3;++i) {
    const V start=scale(directions[i],-halfCore), axis=scale(directions[i],2*halfCore);
    out << "Cylinder(" << i+4 << ") = {" << num(start.x) << "," << num(start.y) << ",0,"
        << num(axis.x) << "," << num(axis.y) << ",0," << num(radius) << "};\\n";
  }
  out << "core_12[] = BooleanIntersection{ Volume{4}; Delete; }{ Volume{5}; Delete; };\\n"
      << "core[] = BooleanIntersection{ Volume{core_12[]}; Delete; }{ Volume{6}; Delete; };\\n"
      << "If (#core[] != 1) Error(\\"Crawford Y-junction core must be one volume.\\"); EndIf\\n"
      << "fluid[] = BooleanUnion{ Volume{1,2,3}; Delete; }{ Volume{core[]}; Delete; };\\n"
      << "If (#fluid[] != 1) Error(\\"Crawford Y-junction fluid must be one volume.\\"); EndIf\\n"
      << "surfaces[] = Boundary{ Volume{fluid[]}; };\\neps = " << num(eps) << ";\\n";
  for (int i=0;i<3;++i) {
    const double ld=(lengthRole[i]=="upstream"?upstreamD:downstreamD)*d;
    const V end=scale(directions[i],ld);
    out << ids[i] << "[] = Surface In BoundingBox{" << num(end.x-radius-eps) << ","
        << num(end.y-radius-eps) << "," << num(-radius-eps) << ","
        << num(end.x+radius+eps) << "," << num(end.y+radius+eps) << ","
        << num(radius+eps) << "};\\nIf (#" << ids[i]
        << "[] != 1) Error(\\"Crawford port end-cap must be unique.\\"); EndIf\\n";
  }
  out << "wall[] = surfaces[];\\n";
  for (int i=0;i<3;++i)
    out << "wall[] -= " << ids[i] << "[];\\nPhysical Surface(\\""
        << ids[i] << "_" << boundaryRole[i] << "\\", " << i+2 << ") = {"
        << ids[i] << "[]};\\n";
  out << "Physical Surface(\\"wall\\",1) = {wall[]};\\n"
      << "Physical Volume(\\"fluid_domain\\",1) = {fluid[]};\\n";
  if (!out) throw std::runtime_error("failed writing Crawford GEO output");
  std::cout << "PASS: Crawford Y-junction " << flow << " GEO generated: " << outputPath << std::endl;
  return 0;
 } catch (const std::exception& e) {
  std::cerr << "Crawford Y-junction CORE failed: " << e.what() << std::endl;
  return 2;
 }
}
