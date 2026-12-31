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
std::string num(double x) { std::ostringstream o; o << std::setprecision(12) << x; return o.str(); }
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
  if (flow!="dividing" && flow!="combining") throw std::invalid_argument("flow configuration must be dividing or combining");
  if (!std::isfinite(mesh) || mesh<=0) throw std::invalid_argument("mesh size must be positive and finite");
  std::ifstream input(benchmarkPath);
  if (!input) throw std::runtime_error("cannot open Crawford benchmark: "+benchmarkPath);
  const json b=json::parse(input);
  const auto& g=b.at("geometry");
  const double d=g.at("diameter_mm").get<double>(), r=d/2.0;
  const double angle=g.at("included_angle_degrees").get<double>()*std::acos(-1.0)/360.0;
  const double halfCore=4.0*d, eps=std::max(d*1.0e-7,1.0e-7);
  const std::vector<std::string> ids={"leg_1","leg_2","leg_3"};
  const std::vector<V> directions={{-std::cos(angle),std::sin(angle),0},{-std::cos(angle),-std::sin(angle),0},{1,0,0}};
  const auto& roles=b.at("flow_configurations").at(flow).at("oneflow_roles");
  std::vector<std::string> role(3);
  if (flow=="dividing") role={"outflow","outflow","inflow"};
  else role={"inflow","inflow","outflow"};
  std::ofstream out(outputPath);
  if (!out) throw std::runtime_error("cannot create GEO output: "+outputPath);
  out << "SetFactory(\"OpenCASCADE\");\nGeometry.OCCBooleanPreserveNumbering = 0;\n"
      << "Mesh.MshFileVersion = 4.1;\nMesh.MeshSizeMin = " << num(mesh*.5)
      << ";\nMesh.MeshSizeMax = " << num(mesh)
      << ";\nMesh.MeshSizeFromCurvature = 0;\nMesh.MeshSizeExtendFromBoundary = 1;\n"
      << "Mesh.Algorithm = 6;\nMesh.Algorithm3D = 10;\nMesh.Optimize = 1;\n";
  const auto& lengths=g.at("computational_leg_lengths");
  for (int i=0;i<3;++i) {
    const double ld=lengths.at(role[i]=="inflow"?"upstream":"downstream").get<double>()*d;
    const V a=scale(directions[i],ld);
    out << "Cylinder(" << i+1 << ") = {0,0,0," << num(a.x) << "," << num(a.y) << ",0," << num(r) << "};\n";
  }
  for (int i=0;i<3;++i) {
    const V start=scale(directions[i],-halfCore), axis=scale(directions[i],2*halfCore);
    out << "Cylinder(" << i+4 << ") = {" << num(start.x) << "," << num(start.y) << ",0,"
        << num(axis.x) << "," << num(axis.y) << ",0," << num(r) << "};\n";
  }
  out << "core_12[] = BooleanIntersection{ Volume{4}; Delete; }{ Volume{5}; Delete; };\n"
      << "core[] = BooleanIntersection{ Volume{core_12[]}; Delete; }{ Volume{6}; Delete; };\n"
      << "If (#core[] != 1) Error(\"Crawford Y-junction core must be one volume.\"); EndIf\n"
      << "fluid[] = BooleanUnion{ Volume{1,2,3}; Delete; }{ Volume{core[]}; Delete; };\n"
      << "If (#fluid[] != 1) Error(\"Crawford Y-junction fluid must be one volume.\"); EndIf\n"
      << "surfaces[] = Boundary{ Volume{fluid[]}; };\neps = " << num(eps) << ";\n";
  for (int i=0;i<3;++i) {
    const double ld=lengths.at(role[i]=="inflow"?"upstream":"downstream").get<double>()*d;
    const V end=scale(directions[i],ld);
    out << ids[i] << "[] = Surface In BoundingBox{" << num(end.x-r-eps) << "," << num(end.y-r-eps)
        << "," << num(-r-eps) << "," << num(end.x+r+eps) << "," << num(end.y+r+eps)
        << "," << num(r+eps) << "};\nIf (#" << ids[i] << "[] != 1) Error(\"Crawford port end-cap must be unique.\"); EndIf\n";
  }
  out << "wall[] = surfaces[];\n";
  for (int i=0;i<3;++i)
    out << "wall[] -= " << ids[i] << "[];\nPhysical Surface(\"" << ids[i] << "_" << role[i]
        << "\", " << i+2 << ") = {" << ids[i] << "[]};\n";
  out << "Physical Surface(\"wall\",1) = {wall[]};\nPhysical Volume(\"fluid_domain\",1) = {fluid[]};\n";
  if (!out) throw std::runtime_error("failed writing Crawford GEO output");
  std::cout << "PASS: Crawford Y-junction " << flow << " GEO generated: " << outputPath << std::endl;
  return 0;
 } catch (const std::exception& e) { std::cerr << "Crawford Y-junction CORE failed: " << e.what() << std::endl; return 2; }
}
