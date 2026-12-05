// OneFLOWGeometry pipe-bend producer linked against the shared OneFLOW_Geometry kernel.
// The closed STL is a fluid-domain shell; inlet/outlet caps are not solid walls.
#include "PipeGeometryConstructors.h"
#include "StlSurfaceCut.h"
#include <algorithm>
#include <array>
#include <cstdint>
#include <sstream>
#include <cmath>
#include <cstdlib>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <map>
#include <iterator>
#include <iostream>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

namespace {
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
  static constexpr std::uint32_t k[64] = {
    0x428a2f98,0x71374491,0xb5c0fbcf,0xe9b5dba5,0x3956c25b,0x59f111f1,0x923f82a4,0xab1c5ed5,
    0xd807aa98,0x12835b01,0x243185be,0x550c7dc3,0x72be5d74,0x80deb1fe,0x9bdc06a7,0xc19bf174,
    0xe49b69c1,0xefbe4786,0x0fc19dc6,0x240ca1cc,0x2de92c6f,0x4a7484aa,0x5cb0a9dc,0x76f988da,
    0x983e5152,0xa831c66d,0xb00327c8,0xbf597fc7,0xc6e00bf3,0xd5a79147,0x06ca6351,0x14292967,
    0x27b70a85,0x2e1b2138,0x4d2c6dfc,0x53380d13,0x650a7354,0x766a0abb,0x81c2c92e,0x92722c85,
    0xa2bfe8a1,0xa81a664b,0xc24b8b70,0xc76c51a3,0xd192e819,0xd6990624,0xf40e3585,0x106aa070,
    0x19a4c116,0x1e376c08,0x2748774c,0x34b0bcb5,0x391c0cb3,0x4ed8aa4a,0x5b9cca4f,0x682e6ff3,
    0x748f82ee,0x78a5636f,0x84c87814,0x8cc70208,0x90befffa,0xa4506ceb,0xbef9a3f7,0xc67178f2
  };
  auto rotr=[](std::uint32_t x,int n){return (x>>n)|(x<<(32-n));};
  std::vector<unsigned char> data(input.begin(),input.end());
  const std::uint64_t bits=static_cast<std::uint64_t>(data.size())*8;
  data.push_back(0x80); while(data.size()%64!=56)data.push_back(0);
  for(int i=7;i>=0;--i)data.push_back(static_cast<unsigned char>(bits>>(i*8)));
  std::uint32_t h[8]={0x6a09e667,0xbb67ae85,0x3c6ef372,0xa54ff53a,0x510e527f,0x9b05688c,0x1f83d9ab,0x5be0cd19};
  for(std::size_t offset=0;offset<data.size();offset+=64){
    std::uint32_t w[64]{};
    for(int i=0;i<16;++i){std::size_t p=offset+4*i;w[i]=(std::uint32_t(data[p])<<24)|(std::uint32_t(data[p+1])<<16)|(std::uint32_t(data[p+2])<<8)|data[p+3];}
    for(int i=16;i<64;++i){auto s0=rotr(w[i-15],7)^rotr(w[i-15],18)^(w[i-15]>>3);auto s1=rotr(w[i-2],17)^rotr(w[i-2],19)^(w[i-2]>>10);w[i]=w[i-16]+s0+w[i-7]+s1;}
    auto a=h[0],b=h[1],cc=h[2],d=h[3],e=h[4],ff=h[5],g=h[6],hh=h[7];
    for(int i=0;i<64;++i){auto s1=rotr(e,6)^rotr(e,11)^rotr(e,25);auto ch=(e&ff)^(~e&g);auto t1=hh+s1+ch+k[i]+w[i];auto s0=rotr(a,2)^rotr(a,13)^rotr(a,22);auto maj=(a&b)^(a&cc)^(b&cc);auto t2=s0+maj;hh=g;g=ff;ff=e;e=d+t1;d=cc;cc=b;b=a;a=t1+t2;}
    h[0]+=a;h[1]+=b;h[2]+=cc;h[3]+=d;h[4]+=e;h[5]+=ff;h[6]+=g;h[7]+=hh;
  }
  std::ostringstream out;out<<std::hex<<std::setfill('0');for(auto value:h)out<<std::setw(8)<<value;return out.str();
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
  double meshSize = 0.25;
  double mshVersion = 4.1;
  for (int i = 2; i < argc; ++i) {
    const std::string option = argv[i];
    if (i + 1 >= argc) throw std::invalid_argument("missing value for " + option);
    const std::string value = argv[++i];
    if (option == "--output") output = value;
    else if (option == "--mesh-size") meshSize = std::stod(value);
    else if (option == "--msh-version") mshVersion = std::stod(value);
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
  std::cout << "PASS: wrote inspectable " << geometry << " OCC geometry " << output << '\n';
  return 0;
}

int run_cut(int argc, char** argv) {
  std::filesystem::path input;
  std::filesystem::path outputDirectory;
  ONEFLOW::StlSurfaceCutOptions options;
  std::string units = "m";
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

  if (input.empty() || outputDirectory.empty() ||
      !haveInletPoint || !haveInletNormal ||
      !haveOutletPoint || !haveOutletNormal) {
    throw std::invalid_argument(
        "cut requires --input, --output-directory, inlet/outlet points and normals");
  }
  if (units != "m" && units != "mm" && units != "cm" && units != "in")
    throw std::invalid_argument("--units must be one of m, mm, cm, in");

  input = std::filesystem::absolute(input);
  outputDirectory = std::filesystem::absolute(outputDirectory);
  const auto root = find_repository_root();
  const auto target = std::filesystem::weakly_canonical(outputDirectory);
  const auto relative = target.lexically_relative(root);
  if (!relative.empty() && *relative.begin() != std::filesystem::path(".."))
    throw std::invalid_argument("cut output must be outside the current source working tree");

  const ONEFLOW::StlMesh source = ONEFLOW::StlMeshReader::Read(input.string());
  const auto result = ONEFLOW::CutStlSurfaceBetweenPlanes(source, options);
  if (!result.topology.IsClosedGenusZeroShell() ||
      !result.topology.HasConsistentOutwardOrientation()) {
    throw std::runtime_error(
        "generic cut did not produce one closed, outward-oriented fluid shell");
  }

  std::filesystem::create_directories(outputDirectory);
  const auto wallPath = outputDirectory / "wall.stl";
  const auto inletPath = outputDirectory / "inlet.stl";
  const auto outletPath = outputDirectory / "outlet.stl";
  const auto closedPath = outputDirectory / "closed_surface.stl";
  ONEFLOW::StlMeshWriter::WriteASCII(wallPath.string(), result.wall);
  ONEFLOW::StlMeshWriter::WriteASCII(inletPath.string(), result.inletCap);
  ONEFLOW::StlMeshWriter::WriteASCII(outletPath.string(), result.outletCap);
  ONEFLOW::StlMeshWriter::WriteASCII(closedPath.string(), result.closedSurface);

  const auto hashFile = [&](const std::filesystem::path& file) {
    return sha256(read_bytes(file));
  };
  const std::string closedHash = hashFile(closedPath);
  const std::string wallHash = hashFile(wallPath);
  const std::string inletHash = hashFile(inletPath);
  const std::string outletHash = hashFile(outletPath);
  const auto manifestPath = outputDirectory / "region_manifest.json";
  {
    std::ofstream manifest(manifestPath);
    if (!manifest) throw std::runtime_error("cannot write generic-cut region manifest");
    manifest << "{\n  \"schema\": \"oneflow.stl-surface-regions\",\n"
      << "  \"version\": 1,\n  \"closed_surface_file\": \"closed_surface.stl\",\n"
      << "  \"closed_surface_sha256\": \"" << closedHash << "\",\n"
      << "  \"regions\": {\n"
      << "    \"wall\": { \"file\": \"wall.stl\", \"sha256\": \"" << wallHash
      << "\", \"triangle_count\": " << result.wall.triangles.size() << " },\n"
      << "    \"inflow\": { \"file\": \"inlet.stl\", \"sha256\": \"" << inletHash
      << "\", \"triangle_count\": " << result.inletCap.triangles.size() << " },\n"
      << "    \"outflow\": { \"file\": \"outlet.stl\", \"sha256\": \"" << outletHash
      << "\", \"triangle_count\": " << result.outletCap.triangles.size() << " }\n"
      << "  }\n}\n";
  }

  std::filesystem::path sourcePath(__FILE__);
  std::string sourceHash;
  if (std::filesystem::is_regular_file(sourcePath))
    sourceHash = sha256(read_bytes(sourcePath));
  const auto geometryManifestPath = outputDirectory / "closed_surface.geometry.json";
  {
    std::ofstream geometry(geometryManifestPath);
    if (!geometry) throw std::runtime_error("cannot write generic-cut geometry manifest");
    geometry << std::setprecision(17)
      << "{\n  \"schema\": \"oneflow.stl-geometry-manifest\",\n"
      << "  \"version\": 1,\n"
      << "  \"asset_id\": \"geometry.generic_stl_cut\",\n"
      << "  \"geometry\": \"generic_stl_cut\",\n"
      << "  \"geometry_source\": \"generic_circular_cut\",\n"
      << "  \"units\": \"" << units << "\",\n"
      << "  \"generator\": { \"name\": \"oneflow_generic_stl_surface_cut\","
      << " \"version\": \"1.0\", \"source\": \"OneFLOWGeometry.cpp\","
      << " \"source_sha256\": \"" << sourceHash << "\" },\n"
      << "  \"source_surface\": { \"file\": \"" << json_escape(input.filename().string())
      << "\", \"sha256\": \"" << hashFile(input) << "\" },\n"
      << "  \"cutting_planes\": {\n"
      << "    \"inlet\": { \"point\": [" << options.inlet.point[0] << ", "
      << options.inlet.point[1] << ", " << options.inlet.point[2] << "], \"normal\": ["
      << options.inlet.normal[0] << ", " << options.inlet.normal[1] << ", "
      << options.inlet.normal[2] << "], \"keep\": \""
      << (options.inlet.keepPositive ? "positive" : "negative") << "\" },\n"
      << "    \"outlet\": { \"point\": [" << options.outlet.point[0] << ", "
      << options.outlet.point[1] << ", " << options.outlet.point[2] << "], \"normal\": ["
      << options.outlet.normal[0] << ", " << options.outlet.normal[1] << ", "
      << options.outlet.normal[2] << "], \"keep\": \""
      << (options.outlet.keepPositive ? "positive" : "negative") << "\" }\n"
      << "  },\n"
      << "  \"surface\": { \"triangle_count\": " << result.closedSurface.triangles.size()
      << ", \"signed_volume\": " << result.topology.signedVolume
      << ", \"boundary_edge_count\": " << result.topology.boundaryEdgeCount
      << ", \"non_manifold_edge_count\": " << result.topology.nonManifoldEdgeCount << " },\n"
      << "  \"region_manifest\": \"region_manifest.json\",\n"
      << "  \"region_triangle_counts\": { \"wall\": " << result.wall.triangles.size()
      << ", \"inflow\": " << result.inletCap.triangles.size()
      << ", \"outflow\": " << result.outletCap.triangles.size() << " },\n"
      << "  \"stl_file\": \"closed_surface.stl\", \"stl_sha256\": \"" << closedHash << "\"\n"
      << "}\n";
  }

  const auto reportPath = outputDirectory / "cut_report.json";
  {
    std::ofstream report(reportPath);
    if (!report) throw std::runtime_error("cannot write generic-cut report");
    report << std::setprecision(17)
      << "{\n  \"operation\": \"generic_stl_surface_cut\",\n"
      << "  \"input_stl\": \"" << json_escape(input.string()) << "\",\n"
      << "  \"analytic_geometry_metadata_read\": false,\n"
      << "  \"source_region_manifest_read\": false,\n"
      << "  \"generate_caps\": true,\n"
      << "  \"closed_surface_is_closed\": true,\n"
      << "  \"open_boundary_edge_count\": " << result.topology.boundaryEdgeCount << ",\n"
      << "  \"cutting_planes\": {\n"
      << "    \"inlet\": { \"point\": [" << options.inlet.point[0] << ", "
      << options.inlet.point[1] << ", " << options.inlet.point[2] << "], \"normal\": ["
      << options.inlet.normal[0] << ", " << options.inlet.normal[1] << ", "
      << options.inlet.normal[2] << "], \"keep\": \""
      << (options.inlet.keepPositive ? "positive" : "negative") << "\" },\n"
      << "    \"outlet\": { \"point\": [" << options.outlet.point[0] << ", "
      << options.outlet.point[1] << ", " << options.outlet.point[2] << "], \"normal\": ["
      << options.outlet.normal[0] << ", " << options.outlet.normal[1] << ", "
      << options.outlet.normal[2] << "], \"keep\": \""
      << (options.outlet.keepPositive ? "positive" : "negative") << "\" }\n"
      << "  },\n  \"tolerance\": " << options.tolerance << ",\n"
      << "  \"counts\": { \"source_triangle_count\": " << source.triangles.size()
      << ", \"side_triangle_count\": " << result.wall.triangles.size()
      << ", \"inlet_loop_vertex_count\": " << result.inletLoop.size()
      << ", \"outlet_loop_vertex_count\": " << result.outletLoop.size()
      << ", \"inlet_cap_triangle_count\": " << result.inletCap.triangles.size()
      << ", \"outlet_cap_triangle_count\": " << result.outletCap.triangles.size() << " },\n"
      << "  \"caps\": { \"inlet\": { \"generated\": true, \"region\": \"inflow\" },"
      << " \"outlet\": { \"generated\": true, \"region\": \"outflow\" } },\n"
      << "  \"artifacts\": { \"wall\": \"wall.stl\", \"inlet\": \"inlet.stl\","
      << " \"outlet\": \"outlet.stl\", \"closed_surface\": \"closed_surface.stl\","
      << " \"region_manifest\": \"region_manifest.json\" },\n"
      << "  \"next_step\": \"Use closed_surface.stl and region_manifest.json with the shared region-aware Gmsh volume mesher.\"\n"
      << "}\n";
  }

  std::cout << "PASS: generic circular cut wrote " << closedPath << " ("
            << result.closedSurface.triangles.size() << " triangles)\n";
  return 0;
}
int main(int argc,char** argv){
 try{
  int firstOption=1;
  if(argc>1 && std::string(argv[1])=="cut") return run_cut(argc,argv);
  if(argc>1 && std::string(argv[1])=="pipe-bend-occ-geo") return run_occ_geo(argc,argv,"pipe-bend");
   if(argc>1 && std::string(argv[1])=="s-bend-occ-geo") return run_occ_geo(argc,argv,"s-bend");
   if(argc>1 && std::string(argv[1])=="occ-geo") return run_occ_geo(argc,argv,"pipe-bend");
  if(argc>1 && std::string(argv[1])=="list"){std::cout<<"pipe-bend\ns-bend\ncircular-pipe\n";return 0;}
  if(argc>1 && std::string(argv[1])=="--help"){std::cout<<"OneFLOWGeometry <geometry> [options] | cut [cut options] | occ-geo --geometry <name> [options]\nGeometries: pipe-bend, s-bend, circular-pipe\nOperations: cut, occ-geo (inspectable OpenCASCADE GEO; pipe-bend and s-bend aliases retained)\n";return 0;}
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
  const char* home=std::getenv("USERPROFILE");if(!home)home=std::getenv("HOME");
  const std::string defaultName = c.geometry=="pipe-bend" ? "pipe_bend_90_degree" :
      c.geometry=="s-bend" ? "pipe_bend_s_bend_constant_diameter" : "circular_pipe";
  std::filesystem::path output;
  if(home)output=std::filesystem::path(home)/".oneflow/mesh-generation/generated_stl"/defaultName/(defaultName+".stl");
  else output=defaultName+".stl";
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
