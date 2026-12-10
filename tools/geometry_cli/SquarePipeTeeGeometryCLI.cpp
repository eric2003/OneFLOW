#include "SquarePipeTeeGeometryCLI.h"

#include "GeometryHash.h"
#include "StlMeshIO.h"
#include "StlSurfaceTopology.h"

#include <nlohmann/json.hpp>

#include <algorithm>
#include <array>
#include <cmath>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <iterator>
#include <map>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

namespace {
using Json = nlohmann::json;
using V = std::array<double, 3>;

struct NamedTriangle {
    ONEFLOW::StlTriangle triangle;
    std::string patch;
};

V Sub(const V& a, const V& b) {
    return {a[0]-b[0], a[1]-b[1], a[2]-b[2]};
}
V Cross(const V& a, const V& b) {
    return {a[1]*b[2]-a[2]*b[1], a[2]*b[0]-a[0]*b[2], a[0]*b[1]-a[1]*b[0]};
}
double Dot(const V& a, const V& b) {
    return a[0]*b[0]+a[1]*b[1]+a[2]*b[2];
}
double Norm(const V& a) { return std::sqrt(Dot(a,a)); }
V Unit(const V& a) {
    const double n=Norm(a);
    if (!(n>0.0) || !std::isfinite(n)) throw std::runtime_error("invalid surface normal");
    return {a[0]/n,a[1]/n,a[2]/n};
}
V Normal(const ONEFLOW::StlTriangle& t) {
    return Unit(Cross(Sub(t.vertices[1],t.vertices[0]),Sub(t.vertices[2],t.vertices[0])));
}

std::vector<std::pair<std::string,std::string>> PortMap(const std::string& mode) {
    if (mode=="main_left_branch_inlets") return {
        {"main_left","main_left_inflow"},{"branch","branch_inflow"},{"main_right","main_right_outflow"}};
    if (mode=="main_inlets") return {
        {"main_left","main_left_inflow"},{"main_right","main_right_inflow"},{"branch","branch_outflow"}};
    if (mode=="branch_inlet") return {
        {"main_left","main_left_outflow"},{"main_right","main_right_outflow"},{"branch","branch_inflow"}};
    throw std::invalid_argument("unsupported square T-junction operating mode: "+mode);
}

void AddQuad(std::vector<NamedTriangle>& output, const std::string& patch,
             std::array<V,4> p, const V& outward) {
    if (Dot(Cross(Sub(p[1],p[0]),Sub(p[2],p[0])),outward)<0.0)
        std::swap(p[1],p[3]);
    for (const auto& ids : {std::array<int,3>{0,1,2},std::array<int,3>{0,2,3}}) {
        ONEFLOW::StlTriangle t;
        t.vertices={p[ids[0]],p[ids[1]],p[ids[2]]};
        t.normal=Normal(t);
        output.push_back({t,patch});
    }
}

std::vector<NamedTriangle> BuildManualSurface() {
    std::vector<NamedTriangle> faces;
    const double lo=-0.5, hi=0.5;
    // Three terminal caps.
    AddQuad(faces,"main_left", {{{-2,lo,lo},{-2,hi,lo},{-2,hi,hi},{-2,lo,hi}}}, {-1,0,0});
    AddQuad(faces,"main_right",{{{ 2,lo,lo},{ 2,hi,lo},{ 2,hi,hi},{ 2,lo,hi}}}, { 1,0,0});
    AddQuad(faces,"branch",    {{{lo,lo,2.5},{hi,lo,2.5},{hi,hi,2.5},{lo,hi,2.5}}}, {0,0,1});

    // Main-duct bottom and the exposed portions of its two side walls.
    AddQuad(faces,"wall",{{{-2,lo,lo},{-0.5,lo,lo},{-0.5,hi,lo},{-2,hi,lo}}},{0,0,-1});
    AddQuad(faces,"wall",{{{-0.5,lo,lo},{0.5,lo,lo},{0.5,hi,lo},{-0.5,hi,lo}}},{0,0,-1});
    AddQuad(faces,"wall",{{{0.5,lo,lo},{2,lo,lo},{2,hi,lo},{0.5,hi,lo}}},{0,0,-1});
    for (const double y : {lo,hi}) {
        const V n = y==lo ? V{0,-1,0} : V{0,1,0};
        AddQuad(faces,"wall",{{{-2,y,lo},{-0.5,y,lo},{-0.5,y,hi},{-2,y,hi}}},n);
        AddQuad(faces,"wall",{{{-0.5,y,lo},{0.5,y,lo},{0.5,y,hi},{-0.5,y,hi}}},n);
        AddQuad(faces,"wall",{{{0.5,y,lo},{2,y,lo},{2,y,hi},{0.5,y,hi}}},n);
        AddQuad(faces,"wall",{{{lo,y,hi},{hi,y,hi},{hi,y,2.5},{lo,y,2.5}}},n);
    }
    // Main-duct top remains exposed on both sides of the branch opening.
    AddQuad(faces,"wall",{{{-2,lo,hi},{-0.5,lo,hi},{-0.5,hi,hi},{-2,hi,hi}}},{0,0,1});
    AddQuad(faces,"wall",{{{0.5,lo,hi},{2,lo,hi},{2,hi,hi},{0.5,hi,hi}}},{0,0,1});
    // The two vertical sides of the branch.
    AddQuad(faces,"wall",{{{-0.5,lo,hi},{-0.5,hi,hi},{-0.5,hi,2.5},{-0.5,lo,2.5}}},{-1,0,0});
    AddQuad(faces,"wall",{{{0.5,lo,hi},{0.5,hi,hi},{0.5,hi,2.5},{0.5,lo,2.5}}},{1,0,0});
    return faces;
}

std::string TrimLine(std::string line) {
    const auto first=line.find_first_not_of(" \\t\\r\\n");
    if(first==std::string::npos) return {};
    const auto last=line.find_last_not_of(" \\t\\r\\n");
    return line.substr(first,last-first+1);
}

std::string ReadBytes(const std::filesystem::path& path) {
    std::ifstream in(path,std::ios::binary);
    if(!in) throw std::runtime_error("cannot read generated STL: "+path.string());
    return std::string(std::istreambuf_iterator<char>(in),{});
}
std::string HashFile(const std::filesystem::path& path) {
    return ONEFLOW::ComputeSha256(ReadBytes(path));
}
void WriteMesh(const std::filesystem::path& path, const std::vector<ONEFLOW::StlTriangle>& triangles,
               const std::string& header) {
    ONEFLOW::StlMesh mesh; mesh.header=header; mesh.triangles=triangles;
    ONEFLOW::StlMeshWriter::WriteBinary(path.string(),mesh);
}

void WriteRegionArtifacts(const std::filesystem::path& output,
                          const std::vector<NamedTriangle>& source,
                          const std::string& mode,
                          const std::string& sourceKind) {
    std::map<std::string,std::vector<ONEFLOW::StlTriangle>> regions{
        {"wall",{}},{"inflow",{}},{"outflow",{}}};
    std::map<std::string,std::vector<ONEFLOW::StlTriangle>> ports;
    std::map<std::string,std::string> portParents;
    for (const auto& [port,name] : PortMap(mode)) {
        ports[name]={}; portParents[name]=name.ends_with("_inflow")?"inflow":"outflow";
    }
    std::map<std::string,std::string> rawToName;
    for (const auto& [port,name] : PortMap(mode)) rawToName[port]=name;
    std::vector<ONEFLOW::StlTriangle> closed;
    closed.reserve(source.size());
    for (const auto& item : source) {
        closed.push_back(item.triangle);
        if (item.patch=="wall") regions["wall"].push_back(item.triangle);
        else {
            const auto found=rawToName.find(item.patch);
            if(found==rawToName.end()) throw std::runtime_error("unexpected source surface patch: "+item.patch);
            const std::string& name=found->second;
            const std::string& parent=portParents.at(name);
            ports[name].push_back(item.triangle);
            regions[parent].push_back(item.triangle);
        }
    }
    if(regions["wall"].empty()||regions["inflow"].empty()||regions["outflow"].empty())
        throw std::runtime_error("square T-junction surface must contain wall, inflow and outflow");
    for(const auto& [name,triangles]:ports)
        if(triangles.empty()) throw std::runtime_error("square T-junction port is empty: "+name);

    WriteMesh(output,closed,"oneflow_square_duct_pipe_tee");
    Json manifest={
        {"schema","oneflow.stl-surface-regions"},{"version",1},
        {"closed_surface_sha256",HashFile(output)},
        {"regions",Json::object()},{"subregions",Json::object()}
    };
    for(const std::string parent:{"wall","inflow","outflow"}) {
        const auto path=output.parent_path()/(output.stem().string()+"."+parent+".stl");
        WriteMesh(path,regions[parent],"square_tee_"+parent);
        manifest["regions"][parent]={
            {"file",path.filename().string()},{"sha256",HashFile(path)},
            {"triangle_count",regions[parent].size()}
        };
    }
    for(const auto& [name,triangles]:ports) {
        const auto path=output.parent_path()/(output.stem().string()+"."+name+".stl");
        WriteMesh(path,triangles,"square_tee_"+name);
        manifest["subregions"][name]={
            {"file",path.filename().string()},{"sha256",HashFile(path)},
            {"triangle_count",triangles.size()},{"parent_region",portParents.at(name)}
        };
    }
    const auto manifestPath=output.parent_path()/"region_manifest.json";
    std::ofstream mf(manifestPath);
    if(!mf) throw std::runtime_error("cannot write square T-junction region manifest");
    mf<<manifest.dump(2)<<'\n';

    const auto geometryPath=output.parent_path()/(output.stem().string()+".geometry.json");
    Json geometry={
        {"schema","oneflow.generated-geometry"},{"version",1},
        {"geometry","square_duct_pipe_tee"},{"geometry_source",sourceKind},
        {"operating_mode",mode},{"units","m"},
        {"parameters",{{"main_length",4.0},{"branch_length",2.0},{"cross_section",{1.0,1.0}},
                       {"main_axis","+X"},{"branch_axis","+Z"}}},
        {"region_manifest",manifestPath.filename().string()},
        {"stl_file",output.filename().string()},{"stl_sha256",HashFile(output)},
        {"surface",{{"triangle_count",closed.size()},
                    {"region_triangle_counts",{{"wall",regions["wall"].size()},
                                                {"inflow",regions["inflow"].size()},
                                                {"outflow",regions["outflow"].size()}}}}}
    };
    std::ofstream gf(geometryPath);
    if(!gf) throw std::runtime_error("cannot write square T-junction geometry manifest");
    gf<<geometry.dump(2)<<'\n';
}

void ValidateMode(const std::string& mode) { (void)PortMap(mode); }

int RunOccGeo(int argc,char** argv) {
    std::filesystem::path output;
    double meshSize=0.75;
    std::string mode="main_left_branch_inlets";
    bool preservePorts=false;
    for(int i=2;i<argc;++i) {
        const std::string option=argv[i];
        if(i+1>=argc) throw std::invalid_argument("missing value for "+option);
        const std::string value=argv[++i];
        if(option=="--output") output=value;
        else if(option=="--mesh-size") meshSize=std::stod(value);
        else if(option=="--operating-mode") mode=value;
        else if(option=="--preserve-ports") preservePorts=(value=="true"||value=="1");
        else throw std::invalid_argument("unknown square tee OCC GEO option: "+option);
    }
    ValidateMode(mode);
    if(output.empty()||!std::isfinite(meshSize)||meshSize<=0.0)
        throw std::invalid_argument("square-tee-occ-geo requires --output and a positive --mesh-size");
    std::filesystem::create_directories(output.parent_path());
    std::ofstream geo(output);
    if(!geo) throw std::runtime_error("cannot write square T-junction OCC GEO");
    geo<<std::setprecision(17)
       <<"SetFactory(\"OpenCASCADE\");\n"
       <<"Geometry.OCCBooleanPreserveNumbering = 0;\n"
       <<"Mesh.MshFileVersion = 4.1;\n"
       <<"Mesh.MeshSizeMin = "<<meshSize<<";\n"
       <<"Mesh.MeshSizeMax = "<<meshSize<<";\n"
       <<"Mesh.MeshSizeFromCurvature = 16;\n"
       <<"Mesh.MeshSizeExtendFromBoundary = 1;\n"
       <<"Box(1) = {-2.0,-0.5,-0.5,4.0,1.0,1.0};\n"
       <<"Box(2) = {-0.5,-0.5,-0.5,1.0,1.0,3.0};\n"
       <<"fluid[] = BooleanUnion{ Volume{1}; Delete; }{ Volume{2}; Delete; };\n"
       <<"surfaces[] = Boundary{ Volume{fluid[]}; };\n"
       <<"eps = 1e-7;\n"
       <<"left[] = Surface In BoundingBox{-2-eps,-0.5-eps,-0.5-eps,-2+eps,0.5+eps,0.5+eps};\n"
       <<"right[] = Surface In BoundingBox{2-eps,-0.5-eps,-0.5-eps,2+eps,0.5+eps,0.5+eps};\n"
       <<"branch[] = Surface In BoundingBox{-0.5-eps,-0.5-eps,2.5-eps,0.5+eps,0.5+eps,2.5+eps};\n"
       <<"wall[] = surfaces[]; wall[] -= left[]; wall[] -= right[]; wall[] -= branch[];\n"
       <<"Physical Surface(\"wall\",1) = {wall[]};\n";
    const auto ports=PortMap(mode);
    if(preservePorts) {
        geo<<"Physical Surface(\"main_left\",2) = {left[]};\n"
           <<"Physical Surface(\"main_right\",3) = {right[]};\n"
           <<"Physical Surface(\"branch\",4) = {branch[]};\n";
    } else {
        std::map<std::string,std::string> names;
        for(const auto& [port,name]:ports) names[port]=name;
        geo<<"Physical Surface(\""<<names.at("main_left")<<"\",2) = {left[]};\n"
           <<"Physical Surface(\""<<names.at("main_right")<<"\",3) = {right[]};\n"
           <<"Physical Surface(\""<<names.at("branch")<<"\",4) = {branch[]};\n";
    }
    geo<<"Physical Volume(\"fluid_domain\",1) = {fluid[]};\n";
    if(!geo) throw std::runtime_error("failed writing square T-junction OCC GEO");
    std::cout<<"PASS: wrote native C++ square T-junction OCC GEO "<<output<<'\n';
    return 0;
}

int RunManualStl(int argc,char** argv) {
    std::filesystem::path output;
    std::string mode="main_left_branch_inlets";
    for(int i=2;i<argc;++i) {
        const std::string option=argv[i];
        if(i+1>=argc) throw std::invalid_argument("missing value for "+option);
        const std::string value=argv[++i];
        if(option=="--output") output=value;
        else if(option=="--operating-mode") mode=value;
        else throw std::invalid_argument("unknown square tee STL option: "+option);
    }
    ValidateMode(mode);
    if(output.empty()) throw std::invalid_argument("square-tee-stl requires --output");
    auto named=BuildManualSurface();
    ONEFLOW::StlMesh closed; closed.header="oneflow_square_duct_pipe_tee";
    for(const auto& item:named) closed.triangles.push_back(item.triangle);
    const auto topology=ONEFLOW::AnalyzeStlSurface(closed,1.0e-9);
    if(!topology.IsClosedGenusZeroShell()||!topology.HasConsistentOutwardOrientation())
        throw std::runtime_error(
            "native C++ manual square T-junction failed closed-shell validation: "
            "boundary_edges="+std::to_string(topology.boundaryEdgeCount)+
            ", non_manifold_edges="+std::to_string(topology.nonManifoldEdgeCount)+
            ", components="+std::to_string(topology.connectedComponentCount)+
            ", duplicate_triangles="+std::to_string(topology.duplicateTriangleCount)+
            ", euler="+std::to_string(topology.eulerCharacteristic)+
            ", signed_volume="+std::to_string(topology.signedVolume));
    std::filesystem::create_directories(output.parent_path());
    WriteRegionArtifacts(output,named,mode,"manual_stl_cpp");
    std::cout<<"PASS: native C++ Manual STL square T-junction "<<output
             <<" ("<<closed.triangles.size()<<" triangles)\n";
    return 0;
}

int RunOccExport(int argc,char** argv) {
    std::filesystem::path input,output;
    std::string mode="main_left_branch_inlets";
    for(int i=2;i<argc;++i) {
        const std::string option=argv[i];
        if(i+1>=argc) throw std::invalid_argument("missing value for "+option);
        const std::string value=argv[++i];
        if(option=="--input") input=value;
        else if(option=="--output") output=value;
        else if(option=="--operating-mode") mode=value;
        else throw std::invalid_argument("unknown square tee OCC export option: "+option);
    }
    ValidateMode(mode);
    if(input.empty()||output.empty()) throw std::invalid_argument("square-tee-export requires --input and --output");
    std::ifstream in(input);
    if(!in) throw std::runtime_error("cannot open Gmsh MSH2 surface mesh: "+input.string());

    // Normalize section markers because ASCII MSH2 files can use CRLF.
    // Comparing raw getline() strings against "$Nodes"/"$Elements" leaves
    // the trailing carriage return on Windows-produced files.
    std::map<long long,V> nodes;
    std::vector<NamedTriangle> named;
    std::string line;
    std::size_t nodeCount=0, elementCount=0, triangleCount=0, skippedElementCount=0;
    bool sawMeshFormat=false, sawNodes=false, sawElements=false;
    while(std::getline(in,line)) {
        const std::string marker=TrimLine(line);
        if(marker=="$MeshFormat") {
            sawMeshFormat=true;
        } else if(marker=="$Nodes") {
            sawNodes=true;
            if(!std::getline(in,line)) throw std::runtime_error("truncated MSH2 $Nodes count");
            const long long count=std::stoll(TrimLine(line));
            if(count<0) throw std::runtime_error("negative MSH2 node count");
            nodeCount=static_cast<std::size_t>(count);
            for(long long k=0;k<count;++k) {
                if(!std::getline(in,line)) throw std::runtime_error("truncated MSH2 node records");
                std::istringstream row(TrimLine(line));
                long long tag=0; V p{};
                if(!(row>>tag>>p[0]>>p[1]>>p[2]) || tag<=0 ||
                   !std::all_of(p.begin(),p.end(),[](double value){return std::isfinite(value);}))
                    throw std::runtime_error("invalid MSH2 node record at index "+std::to_string(k));
                if(!nodes.emplace(tag,p).second)
                    throw std::runtime_error("duplicate MSH2 node tag "+std::to_string(tag));
            }
        } else if(marker=="$Elements") {
            sawElements=true;
            if(!std::getline(in,line)) throw std::runtime_error("truncated MSH2 $Elements count");
            const long long count=std::stoll(TrimLine(line));
            if(count<0) throw std::runtime_error("negative MSH2 element count");
            elementCount=static_cast<std::size_t>(count);
            for(long long k=0;k<count;++k) {
                if(!std::getline(in,line)) throw std::runtime_error("truncated MSH2 element records");
                std::istringstream row(TrimLine(line));
                long long element=0; int type=0,tagCount=0;
                if(!(row>>element>>type>>tagCount) || element<=0 || tagCount<0)
                    throw std::runtime_error("invalid MSH2 element record at index "+std::to_string(k));
                std::vector<long long> tags(static_cast<std::size_t>(tagCount));
                for(auto& tag:tags) if(!(row>>tag))
                    throw std::runtime_error("truncated MSH2 element tags for element "+std::to_string(element));
                if(type!=2) { ++skippedElementCount; continue; }
                ++triangleCount;
                long long ids[3]{};
                if(!(row>>ids[0]>>ids[1]>>ids[2]))
                    throw std::runtime_error("truncated MSH2 TRI_3 connectivity for element "+std::to_string(element));
                ONEFLOW::StlTriangle t;
                for(int q=0;q<3;++q) {
                    const auto node=nodes.find(ids[q]);
                    if(node==nodes.end())
                        throw std::runtime_error("MSH2 triangle "+std::to_string(element)+
                                                 " references missing node "+std::to_string(ids[q]));
                    t.vertices[q]=node->second;
                }
                const auto allOn=[&](int axis,double value) {
                    return std::all_of(t.vertices.begin(),t.vertices.end(),
                        [&](const V& p){ return std::abs(p[axis]-value)<=1.0e-7; });
                };
                std::string patch;
                if(allOn(0,-2.0)) patch="main_left";
                else if(allOn(0,2.0)) patch="main_right";
                else if(allOn(2,2.5)) patch="branch";
                else patch="wall";

                const V cross=Cross(Sub(t.vertices[1],t.vertices[0]),
                                    Sub(t.vertices[2],t.vertices[0]));
                const double twiceArea=Norm(cross);
                if(!std::isfinite(twiceArea) || !(twiceArea>0.0)) {
                    std::ostringstream message;
                    message<<"degenerate OCC surface triangle: element="<<element
                           <<", node_tags=["<<ids[0]<<","<<ids[1]<<","<<ids[2]<<"]"
                           <<", twice_area="<<twiceArea<<", patch="<<patch;
                    throw std::runtime_error(message.str());
                }
                t.normal={cross[0]/twiceArea,cross[1]/twiceArea,cross[2]/twiceArea};
                named.push_back({t,patch});
            }
        }
    }
    if(!sawMeshFormat||!sawNodes||!sawElements) {
        throw std::runtime_error(
            "incomplete MSH2 surface file: mesh_format="+std::to_string(sawMeshFormat)+
            ", nodes_section="+std::to_string(sawNodes)+
            ", elements_section="+std::to_string(sawElements));
    }
    if(named.empty()) {
        throw std::runtime_error(
            "MSH2 file contains no TRI_3 surface elements: nodes="+std::to_string(nodeCount)+
            ", elements="+std::to_string(elementCount)+
            ", triangles="+std::to_string(triangleCount)+
            ", skipped_elements="+std::to_string(skippedElementCount)+
            ", parsed_nodes="+std::to_string(nodes.size()));
    }
    double signedVolume=0.0;
    for(const auto& item:named) {
        const auto& p=item.triangle.vertices;
        signedVolume+=Dot(p[0],Cross(p[1],p[2]))/6.0;
    }
    if(signedVolume<0.0) for(auto& item:named) {
        std::swap(item.triangle.vertices[1],item.triangle.vertices[2]);
        item.triangle.normal=Normal(item.triangle);
    }
    ONEFLOW::StlMesh closed; for(const auto& item:named) closed.triangles.push_back(item.triangle);
    const auto topology=ONEFLOW::AnalyzeStlSurface(closed,1.0e-8);
    if(!topology.IsClosedGenusZeroShell()||!topology.HasConsistentOutwardOrientation())
        throw std::runtime_error(
            "native C++ OCC surface export failed closed-shell validation: triangles="+
            std::to_string(named.size())+", boundary_edges="+
            std::to_string(topology.boundaryEdgeCount)+", non_manifold_edges="+
            std::to_string(topology.nonManifoldEdgeCount)+", components="+
            std::to_string(topology.connectedComponentCount)+
            ", duplicate_triangles="+std::to_string(topology.duplicateTriangleCount));
    std::filesystem::create_directories(output.parent_path());
    WriteRegionArtifacts(output,named,mode,"occ_to_stl_cpp");
    std::cout<<"PASS: native C++ OCC-to-STL export "<<output
             <<" ("<<named.size()<<" triangles; parsed "<<nodes.size()
             <<" nodes and "<<elementCount<<" elements)\n";
    return 0;
}
} // namespace

int RunSquarePipeTeeManualStlCommand(int argc,char** argv) {
    try { return RunManualStl(argc,argv); }
    catch(const std::exception& e) { std::cerr<<"square-tee-stl failed: "<<e.what()<<'\n'; return 2; }
}
int RunSquarePipeTeeOccGeoCommand(int argc,char** argv) {
    try { return RunOccGeo(argc,argv); }
    catch(const std::exception& e) { std::cerr<<"square-tee-occ-geo failed: "<<e.what()<<'\n'; return 2; }
}
int RunSquarePipeTeeOccExportCommand(int argc,char** argv) {
    try { return RunOccExport(argc,argv); }
    catch(const std::exception& e) { std::cerr<<"square-tee-export failed: "<<e.what()<<'\n'; return 2; }
}
