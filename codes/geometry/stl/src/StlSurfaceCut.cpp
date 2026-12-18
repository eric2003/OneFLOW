/*---------------------------------------------------------------------------*\
    OneFLOW - LargeScale Multiphysics Scientific Simulation Environment
    Copyright (C) 2017-2026 He Xin and the OneFLOW contributors.
-------------------------------------------------------------------------------
License
    This file is part of OneFLOW.

    OneFLOW is free software; you can redistribute it and/or modify it
    under the terms of the GNU General Public License as published by
    the Free Software Foundation, either version 3 of the License, or
    (at your option) any later version.

    OneFLOW is distributed in the hope that it will be useful, but WITHOUT
    ANY WARRANTY; without even the implied warranty of MERCHANTABILITY or
    FITNESS FOR A PARTICULAR PURPOSE.  See the GNU General Public License
    for more details.

    You should have received a copy of the GNU General Public License
    along with OneFLOW.  If not, see <http://www.gnu.org/licenses/>.

\*---------------------------------------------------------------------------*/

#include "StlSurfaceCut.h"
#include "StlVertexWelding.h"

#include <nlohmann/json.hpp>

#include <fstream>

#include <algorithm>
#include <array>
#include <cmath>
#include <limits>
#include <map>
#include <set>
#include <string>
#include <tuple>
#include <iterator>
#include <stdexcept>
#include <utility>
#include <vector>

namespace ONEFLOW {
namespace {

using Point = std::array<double, 3>;
using Point2 = std::array<double, 2>;
using Edge = std::pair<std::size_t, std::size_t>;

Point Add(const Point& a, const Point& b) { return {a[0]+b[0],a[1]+b[1],a[2]+b[2]}; }
Point Sub(const Point& a, const Point& b) { return {a[0]-b[0],a[1]-b[1],a[2]-b[2]}; }
Point Mul(const Point& a, double s) { return {a[0]*s,a[1]*s,a[2]*s}; }
double Dot(const Point& a, const Point& b) { return a[0]*b[0]+a[1]*b[1]+a[2]*b[2]; }
Point Cross(const Point& a, const Point& b)
{
    return {a[1]*b[2]-a[2]*b[1],a[2]*b[0]-a[0]*b[2],a[0]*b[1]-a[1]*b[0]};
}
double Norm(const Point& a) { return std::sqrt(Dot(a,a)); }
Point Unit(const Point& a, const char* label)
{
    const double length = Norm(a);
    if (!std::isfinite(length) || length <= 1.0e-15)
        throw std::invalid_argument(std::string("Invalid ") + label + " vector");
    return Mul(a, 1.0/length);
}
double Distance2(const Point& a, const Point& b)
{
    const Point d = Sub(a,b);
    return Dot(d,d);
}
double SignedDistance(const Point& p, const StlCutPlane& plane, const Point& normal)
{
    return Dot(Sub(p,plane.point),normal);
}


std::vector<Point> ClipPolygon(
    const std::vector<Point>& polygon, const StlCutPlane& plane,
    const Point& normal, double tolerance)
{
    std::vector<Point> output;
    if(polygon.empty()) return output;
    auto distance=[&](const Point& p)
    {
        const double d=SignedDistance(p,plane,normal);
        return plane.keepPositive ? d : -d;
    };
    Point previous=polygon.back();
    double previousDistance=distance(previous);
    bool previousInside=previousDistance>=-tolerance;
    for(const Point& current:polygon)
    {
        const double currentDistance=distance(current);
        const bool currentInside=currentDistance>=-tolerance;
        if(currentInside!=previousInside)
        {
            const double denominator=previousDistance-currentDistance;
            if(std::abs(denominator)>std::numeric_limits<double>::epsilon())
            {
                const double t=std::clamp(previousDistance/denominator,0.0,1.0);
                const Point intersection=Add(previous,Mul(Sub(current,previous),t));
                const double signedDistance=SignedDistance(intersection,plane,normal);
                output.push_back(Sub(intersection,Mul(normal,signedDistance)));
            }
        }
        if(currentInside)
        {
            const double signedDistance=SignedDistance(current,plane,normal);
            output.push_back(std::abs(signedDistance)<=tolerance
                ? Sub(current,Mul(normal,signedDistance)) : current);
        }
        previous=current;
        previousDistance=currentDistance;
        previousInside=currentInside;
    }
    std::vector<Point> clean;
    for(const Point& p:output)
        if(clean.empty() || Distance2(clean.back(),p)>tolerance*tolerance*0.01)
            clean.push_back(p);
    if(clean.size()>1 && Distance2(clean.front(),clean.back())<=tolerance*tolerance*0.01)
        clean.pop_back();
    return clean;
}

void AddPolygon(
    StlMesh& mesh,const std::vector<Point>& polygon,double tolerance)
{
    if(polygon.size()<3) return;
    for(std::size_t i=1;i+1<polygon.size();++i)
    {
        StlTriangle tri;
        tri.vertices={polygon[0],polygon[i],polygon[i+1]};
        const Point n=Cross(Sub(tri.vertices[1],tri.vertices[0]),Sub(tri.vertices[2],tri.vertices[0]));
        const double length=Norm(n);
        if(!std::isfinite(length)||length<=tolerance*tolerance) continue;
        tri.normal=Mul(n,1.0/length);
        mesh.triangles.push_back(tri);
    }
}

std::vector<Point> ExtractLoop(
    const std::vector<Edge>& edges,const std::vector<Point>& points,const char* label)
{
    if(edges.size()<3) throw std::runtime_error(std::string(label)+" cut did not produce a closed loop");
    std::map<std::size_t,std::set<std::size_t>> adjacency;
    for(const Edge& e:edges){adjacency[e.first].insert(e.second);adjacency[e.second].insert(e.first);}
    for(const auto& item:adjacency)
        if(item.second.size()!=2)
            throw std::runtime_error(std::string(label)+" cut is open, branched, or self-touching");
    const std::size_t start=adjacency.begin()->first;
    std::size_t previous=std::numeric_limits<std::size_t>::max();
    std::size_t current=start;
    std::vector<std::size_t> ids;
    do
    {
        ids.push_back(current);
        const auto& neighbors=adjacency.at(current);
        auto it=neighbors.begin();
        std::size_t next=*it;
        if(next==previous) next=*std::next(it);
        previous=current;
        current=next;
        if(ids.size()>adjacency.size())
            throw std::runtime_error(std::string(label)+" cut loop traversal did not close");
    }while(current!=start);
    if(ids.size()!=adjacency.size())
        throw std::runtime_error(std::string(label)+" cut produced multiple loops");
    std::vector<Point> loop;
    for(std::size_t id:ids) loop.push_back(points[id]);
    return loop;
}

std::vector<std::size_t> FindExistingCap(
    const StlMesh& mesh,
    const StlCutPlane& plane,
    const Point& normal,
    const Point& outward,
    double tolerance,
    const char* label)
{
    std::vector<bool> isCap(mesh.triangles.size(), false);
    std::size_t candidateCount = 0;
    for (std::size_t i = 0; i < mesh.triangles.size(); ++i)
    {
        const auto& triangle = mesh.triangles[i];
        isCap[i] = std::all_of(
            triangle.vertices.begin(), triangle.vertices.end(),
            [&](const Point& point)
            {
                return std::abs(SignedDistance(point, plane, normal)) <= tolerance;
            });
        if (isCap[i]) ++candidateCount;
    }
    if (candidateCount == 0) return {};

    // Match Python's strict cap-reuse contract: the candidate patch must have
    // one complete perimeter, that perimeter must be exactly the boundary
    // shared with the retained side wall, and every cap face must already
    // have the required outward winding.
    StlVertexWelder welder(tolerance);
    std::vector<std::array<std::size_t, 3>> triangleIds;
    triangleIds.reserve(mesh.triangles.size());
    for (const StlTriangle& triangle : mesh.triangles)
    {
        std::array<std::size_t, 3> ids{};
        for (std::size_t i = 0; i < 3; ++i)
            ids[i] = welder.Insert(triangle.vertices[i]);
        triangleIds.push_back(ids);
    }

    std::map<Edge, std::size_t> capEdges;
    std::map<Edge, std::size_t> sideEdges;
    for (std::size_t i = 0; i < triangleIds.size(); ++i)
    {
        auto& counts = isCap[i] ? capEdges : sideEdges;
        for (std::size_t edgeIndex = 0; edgeIndex < 3; ++edgeIndex)
        {
            const std::size_t a = triangleIds[i][edgeIndex];
            const std::size_t b = triangleIds[i][(edgeIndex + 1) % 3];
            ++counts[std::minmax(a, b)];
        }
    }

    std::set<Edge> boundaryEdges;
    for (const auto& [edge, count] : capEdges)
    {
        if (count > 2)
            throw std::runtime_error(
                std::string(label) + " coincident cap contains non-manifold edges");
        if (count == 1) boundaryEdges.insert(edge);
    }
    if (boundaryEdges.size() < 3)
        throw std::runtime_error(
            std::string(label) + " coincident cap has no valid perimeter");

    std::set<Edge> sharedBoundary;
    for (const auto& [edge, count] : sideEdges)
    {
        if (count != 1) continue;
        const Point& a = welder.Points()[edge.first];
        const Point& b = welder.Points()[edge.second];
        if (std::abs(SignedDistance(a, plane, normal)) <= 2.0 * tolerance &&
            std::abs(SignedDistance(b, plane, normal)) <= 2.0 * tolerance)
            sharedBoundary.insert(edge);
    }
    if (boundaryEdges != sharedBoundary)
        throw std::runtime_error(
            std::string(label) +
            " coplanar triangles do not form a complete reusable cap");

    for (std::size_t i = 0; i < triangleIds.size(); ++i)
    {
        if (!isCap[i]) continue;
        const auto& ids = triangleIds[i];
        const Point& a = welder.Points()[ids[0]];
        const Point& b = welder.Points()[ids[1]];
        const Point& c = welder.Points()[ids[2]];
        const double orientedArea = Dot(Cross(Sub(b, a), Sub(c, a)), outward);
        if (orientedArea <= tolerance * tolerance)
            throw std::runtime_error(
                std::string(label) +
                " coincident cap winding does not match the required outward direction");
    }

    const std::vector<Edge> perimeter(boundaryEdges.begin(), boundaryEdges.end());
    ExtractLoop(perimeter, welder.Points(), label);

    std::vector<std::size_t> indices;
    indices.reserve(candidateCount);
    for (std::size_t i = 0; i < isCap.size(); ++i)
        if (isCap[i]) indices.push_back(i);
    return indices;
}

void ReuseExistingCap(
    StlMesh& wall,
    StlMesh& cap,
    const StlCutPlane& plane,
    const Point& normal,
    const Point& outward,
    double tolerance,
    const char* label,
    const StlMesh* previouslyReusedCaps = nullptr)
{
    // Python validates a candidate cap against the complete retained shell,
    // including caps already assigned to earlier planes. This matters when
    // source caps share perimeter edges (for example, the three terminal
    // faces of a rectangular T-junction). Candidate indices are still mapped
    // back to the unassigned wall so a previously assigned cap is never
    // duplicated or removed twice.
    StlMesh retainedSurface = wall;
    if (previouslyReusedCaps)
    {
        retainedSurface.triangles.insert(
            retainedSurface.triangles.end(),
            previouslyReusedCaps->triangles.begin(),
            previouslyReusedCaps->triangles.end());
    }

    const std::vector<std::size_t> indices =
        FindExistingCap(retainedSurface, plane, normal, outward, tolerance, label);
    std::vector<std::size_t> wallIndices;
    for (std::size_t index : indices)
        if (index < wall.triangles.size())
            wallIndices.push_back(index);
    if (wallIndices.empty()) return;

    std::vector<bool> remove(wall.triangles.size(), false);
    for (std::size_t index : wallIndices)
    {
        remove[index] = true;
        cap.triangles.push_back(wall.triangles[index]);
    }
    std::vector<StlTriangle> retained;
    retained.reserve(wall.triangles.size() - wallIndices.size());
    for (std::size_t i = 0; i < wall.triangles.size(); ++i)
        if (!remove[i]) retained.push_back(wall.triangles[i]);
    wall.triangles = std::move(retained);
}

double Orient2(const Point2& a,const Point2& b,const Point2& c)
{
    return (b[0]-a[0])*(c[1]-a[1])-(b[1]-a[1])*(c[0]-a[0]);
}

std::vector<std::array<Point,3>> TriangulateCap(
    const std::vector<Point>& loop,const Point& planeNormal,
    const Point& outward,double tolerance)
{
    Point reference{1,0,0};
    if(std::abs(Dot(reference,planeNormal))>0.8) reference={0,1,0};
    const Point u=Unit(Cross(reference,planeNormal),"cap projection basis");
    const Point v=Cross(planeNormal,u);
    std::vector<Point2> projected;
    projected.reserve(loop.size());
    for(const Point& p:loop)
    {
        const Point q=Sub(p,loop.front());
        projected.push_back({Dot(q,u),Dot(q,v)});
    }
    double area=0.0;
    for(std::size_t i=0;i<projected.size();++i)
    {
        const Point2& a=projected[i];
        const Point2& b=projected[(i+1)%projected.size()];
        area+=a[0]*b[1]-b[0]*a[1];
    }
    if(std::abs(area)<=tolerance*tolerance)
        throw std::runtime_error("Cut boundary encloses zero area");
    const double winding=area>0.0?1.0:-1.0;
    std::vector<std::size_t> remaining(loop.size());
    for(std::size_t i=0;i<remaining.size();++i) remaining[i]=i;
    std::vector<std::array<Point,3>> triangles;
    auto inside=[&](const Point2& p,const Point2& a,const Point2& b,const Point2& c)
    {
        const double eps=tolerance*tolerance;
        return winding*Orient2(a,b,p)>=-eps &&
               winding*Orient2(b,c,p)>=-eps &&
               winding*Orient2(c,a,p)>=-eps;
    };
    while(remaining.size()>3)
    {
        bool found=false;
        for(std::size_t pos=0;pos<remaining.size();++pos)
        {
            const std::size_t a=remaining[(pos+remaining.size()-1)%remaining.size()];
            const std::size_t b=remaining[pos];
            const std::size_t c=remaining[(pos+1)%remaining.size()];
            if(winding*Orient2(projected[a],projected[b],projected[c])<=tolerance*tolerance)
                continue;
            bool contains=false;
            for(std::size_t id:remaining)
            {
                if(id==a||id==b||id==c) continue;
                if(inside(projected[id],projected[a],projected[b],projected[c]))
                {contains=true;break;}
            }
            if(contains) continue;
            triangles.push_back({loop[a],loop[b],loop[c]});
            remaining.erase(remaining.begin()+static_cast<std::ptrdiff_t>(pos));
            found=true;
            break;
        }
        if(!found) throw std::runtime_error("Cut loop cannot be triangulated as a simple polygon");
    }
    triangles.push_back({loop[remaining[0]],loop[remaining[1]],loop[remaining[2]]});
    for(auto& tri:triangles)
    {
        const Point normal=Cross(Sub(tri[1],tri[0]),Sub(tri[2],tri[0]));
        if(Dot(normal,outward)<0.0) std::swap(tri[1],tri[2]);
    }
    return triangles;
}

void AppendTriangles(StlMesh& target,const StlMesh& source)
{
    target.triangles.insert(target.triangles.end(),source.triangles.begin(),source.triangles.end());
}

} // namespace

StlSurfaceCutResult CutStlSurfaceBetweenPlanes(
    const StlMesh& source,const StlSurfaceCutOptions& options)
{
    if(!std::isfinite(options.tolerance)||options.tolerance<=0.0)
        throw std::invalid_argument("STL cutting tolerance must be positive and finite");
    const Point inletNormal=Unit(options.inlet.normal,"inlet plane normal");
    const Point outletNormal=Unit(options.outlet.normal,"outlet plane normal");
    const auto inputTopology=AnalyzeStlSurface(source,options.tolerance);
    if(!inputTopology.IsClosedTwoManifold()||inputTopology.connectedComponentCount!=1||
       inputTopology.signedVolume<=options.tolerance*options.tolerance*options.tolerance)
        throw std::invalid_argument("STL cutting requires one closed, connected, outward-oriented manifold shell");

    StlSurfaceCutResult result;
    result.wall.header="oneflow_stl_cut_wall";
    result.inletCap.header="oneflow_stl_cut_inlet";
    result.outletCap.header="oneflow_stl_cut_outlet";
    result.closedSurface.header="oneflow_stl_cut_closed_surface";
    for(const StlTriangle& triangle:source.triangles)
    {
        std::vector<Point> polygon(triangle.vertices.begin(),triangle.vertices.end());
        polygon=ClipPolygon(polygon,options.inlet,inletNormal,options.tolerance);
        polygon=ClipPolygon(polygon,options.outlet,outletNormal,options.tolerance);
        AddPolygon(result.wall,polygon,options.tolerance);
    }
    if(result.wall.triangles.empty())
        throw std::runtime_error("Cutting planes removed the complete STL surface");

    const Point inletOutward =
        Mul(inletNormal, options.inlet.keepPositive ? -1.0 : 1.0);
    const Point outletOutward =
        Mul(outletNormal, options.outlet.keepPositive ? -1.0 : 1.0);

    // Reuse complete, correctly oriented source caps when a cut plane
    // coincides with an existing planar patch. This is deliberately stricter
    // than a coplanarity test: its entire perimeter must match the retained
    // wall boundary and its winding must already be outward-facing.
    ReuseExistingCap(
        result.wall, result.inletCap, options.inlet, inletNormal,
        inletOutward, options.tolerance, "Inlet");
    ReuseExistingCap(
        result.wall, result.outletCap, options.outlet, outletNormal,
        outletOutward, options.tolerance, "Outlet");
    result.inletCapReusedFromSource = !result.inletCap.triangles.empty();
    result.outletCapReusedFromSource = !result.outletCap.triangles.empty();

    // Canonicalize wall and reused caps through one welder so their shared
    // perimeter vertices have identical coordinates. Count wall edges only:
    // reused cap triangles must not hide the newly exposed wall perimeter.
    StlVertexWelder welded(options.tolerance);
    std::vector<std::array<std::size_t,3>> canonicalIds;
    auto canonicalize = [&](StlMesh& mesh, bool recordWallEdges)
    {
        std::vector<StlTriangle> canonicalTriangles;
        canonicalTriangles.reserve(mesh.triangles.size());
        for (const StlTriangle& triangle : mesh.triangles)
        {
            std::array<std::size_t,3> ids{};
            for (std::size_t i = 0; i < 3; ++i)
                ids[i] = welded.Insert(triangle.vertices[i]);
            if (ids[0] == ids[1] || ids[1] == ids[2] || ids[2] == ids[0])
                continue;
            const auto& points = welded.Points();
            const Point normal = Cross(
                Sub(points[ids[1]], points[ids[0]]),
                Sub(points[ids[2]], points[ids[0]]));
            const double areaTwice = Norm(normal);
            if (!std::isfinite(areaTwice) ||
                areaTwice <= options.tolerance * options.tolerance)
                continue;
            StlTriangle canonical = triangle;
            canonical.vertices = {points[ids[0]], points[ids[1]], points[ids[2]]};
            canonical.normal = Mul(normal, 1.0 / areaTwice);
            canonicalTriangles.push_back(canonical);
            if (recordWallEdges) canonicalIds.push_back(ids);
        }
        mesh.triangles = std::move(canonicalTriangles);
    };
    canonicalize(result.wall, true);
    canonicalize(result.inletCap, false);
    canonicalize(result.outletCap, false);
    if (result.wall.triangles.empty())
        throw std::runtime_error("Cutting planes produced no non-degenerate wall triangles");

    std::map<Edge,std::size_t> edgeUses;
    for(const auto& ids:canonicalIds)
    {
        for(std::size_t i=0;i<3;++i)
        {
            const std::size_t a=ids[i],b=ids[(i+1)%3];
            ++edgeUses[std::minmax(a,b)];
        }
    }
    std::vector<Edge> inletEdges,outletEdges;
    std::size_t boundaryEdgeCount=0,unclassifiedBoundaryEdgeCount=0;
    for(const auto& [edge,count]:edgeUses)
    {
        if(count==2) continue;
        if(count!=1)
            throw std::runtime_error("Clipped STL contains a non-manifold edge");
        ++boundaryEdgeCount;
        const Point& a=welded.Points()[edge.first];
        const Point& b=welded.Points()[edge.second];
        const auto onPlane=[&](const Point& point,const StlCutPlane& plane,const Point& normal)
        {
            return std::abs(SignedDistance(point,plane,normal))<=options.tolerance*2.0;
        };
        const bool onInlet=onPlane(a,options.inlet,inletNormal)&&
                           onPlane(b,options.inlet,inletNormal);
        const bool onOutlet=onPlane(a,options.outlet,outletNormal)&&
                            onPlane(b,options.outlet,outletNormal);
        if(onInlet&&!onOutlet) inletEdges.push_back(edge);
        else if(onOutlet&&!onInlet) outletEdges.push_back(edge);
        else ++unclassifiedBoundaryEdgeCount;
    }
    if(unclassifiedBoundaryEdgeCount!=0)
        throw std::runtime_error(
            "Clipped STL has "+std::to_string(unclassifiedBoundaryEdgeCount)+
            " open boundary edges not lying on exactly one cutting plane "+
            "(total boundary edges="+std::to_string(boundaryEdgeCount)+")");
    result.inletLoop=ExtractLoop(inletEdges,welded.Points(),"Inlet");
    result.outletLoop=ExtractLoop(outletEdges,welded.Points(),"Outlet");

    if (options.capBoundaries)
    {
        if (result.inletCap.triangles.empty())
        {
            for (const auto& tri : TriangulateCap(
                result.inletLoop, inletNormal, inletOutward, options.tolerance))
            {
                StlTriangle item;
                item.vertices = tri;
                item.normal = Unit(
                    Cross(Sub(tri[1], tri[0]), Sub(tri[2], tri[0])),
                    "inlet cap normal");
                result.inletCap.triangles.push_back(item);
            }
        }
        if (result.outletCap.triangles.empty())
        {
            for (const auto& tri : TriangulateCap(
                result.outletLoop, outletNormal, outletOutward, options.tolerance))
            {
                StlTriangle item;
                item.vertices = tri;
                item.normal = Unit(
                    Cross(Sub(tri[1], tri[0]), Sub(tri[2], tri[0])),
                    "outlet cap normal");
                result.outletCap.triangles.push_back(item);
            }
        }
    }
    result.closedSurface=result.wall;
    AppendTriangles(result.closedSurface,result.inletCap);
    AppendTriangles(result.closedSurface,result.outletCap);
    if(options.capBoundaries)
    {
        result.topology=AnalyzeStlSurface(result.closedSurface,options.tolerance);
        if(!result.topology.IsClosedTwoManifold()||result.topology.connectedComponentCount!=1||
           result.topology.signedVolume<=options.tolerance*options.tolerance*options.tolerance)
            throw std::runtime_error("Capped STL failed closed-manifold or positive-volume validation");
    }
    return result;
}

StlCutResult CutStlSurfaceByPlanes(
    const StlMesh& source,
    const StlCutRequest& request)
{
    request.Validate();

    std::vector<Point> normals;
    normals.reserve(request.planes.size());
    for (const StlCutPlane& plane : request.planes)
        normals.push_back(Unit(plane.normal, "cut plane normal"));

    const auto inputTopology = AnalyzeStlSurface(source, request.tolerance);
    if (!inputTopology.IsClosedTwoManifold() ||
        inputTopology.connectedComponentCount != 1 ||
        inputTopology.signedVolume <=
            request.tolerance * request.tolerance * request.tolerance)
        throw std::invalid_argument(
            "STL cutting requires one closed, connected, outward-oriented manifold shell");

    StlCutResult result;
    result.wall.header = "oneflow_stl_cut_wall";
    result.closedSurface.header = "oneflow_stl_cut_closed_surface";

    for (const StlTriangle& triangle : source.triangles)
    {
        std::vector<Point> polygon(
            triangle.vertices.begin(), triangle.vertices.end());
        for (std::size_t planeIndex = 0;
             planeIndex < request.planes.size() && !polygon.empty();
             ++planeIndex)
        {
            polygon = ClipPolygon(
                polygon, request.planes[planeIndex], normals[planeIndex],
                request.tolerance);
        }
        AddPolygon(result.wall, polygon, request.tolerance);
    }
    if (result.wall.triangles.empty())
        throw std::runtime_error(
            "Configured cutting planes removed the complete STL surface");

    std::vector<StlMesh> caps(request.planes.size());
    StlMesh previouslyReusedCaps;
    std::vector<Point> outwardNormals;
    outwardNormals.reserve(request.planes.size());
    for (std::size_t i = 0; i < request.planes.size(); ++i)
    {
        const StlCutPlane& plane = request.planes[i];
        outwardNormals.push_back(
            Mul(normals[i], plane.keepPositive ? -1.0 : 1.0));
        caps[i].header = "oneflow_stl_cut_" + plane.name;

        ReuseExistingCap(
            result.wall, caps[i], plane, normals[i], outwardNormals[i],
            request.tolerance, plane.name.c_str(), &previouslyReusedCaps);
        previouslyReusedCaps.triangles.insert(
            previouslyReusedCaps.triangles.end(),
            caps[i].triangles.begin(), caps[i].triangles.end());
    }

    // Weld the retained wall and every reused source cap with one canonical
    // representative set. This preserves exact shared perimeter coordinates.
    StlVertexWelder welded(request.tolerance);
    std::vector<std::array<std::size_t, 3>> canonicalWallIds;
    auto canonicalize = [&](StlMesh& mesh, bool recordWallEdges)
    {
        std::vector<StlTriangle> canonicalTriangles;
        canonicalTriangles.reserve(mesh.triangles.size());
        for (const StlTriangle& triangle : mesh.triangles)
        {
            std::array<std::size_t, 3> ids{};
            for (std::size_t i = 0; i < 3; ++i)
                ids[i] = welded.Insert(triangle.vertices[i]);
            if (ids[0] == ids[1] || ids[1] == ids[2] || ids[2] == ids[0])
                continue;

            const auto& points = welded.Points();
            const Point areaVector = Cross(
                Sub(points[ids[1]], points[ids[0]]),
                Sub(points[ids[2]], points[ids[0]]));
            const double areaTwice = Norm(areaVector);
            if (!std::isfinite(areaTwice) ||
                areaTwice <= request.tolerance * request.tolerance)
                continue;

            StlTriangle canonical = triangle;
            canonical.vertices = {
                points[ids[0]], points[ids[1]], points[ids[2]]};
            canonical.normal = Mul(areaVector, 1.0 / areaTwice);
            canonicalTriangles.push_back(canonical);
            if (recordWallEdges) canonicalWallIds.push_back(ids);
        }
        mesh.triangles = std::move(canonicalTriangles);
    };

    canonicalize(result.wall, true);
    for (StlMesh& cap : caps)
        canonicalize(cap, false);
    if (result.wall.triangles.empty())
        throw std::runtime_error(
            "Configured cutting planes produced no non-degenerate wall triangles");

    std::map<Edge, std::size_t> edgeUses;
    for (const auto& ids : canonicalWallIds)
    {
        for (std::size_t i = 0; i < 3; ++i)
            ++edgeUses[std::minmax(ids[i], ids[(i + 1) % 3])];
    }

    std::vector<std::vector<Edge>> planeEdges(request.planes.size());
    std::size_t unclassifiedBoundaryEdgeCount = 0;
    for (const auto& [edge, count] : edgeUses)
    {
        if (count == 2) continue;
        if (count != 1)
            throw std::runtime_error(
                "Clipped STL contains a non-manifold edge");

        const Point& a = welded.Points()[edge.first];
        const Point& b = welded.Points()[edge.second];
        std::vector<std::size_t> matchingPlanes;
        for (std::size_t i = 0; i < request.planes.size(); ++i)
        {
            const auto onPlane = [&](const Point& point)
            {
                return std::abs(SignedDistance(
                    point, request.planes[i], normals[i])) <=
                    request.tolerance * 2.0;
            };
            if (onPlane(a) && onPlane(b))
                matchingPlanes.push_back(i);
        }

        // Edges shared by two cutting planes need a separate junction-cap
        // policy. Reject them explicitly rather than assigning them to an
        // arbitrary port and silently creating overlapping caps.
        if (matchingPlanes.size() != 1)
        {
            ++unclassifiedBoundaryEdgeCount;
            continue;
        }
        planeEdges[matchingPlanes.front()].push_back(edge);
    }
    if (unclassifiedBoundaryEdgeCount != 0)
        throw std::runtime_error(
            "Clipped STL contains boundary edges that lie on zero or multiple "
            "cutting planes; intersecting cut boundaries are not supported");

    result.closedSurface = result.wall;
    for (std::size_t i = 0; i < request.planes.size(); ++i)
    {
        const StlCutPlane& plane = request.planes[i];
        StlCutPlaneResult planeResult;
        planeResult.boundaryLoop = ExtractLoop(
            planeEdges[i], welded.Points(), plane.name.c_str());

        if (request.generateCaps && caps[i].triangles.empty())
        {
            for (const auto& triangle : TriangulateCap(
                planeResult.boundaryLoop, normals[i], outwardNormals[i],
                request.tolerance))
            {
                StlTriangle capTriangle;
                capTriangle.vertices = triangle;
                capTriangle.normal = Unit(
                    Cross(
                        Sub(triangle[1], triangle[0]),
                        Sub(triangle[2], triangle[0])),
                    "cut cap normal");
                caps[i].triangles.push_back(capTriangle);
            }
        }

        planeResult.cap = caps[i];
        AppendTriangles(result.closedSurface, planeResult.cap);
        result.planeResults.emplace(plane.name, std::move(planeResult));
    }

    if (request.generateCaps)
    {
        result.topology = AnalyzeStlSurface(
            result.closedSurface, request.tolerance);
        if (!result.topology.IsClosedTwoManifold() ||
            result.topology.connectedComponentCount != 1 ||
            result.topology.signedVolume <=
                request.tolerance * request.tolerance * request.tolerance)
            throw std::runtime_error(
                "Multi-plane capped STL failed closed-manifold or positive-volume validation");
    }
    return result;
}

StlCutResult PlaneSetStlCutter::Execute(
    const StlMesh& source,
    const StlCutRequest& request) const
{
    return CutStlSurfaceByPlanes(source, request);
}

void StlCutRequest::Validate() const
{
    if (planes.size() < 2)
        throw std::invalid_argument("STL cut request requires at least two planes");
    if (!std::isfinite(tolerance) || tolerance <= 0.0)
        throw std::invalid_argument("STL cut tolerance must be positive and finite");

    std::set<std::string> names;
    for (const StlCutPlane& plane : planes)
    {
        if (plane.name.empty() || !names.insert(plane.name).second)
            throw std::invalid_argument("STL cut plane names must be non-empty and unique");
        for (double value : plane.point)
            if (!std::isfinite(value))
                throw std::invalid_argument("STL cut plane point must be finite");
        for (double value : plane.normal)
            if (!std::isfinite(value))
                throw std::invalid_argument("STL cut plane normal must be finite");
        if (Norm(plane.normal) <= 1.0e-15)
            throw std::invalid_argument("STL cut plane normal must be non-zero");
    }

    std::set<std::string> subregionNames;
    for (const StlRegionAssignment& assignment : regionAssignments)
    {
        if (!names.contains(assignment.planeName))
            throw std::invalid_argument("STL region assignment references an unknown plane");
        if (assignment.subregionName.empty() || assignment.parentRegion.empty() ||
            !subregionNames.insert(assignment.subregionName).second)
            throw std::invalid_argument("STL region assignments require unique non-empty names");
    }
}

StlCutRequest ReadStlCutRequestJson(const std::string& fileName)
{
    std::ifstream input(fileName);
    if (!input)
        throw std::runtime_error("Cannot open STL cut request JSON: " + fileName);

    nlohmann::json document;
    input >> document;
    if (!document.is_object() ||
        document.value("schema", std::string{}) !=
            "oneflow.generic-multi-plane-cut-request" ||
        document.value("version", 0) != 1 ||
        !document.contains("planes") || !document["planes"].is_array())
        throw std::invalid_argument(
            "STL cut request must use oneflow.generic-multi-plane-cut-request v1");

    StlCutRequest request;
    if (document.contains("tolerance"))
        request.tolerance = document.at("tolerance").get<double>();
    if (document.contains("generate_caps"))
        request.generateCaps = document.at("generate_caps").get<bool>();

    const auto readVector = [](const nlohmann::json& value, const char* label)
    {
        if (!value.is_array() || value.size() != 3)
            throw std::invalid_argument(
                std::string("STL cut plane ") + label + " must contain three values");
        std::array<double, 3> result{};
        for (std::size_t i = 0; i < result.size(); ++i)
        {
            result[i] = value.at(i).get<double>();
            if (!std::isfinite(result[i]))
                throw std::invalid_argument(
                    std::string("STL cut plane ") + label + " must be finite");
        }
        return result;
    };

    for (const nlohmann::json& item : document["planes"])
    {
        if (!item.is_object())
            throw std::invalid_argument("Every STL cut plane must be a JSON object");
        StlCutPlane plane;
        plane.name = item.at("name").get<std::string>();
        plane.point = readVector(item.at("point"), "point");
        plane.normal = readVector(item.at("normal"), "normal");
        plane.keepPositive = item.value("keep_positive", true);
        request.planes.push_back(plane);

        const bool hasSubregion = item.contains("subregion");
        const bool hasParent = item.contains("parent_region");
        if (hasSubregion != hasParent)
            throw std::invalid_argument(
                "A cut plane must specify both subregion and parent_region, or neither");
        if (hasSubregion)
        {
            request.regionAssignments.push_back({
                plane.name,
                item.at("subregion").get<std::string>(),
                item.at("parent_region").get<std::string>()
            });
        }
    }

    request.Validate();
    return request;
}

StlCutResult LegacyTwoPlaneStlCutter::Execute(
    const StlMesh& source,
    const StlCutRequest& request) const
{
    request.Validate();
    if (request.planes.size() != 2)
        throw std::invalid_argument(
            "LegacyTwoPlaneStlCutter supports exactly two configured planes");

    StlSurfaceCutOptions options;
    options.inlet = request.planes[0];
    options.outlet = request.planes[1];
    options.tolerance = request.tolerance;
    options.capBoundaries = request.generateCaps;

    const StlSurfaceCutResult legacy =
        CutStlSurfaceBetweenPlanes(source, options);

    StlCutResult result;
    result.wall = legacy.wall;
    result.closedSurface = legacy.closedSurface;
    result.topology = legacy.topology;

    StlCutPlaneResult first;
    first.boundaryLoop = legacy.inletLoop;
    first.cap = legacy.inletCap;
    result.planeResults.emplace(request.planes[0].name, std::move(first));

    StlCutPlaneResult second;
    second.boundaryLoop = legacy.outletLoop;
    second.cap = legacy.outletCap;
    result.planeResults.emplace(request.planes[1].name, std::move(second));
    return result;
}

} // namespace ONEFLOW
