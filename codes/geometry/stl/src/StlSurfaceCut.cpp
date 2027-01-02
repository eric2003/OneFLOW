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
#include "StlIndexedPolygonClip.h"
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


StlCutBoundaryVertex TraceBoundaryVertex(
    const StlVertexRegistry& registry,
    std::size_t vertexId,
    std::set<std::size_t>& ancestors)
{
    if (!ancestors.insert(vertexId).second)
        throw std::runtime_error("cyclic STL vertex provenance detected");
    StlCutBoundaryVertex result;
    result.vertexId = vertexId;
    result.point = registry.PointAt(vertexId);
    const auto& origins = registry.Provenance(vertexId);
    if (origins.empty())
        throw std::runtime_error("STL cut boundary vertex has no recorded provenance");
    for (const auto& origin : origins)
    {
        StlCutVertexOrigin traced;
        traced.kind = origin.kind;
        traced.sourceOccurrence = origin.sourceOccurrence;
        traced.sourceEdgeId = origin.sourceEdgeId;
        traced.intersectedEdgeId = origin.intersectedEdgeId;
        traced.planeName = origin.planeName;
        for (std::size_t parentId : origin.parentVertexIds)
            traced.parents.push_back(
                TraceBoundaryVertex(registry, parentId, ancestors));
        result.origins.push_back(std::move(traced));
    }
    ancestors.erase(vertexId);
    return result;
}

StlCutBoundaryVertex TraceBoundaryVertex(
    const StlVertexRegistry& registry, std::size_t vertexId)
{
    std::set<std::size_t> ancestors;
    return TraceBoundaryVertex(registry, vertexId, ancestors);
}

std::vector<std::size_t> ExtractLoopIds(
    const std::vector<Edge>& edges, const char* label)
{
    if (edges.size() < 3)
        throw std::runtime_error(std::string(label) + " cut did not produce a closed loop");
    std::map<std::size_t, std::set<std::size_t>> adjacency;
    for (const Edge& edge : edges)
    {
        adjacency[edge.first].insert(edge.second);
        adjacency[edge.second].insert(edge.first);
    }
    for (const auto& item : adjacency)
        if (item.second.size() != 2)
            throw std::runtime_error(
                std::string(label) + " cut is open, branched, or self-touching");

    const std::size_t start = adjacency.begin()->first;
    std::size_t previous = std::numeric_limits<std::size_t>::max();
    std::size_t current = start;
    std::vector<std::size_t> loop;
    do
    {
        loop.push_back(current);
        const auto& neighbors = adjacency.at(current);
        auto next = neighbors.begin();
        if (*next == previous) ++next;
        previous = current;
        current = *next;
        if (loop.size() > adjacency.size())
            throw std::runtime_error(
                std::string(label) + " cut loop traversal did not close");
    } while (current != start);
    if (loop.size() != adjacency.size())
        throw std::runtime_error(
            std::string(label) + " cut produced multiple loops");
    return loop;
}

std::vector<std::size_t> ExtractCapLoopIds(
    const std::vector<std::array<std::size_t, 3>>& triangles,
    const char* label)
{
    if (triangles.empty())
        throw std::runtime_error(std::string(label) + " reusable cap contains no triangles");
    std::map<Edge, std::size_t> counts;
    for (const auto& ids : triangles)
    {
        if (ids[0] == ids[1] || ids[1] == ids[2] || ids[2] == ids[0])
            throw std::runtime_error(
                std::string(label) + " reusable cap contains a degenerate triangle");
        for (std::size_t i = 0; i < 3; ++i)
            ++counts[std::minmax(ids[i], ids[(i + 1) % 3])];
    }
    std::vector<Edge> boundary;
    for (const auto& [edge, count] : counts)
    {
        if (count > 2)
            throw std::runtime_error(
                std::string(label) + " reusable cap contains non-manifold edges");
        if (count == 1) boundary.push_back(edge);
    }
    return ExtractLoopIds(boundary, label);
}

std::vector<std::size_t> FindExistingCapIds(
    const std::vector<std::array<std::size_t, 3>>& triangles,
    const StlIndexedSurface& surface,
    const StlCutPlane& plane,
    const Point& normal,
    const Point& outward,
    double tolerance,
    const char* label)
{
    const auto& registry = surface.Registry();
    std::vector<bool> isCap(triangles.size(), false);
    std::size_t candidateCount = 0;
    for (std::size_t i = 0; i < triangles.size(); ++i)
    {
        isCap[i] = std::all_of(
            triangles[i].begin(), triangles[i].end(),
            [&](std::size_t id)
            {
                return std::abs(SignedDistance(
                    registry.PointAt(id), plane, normal)) <= tolerance;
            });
        if (isCap[i]) ++candidateCount;
    }
    if (candidateCount == 0) return {};

    std::map<Edge, std::size_t> capEdges;
    std::map<Edge, std::size_t> sideEdges;
    for (std::size_t i = 0; i < triangles.size(); ++i)
    {
        auto& counts = isCap[i] ? capEdges : sideEdges;
        const auto& ids = triangles[i];
        for (std::size_t edgeIndex = 0; edgeIndex < 3; ++edgeIndex)
            ++counts[std::minmax(ids[edgeIndex], ids[(edgeIndex + 1) % 3])];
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
        const auto& a = registry.PointAt(edge.first);
        const auto& b = registry.PointAt(edge.second);
        if (std::abs(SignedDistance(a, plane, normal)) <= 2.0 * tolerance &&
            std::abs(SignedDistance(b, plane, normal)) <= 2.0 * tolerance)
            sharedBoundary.insert(edge);
    }
    if (boundaryEdges != sharedBoundary)
        throw std::runtime_error(
            std::string(label) +
            " coplanar triangles do not form a complete reusable cap");

    for (std::size_t i = 0; i < triangles.size(); ++i)
    {
        if (!isCap[i]) continue;
        const auto& ids = triangles[i];
        const Point& a = registry.PointAt(ids[0]);
        const Point& b = registry.PointAt(ids[1]);
        const Point& c = registry.PointAt(ids[2]);
        const double orientedArea = Dot(Cross(Sub(b, a), Sub(c, a)), outward);
        if (orientedArea <= tolerance * tolerance)
            throw std::runtime_error(
                std::string(label) +
                " coincident cap winding does not match the required outward direction");
    }

    const std::vector<Edge> perimeter(boundaryEdges.begin(), boundaryEdges.end());
    ExtractLoopIds(perimeter, label);

    std::vector<std::size_t> indices;
    indices.reserve(candidateCount);
    for (std::size_t i = 0; i < isCap.size(); ++i)
        if (isCap[i]) indices.push_back(i);
    return indices;
}

double Orient2(const Point2& a,const Point2& b,const Point2& c)
{
    return (b[0]-a[0])*(c[1]-a[1])-(b[1]-a[1])*(c[0]-a[0]);
}

std::vector<std::array<Point,3>> TriangulateCap(
    const std::vector<Point>& loop,const Point& planeNormal,
    const Point& outward,double tolerance)
{
    const std::array<Point, 3> axes{
        Point{1.0, 0.0, 0.0}, Point{0.0, 1.0, 0.0}, Point{0.0, 0.0, 1.0}};
    Point reference = axes[0];
    for (std::size_t axis = 1; axis < axes.size(); ++axis)
        if (std::abs(Dot(axes[axis], planeNormal)) <
            std::abs(Dot(reference, planeNormal)))
            reference = axes[axis];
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
    const StlMesh& source,
    const StlSurfaceCutOptions& options)
{
    // Compatibility adapter only. All clipping, cap reuse, loop extraction,
    // cap generation and topology validation are owned by the PlaneSet kernel.
    StlCutRequest request;
    request.planes = {options.inlet, options.outlet};
    if (request.planes[0].name.empty()) request.planes[0].name = "inlet";
    if (request.planes[1].name.empty()) request.planes[1].name = "outlet";
    request.tolerance = options.tolerance;
    request.generateCaps = options.capBoundaries;
    request.Validate();

    const StlCutResult generic = ExecuteStlCutRequest(source, request);
    const auto& inlet = generic.planeResults.at(request.planes[0].name);
    const auto& outlet = generic.planeResults.at(request.planes[1].name);

    StlSurfaceCutResult result;
    result.wall = generic.wall;
    result.inletCap = inlet.cap;
    result.outletCap = outlet.cap;
    result.inletCapReusedFromSource = inlet.capReusedFromSource;
    result.outletCapReusedFromSource = outlet.capReusedFromSource;
    result.closedSurface = generic.closedSurface;
    result.inletLoop = inlet.boundaryLoop;
    result.outletLoop = outlet.boundaryLoop;
    result.topology = generic.topology;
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

    // Keep canonical vertex and edge IDs throughout clipping, cap reuse,
    // boundary extraction and cap construction. Coordinates are materialized
    // only when the public StlMesh result is assembled.
    StlIndexedSurface indexedSource =
        StlIndexedSurface::FromTriangles(source.triangles, request.tolerance);
    result.sourceEdgeCount = indexedSource.SourceEdgeCount();
    std::set<std::size_t> sourceVertexIds;
    if (request.sourceVertexPolicy == "preserve")
        for (std::size_t id = 0; id < indexedSource.Registry().Size(); ++id)
            sourceVertexIds.insert(id);
    StlEdgeIntersectionCache intersectionCache;

    using TriangleIds = std::array<std::size_t, 3>;
    std::vector<TriangleIds> clippedIds;
    clippedIds.reserve(source.triangles.size());
    for (const TriangleIds& sourceTriangleIds : indexedSource.Triangles())
    {
        std::vector<std::size_t> polygonIds(
            sourceTriangleIds.begin(), sourceTriangleIds.end());
        for (std::size_t planeIndex = 0;
             planeIndex < request.planes.size() && !polygonIds.empty();
             ++planeIndex)
        {
            const StlCutPlane& plane = request.planes[planeIndex];
            polygonIds = ClipStlIndexedPolygon(
                polygonIds,
                indexedSource,
                plane.point,
                normals[planeIndex],
                plane.name,
                plane.keepPositive,
                request.tolerance,
                intersectionCache,
                &sourceVertexIds,
                request.sourceVertexPolicy == "snap"
                    ? StlIndexedSourceVertexPolicy::Snap
                    : StlIndexedSourceVertexPolicy::Preserve);
        }

        for (std::size_t index = 1; index + 1 < polygonIds.size(); ++index)
        {
            const TriangleIds candidate{
                polygonIds[0], polygonIds[index], polygonIds[index + 1]};
            const Point& a = indexedSource.Registry().PointAt(candidate[0]);
            const Point& b = indexedSource.Registry().PointAt(candidate[1]);
            const Point& c = indexedSource.Registry().PointAt(candidate[2]);
            if (Norm(Cross(Sub(b, a), Sub(c, a))) >
                request.tolerance * request.tolerance)
                clippedIds.push_back(candidate);
        }
    }
    if (clippedIds.empty())
        throw std::runtime_error(
            "Configured cutting planes removed the complete STL surface");

    // Match the Python reference: cap detection and removal operate on the
    // same indexed triangles. Previously reused caps remain visible while
    // validating later planes, but are never removed or assigned twice.
    std::vector<TriangleIds> remainingIds = clippedIds;
    std::vector<std::vector<TriangleIds>> reusedCapsIds(request.planes.size());
    std::vector<Point> outwardNormals;
    outwardNormals.reserve(request.planes.size());
    for (std::size_t planeIndex = 0;
         planeIndex < request.planes.size(); ++planeIndex)
    {
        const StlCutPlane& plane = request.planes[planeIndex];
        outwardNormals.push_back(
            Mul(normals[planeIndex], plane.keepPositive ? -1.0 : 1.0));
        std::vector<TriangleIds> retainedSurfaceIds = remainingIds;
        for (const auto& previousCap : reusedCapsIds)
            retainedSurfaceIds.insert(
                retainedSurfaceIds.end(), previousCap.begin(), previousCap.end());

        const std::vector<std::size_t> candidates = FindExistingCapIds(
            retainedSurfaceIds, indexedSource, plane, normals[planeIndex],
            outwardNormals.back(), request.tolerance, plane.name.c_str());
        std::set<std::size_t> removeIndices;
        for (std::size_t index : candidates)
            if (index < remainingIds.size())
            {
                removeIndices.insert(index);
                if (!request.regenerateCoincidentCaps)
                    reusedCapsIds[planeIndex].push_back(remainingIds[index]);
            }

        std::vector<TriangleIds> retained;
        retained.reserve(remainingIds.size() - removeIndices.size());
        for (std::size_t index = 0; index < remainingIds.size(); ++index)
            if (!removeIndices.count(index))
                retained.push_back(remainingIds[index]);
        remainingIds = std::move(retained);
    }
    if (remainingIds.empty())
        throw std::runtime_error(
            "Cutting planes removed all side-wall triangles");

    // Reject degenerate indexed triangles without rebuilding vertex identity.
    std::vector<TriangleIds> sideIds;
    sideIds.reserve(remainingIds.size());
    for (const TriangleIds& ids : remainingIds)
    {
        if (ids[0] == ids[1] || ids[1] == ids[2] || ids[2] == ids[0])
        {
            ++result.removedDegenerateTriangleCount;
            continue;
        }
        const Point& a = indexedSource.Registry().PointAt(ids[0]);
        const Point& b = indexedSource.Registry().PointAt(ids[1]);
        const Point& c = indexedSource.Registry().PointAt(ids[2]);
        if (Norm(Cross(Sub(b, a), Sub(c, a))) <=
            request.tolerance * request.tolerance)
        {
            ++result.removedDegenerateTriangleCount;
            continue;
        }
        sideIds.push_back(ids);
    }
    if (sideIds.empty())
        throw std::runtime_error(
            "Multi-plane cutting produced no non-degenerate side surface");

    std::map<Edge, std::size_t> edgeUses;
    for (const TriangleIds& ids : sideIds)
        for (std::size_t i = 0; i < 3; ++i)
            ++edgeUses[std::minmax(ids[i], ids[(i + 1) % 3])];

    std::vector<std::vector<Edge>> planeEdges(request.planes.size());
    for (const auto& [edge, count] : edgeUses)
    {
        if (count == 2) continue;
        if (count != 1)
            throw std::runtime_error(
                "Clipped STL contains a non-manifold edge");

        const Point& a = indexedSource.Registry().PointAt(edge.first);
        const Point& b = indexedSource.Registry().PointAt(edge.second);
        std::vector<std::size_t> matchingPlanes;
        for (std::size_t i = 0; i < request.planes.size(); ++i)
        {
            if (std::abs(SignedDistance(a, request.planes[i], normals[i])) <=
                    2.0 * request.tolerance &&
                std::abs(SignedDistance(b, request.planes[i], normals[i])) <=
                    2.0 * request.tolerance)
                matchingPlanes.push_back(i);
        }
        if (matchingPlanes.size() != 1)
            throw std::runtime_error(
                "Clipped STL contains a boundary edge that lies on zero or "
                "multiple cutting planes; intersecting cut boundaries are not supported");
        planeEdges[matchingPlanes.front()].push_back(edge);
    }

    const auto buildMesh = [&](const std::vector<TriangleIds>& triangles,
                               const std::string& header)
    {
        StlMesh mesh;
        mesh.header = header;
        mesh.triangles.reserve(triangles.size());
        for (const TriangleIds& ids : triangles)
        {
            StlTriangle triangle;
            triangle.vertices = {
                indexedSource.Registry().PointAt(ids[0]),
                indexedSource.Registry().PointAt(ids[1]),
                indexedSource.Registry().PointAt(ids[2])};
            triangle.normal = Unit(
                Cross(
                    Sub(triangle.vertices[1], triangle.vertices[0]),
                    Sub(triangle.vertices[2], triangle.vertices[0])),
                "output triangle normal");
            mesh.triangles.push_back(triangle);
        }
        return mesh;
    };

    std::set<std::size_t> usedSideVertices;
    for (const TriangleIds& ids : sideIds)
        usedSideVertices.insert(ids.begin(), ids.end());
    result.weldedVertexCount = usedSideVertices.size();

    result.wall = buildMesh(sideIds, "oneflow_stl_cut_wall");
    result.closedSurface = result.wall;
    for (std::size_t planeIndex = 0;
         planeIndex < request.planes.size(); ++planeIndex)
    {
        const StlCutPlane& plane = request.planes[planeIndex];
        std::vector<std::size_t> loopIds;
        if (!reusedCapsIds[planeIndex].empty())
            loopIds = ExtractCapLoopIds(
                reusedCapsIds[planeIndex], plane.name.c_str());
        else if (!planeEdges[planeIndex].empty())
            loopIds = ExtractLoopIds(
                planeEdges[planeIndex], plane.name.c_str());
        else if (request.generateCaps)
            throw std::runtime_error(
                plane.name + " cut did not produce a closed boundary loop");

        std::vector<TriangleIds> capIds = reusedCapsIds[planeIndex];
        if (request.generateCaps && capIds.empty())
        {
            std::vector<Point> loop;
            loop.reserve(loopIds.size());
            for (std::size_t id : loopIds)
                loop.push_back(indexedSource.Registry().PointAt(id));
            const auto capTriangles = TriangulateCap(
                loop, normals[planeIndex], outwardNormals[planeIndex],
                request.tolerance);
            std::map<Point, std::size_t> loopVertexIds;
            for (std::size_t i = 0; i < loopIds.size(); ++i)
                loopVertexIds.emplace(loop[i], loopIds[i]);
            capIds.reserve(capTriangles.size());
            for (const auto& triangle : capTriangles)
                capIds.push_back({
                    loopVertexIds.at(triangle[0]),
                    loopVertexIds.at(triangle[1]),
                    loopVertexIds.at(triangle[2])});
        }

        StlCutPlaneResult planeResult;
        planeResult.boundaryLoop.reserve(loopIds.size());
        planeResult.boundaryVertexIds = loopIds;
        planeResult.boundaryEdgeIds.reserve(loopIds.size());
        planeResult.boundaryVertexProvenance.reserve(loopIds.size());
        for (std::size_t index = 0; index < loopIds.size(); ++index)
        {
            const std::size_t id = loopIds[index];
            planeResult.boundaryLoop.push_back(
                indexedSource.Registry().PointAt(id));
            planeResult.boundaryEdgeIds.push_back(
                indexedSource.EdgeId(id, loopIds[(index + 1) % loopIds.size()]));
            planeResult.boundaryVertexProvenance.push_back(
                TraceBoundaryVertex(indexedSource.Registry(), id));
        }
        planeResult.cap = buildMesh(
            capIds, "oneflow_stl_cut_" + plane.name);
        planeResult.capReusedFromSource =
            !reusedCapsIds[planeIndex].empty();
        AppendTriangles(result.closedSurface, planeResult.cap);
        result.planeResults.emplace(plane.name, std::move(planeResult));
    }

    // Export the same auditable source-edge subset as the Python CORE: every
    // original indexed edge referenced recursively by boundary provenance.
    std::set<std::size_t> referencedSourceEdgeIds;
    std::vector<const StlCutBoundaryVertex*> pendingVertices;
    for (const auto& [planeName, planeResult] : result.planeResults)
        for (const auto& vertex : planeResult.boundaryVertexProvenance)
            pendingVertices.push_back(&vertex);
    while (!pendingVertices.empty())
    {
        const StlCutBoundaryVertex* vertex = pendingVertices.back();
        pendingVertices.pop_back();
        for (const auto& origin : vertex->origins)
        {
            if (origin.kind == "edge_plane_intersection" &&
                origin.sourceEdgeId.has_value())
                referencedSourceEdgeIds.insert(*origin.sourceEdgeId);
            for (const auto& parent : origin.parents)
                pendingVertices.push_back(&parent);
        }
    }
    for (std::size_t edgeId : referencedSourceEdgeIds)
    {
        if (edgeId >= indexedSource.SourceEdgeCount())
            throw std::runtime_error(
                "Boundary provenance references an unknown source edge");
        const auto& endpoints = indexedSource.Edges().at(edgeId);
        result.sourceEdgeRecords.push_back({
            edgeId, {endpoints.first, endpoints.second}});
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

StlCutResult ExecuteStlCutRequest(
    const StlMesh& source,
    const StlCutRequest& request)
{
    request.Validate();
    StlCutResult result = PlaneSetStlCutter().Execute(source, request);
    if (request.generateCaps &&
        (!result.topology.IsClosedGenusZeroShell() ||
         !result.topology.HasConsistentOutwardOrientation()))
        throw std::runtime_error(
            "multi-plane STL cut did not produce one closed, outward-oriented fluid shell");
    return result;
}

void StlCutRequest::Validate() const
{
    if (planes.empty())
        throw std::invalid_argument("STL cut request requires at least one plane");
    if (sourceVertexPolicy != "preserve" && sourceVertexPolicy != "snap")
        throw std::invalid_argument(
            "STL source_vertex_policy must be 'preserve' or 'snap'");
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
    std::size_t assignedPlaneCount = 0;
    for (const StlCutPlane& plane : planes)
    {
        if (!plane.boundary) continue;
        ++assignedPlaneCount;
        if (plane.boundary->subregionName.empty() ||
            plane.boundary->parentRegion.empty() ||
            !subregionNames.insert(plane.boundary->subregionName).second)
            throw std::invalid_argument(
                "STL cut boundaries require unique non-empty region names");
    }
    if (assignedPlaneCount != 0 && assignedPlaneCount != planes.size())
        throw std::invalid_argument(
            "STL cut boundaries must be assigned to every plane or to none");
}

void SetStlCutRegionAssignments(
    StlCutRequest& request,
    const std::vector<StlRegionAssignment>& assignments)
{
    for (StlCutPlane& plane : request.planes)
        plane.boundary.reset();

    std::map<std::string, StlCutPlane*> planesByName;
    for (StlCutPlane& plane : request.planes)
        planesByName.emplace(plane.name, &plane);

    for (const StlRegionAssignment& assignment : assignments)
    {
        const auto plane = planesByName.find(assignment.planeName);
        if (plane == planesByName.end())
            throw std::invalid_argument(
                "Unknown STL cut plane: " + assignment.planeName);
        if (plane->second->boundary)
            throw std::invalid_argument(
                "Duplicate STL cut plane region assignment");
        plane->second->boundary = StlCutBoundary{
            assignment.subregionName, assignment.parentRegion};
    }
    request.Validate();
}

std::vector<StlRegionAssignment> GetStlCutRegionAssignments(
    const StlCutRequest& request)
{
    std::vector<StlRegionAssignment> assignments;
    for (const StlCutPlane& plane : request.planes)
    {
        if (!plane.boundary) continue;
        assignments.push_back({
            plane.name,
            plane.boundary->subregionName,
            plane.boundary->parentRegion});
    }
    return assignments;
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
    if (document.contains("source_vertex_policy"))
        request.sourceVertexPolicy =
            document.at("source_vertex_policy").get<std::string>();
    if (document.contains("regenerate_coincident_caps"))
        request.regenerateCoincidentCaps =
            document.at("regenerate_coincident_caps").get<bool>();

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
        const bool hasBoundary = item.contains("boundary");
        const bool hasLegacySubregion = item.contains("subregion");
        const bool hasLegacyParent = item.contains("parent_region");
        if (hasBoundary && (hasLegacySubregion || hasLegacyParent))
            throw std::invalid_argument(
                "A cut plane cannot mix boundary and legacy region fields");
        if (hasLegacySubregion != hasLegacyParent)
            throw std::invalid_argument(
                "A legacy cut plane must specify both subregion and parent_region, or neither");
        if (hasBoundary)
        {
            const auto& boundary = item.at("boundary");
            if (!boundary.is_object())
                throw std::invalid_argument("A cut plane boundary must be an object");
            plane.boundary = StlCutBoundary{
                boundary.at("subregion_name").get<std::string>(),
                boundary.at("parent_region").get<std::string>()};
        }
        else if (hasLegacySubregion)
        {
            plane.boundary = StlCutBoundary{
                item.at("subregion").get<std::string>(),
                item.at("parent_region").get<std::string>()};
        }
        request.planes.push_back(plane);
    }
    if (document.contains("region_assignments")) {
        if (std::any_of(request.planes.begin(), request.planes.end(),
                        [](const StlCutPlane& p) { return p.boundary.has_value(); }))
            throw std::invalid_argument("Do not mix nested boundary and legacy region_assignments");
        std::vector<StlRegionAssignment> assignments;
        for (const auto& item : document.at("region_assignments"))
            assignments.push_back({item.at("plane_name").get<std::string>(),
                item.at("subregion_name").get<std::string>(), item.at("parent_region").get<std::string>()});
        SetStlCutRegionAssignments(request, assignments);
    }
    // Geometry-only requests omit all boundary records. Validate rejects
    // partial mappings while allowing either zero or one assignment per plane.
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

    // Preserve the legacy strategy entry point while routing directly to the
    // sole geometry implementation. Plane count is request data, not an
    // algorithm-selection decision.
    return ExecuteStlCutRequest(source, request);
}

} // namespace ONEFLOW
