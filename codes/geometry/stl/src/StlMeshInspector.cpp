#include "StlMeshInspector.h"

#include <exception>

#include <algorithm>
#include <cmath>
#include <limits>
#include <stdexcept>

namespace ONEFLOW {
namespace {

using Vector3 = std::array<double, 3>;

Vector3 Subtract(const Vector3& a, const Vector3& b)
{
    return {a[0] - b[0], a[1] - b[1], a[2] - b[2]};
}

Vector3 Cross(const Vector3& a, const Vector3& b)
{
    return {
        a[1] * b[2] - a[2] * b[1],
        a[2] * b[0] - a[0] * b[2],
        a[0] * b[1] - a[1] * b[0]};
}

double Length(const Vector3& value)
{
    return std::hypot(value[0], value[1], value[2]);
}

void RequireFinite(const Vector3& value, const char* description)
{
    for (double component : value)
        if (!std::isfinite(component))
            throw std::invalid_argument(
                std::string("STL inspection encountered non-finite ") + description);
}

} // namespace

StlMeshInspectionReport InspectStlMesh(
    const StlMesh& mesh, const StlMeshInspectionOptions& options)
{
    if (!std::isfinite(options.areaTolerance) || options.areaTolerance < 0.0)
        throw std::invalid_argument("STL inspection area tolerance must be finite and non-negative");
    if (!std::isfinite(options.normalMagnitudeTolerance) ||
        options.normalMagnitudeTolerance < 0.0)
        throw std::invalid_argument(
            "STL inspection normal magnitude tolerance must be finite and non-negative");
    if (!std::isfinite(options.normalAlignmentCosine) ||
        options.normalAlignmentCosine < -1.0 ||
        options.normalAlignmentCosine > 1.0)
        throw std::invalid_argument(
            "STL inspection normal alignment cosine must be in [-1, 1]");
    if (!std::isfinite(options.topologyWeldTolerance) ||
        options.topologyWeldTolerance <= 0.0)
        throw std::invalid_argument(
            "STL inspection topology weld tolerance must be positive and finite");

    StlMeshInspectionReport report;
    report.triangleCount = mesh.triangles.size();

    for (const StlTriangle& triangle : mesh.triangles)
    {
        RequireFinite(triangle.normal, "facet normal");
        for (const Vector3& vertex : triangle.vertices)
        {
            RequireFinite(vertex, "vertex coordinate");
            if (!report.hasBounds)
            {
                report.minimum = vertex;
                report.maximum = vertex;
                report.hasBounds = true;
            }
            else
            {
                for (std::size_t axis = 0; axis < 3; ++axis)
                {
                    report.minimum[axis] = std::min(report.minimum[axis], vertex[axis]);
                    report.maximum[axis] = std::max(report.maximum[axis], vertex[axis]);
                }
            }
        }

        const Vector3 edge1 = Subtract(triangle.vertices[1], triangle.vertices[0]);
        const Vector3 edge2 = Subtract(triangle.vertices[2], triangle.vertices[0]);
        RequireFinite(edge1, "edge vector");
        RequireFinite(edge2, "edge vector");
        const Vector3 geometricNormal = Cross(edge1, edge2);
        RequireFinite(geometricNormal, "geometric normal");
        const double twiceArea = Length(geometricNormal);
        const double area = 0.5 * twiceArea;
        if (!std::isfinite(area))
            throw std::invalid_argument("STL inspection surface area overflowed");
        report.surfaceArea += area;
        if (!std::isfinite(report.surfaceArea))
            throw std::invalid_argument("STL inspection accumulated surface area overflowed");

        if (area <= options.areaTolerance)
            ++report.degenerateTriangleCount;

        const double storedNormalLength = Length(triangle.normal);
        if (!std::isfinite(storedNormalLength))
            throw std::invalid_argument("STL inspection stored normal magnitude overflowed");
        if (storedNormalLength == 0.0)
        {
            ++report.zeroNormalCount;
        }
        else
        {
            if (std::abs(storedNormalLength - 1.0) >
                options.normalMagnitudeTolerance)
                ++report.nonUnitNormalCount;

            if (area > options.areaTolerance)
            {
                const double alignment =
                    (triangle.normal[0] / storedNormalLength) *
                        (geometricNormal[0] / twiceArea) +
                    (triangle.normal[1] / storedNormalLength) *
                        (geometricNormal[1] / twiceArea) +
                    (triangle.normal[2] / storedNormalLength) *
                        (geometricNormal[2] / twiceArea);
                if (!std::isfinite(alignment))
                    throw std::invalid_argument("STL inspection normal alignment overflowed");
                if (alignment < options.normalAlignmentCosine)
                    ++report.normalWindingMismatchCount;
            }
        }

        ++report.attributeValueCounts[triangle.attribute];
        if (triangle.attribute != 0)
            ++report.nonzeroAttributeFacetCount;
    }

    try
    {
        report.topology = AnalyzeStlSurface(mesh, options.topologyWeldTolerance);
        if (!std::isfinite(report.topology.signedVolume))
            throw std::invalid_argument("STL topology signed volume is non-finite");
        report.topologyEvaluated = true;
    }
    catch (const std::exception& error)
    {
        report.topologyEvaluated = false;
        report.topology = {};
        report.topologyError = error.what();
    }

    return report;
}

} // namespace ONEFLOW
