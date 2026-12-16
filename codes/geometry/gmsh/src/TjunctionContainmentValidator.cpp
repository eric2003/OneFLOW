#include "TjunctionContainmentValidator.h"
#include "GmshMeshReader.h"
#include <algorithm>
#include <array>
#include <cmath>
#include <iomanip>
#include <sstream>
#include <stdexcept>
#include <utility>
namespace ONEFLOW {
namespace {
struct TjunctionContainmentResult {
    std::size_t tetrahedronCount{0};
    std::size_t sampleCount{0};
    double tolerance{0.0};
    std::string toleranceSource;
};

TjunctionContainmentResult ValidateTjunctionContainment(
    const GmshMesh& mesh, const TjunctionContainmentOptions& contract,
    const InputPrecisionMetadata& precision)
{
    const std::array<double, 5> values{{
        contract.mainDiameter, contract.branchDiameter, contract.mainInletLength,
        contract.mainOutletLength, contract.branchInletLength}};
    for (double value : values)
        if (!std::isfinite(value) || value <= 0.0)
            throw std::invalid_argument("T-junction geometry contract values must be positive and finite");
    if (!std::isfinite(contract.tolerance) || contract.tolerance < 0.0)
        throw std::invalid_argument("T-junction containment tolerance must be finite and non-negative");
    if (!std::isfinite(precision.coordinateErrorBound) || precision.coordinateErrorBound < 0.0)
        throw std::invalid_argument("STL input precision tolerance must be finite and non-negative");

    const double coordinateScale = *std::max_element(values.begin(), values.end());
    double tolerance = 0.0;
    std::string toleranceSource;
    if (contract.tolerance > 0.0) {
        tolerance = contract.tolerance;
        toleranceSource = "explicit";
    } else if (precision.coordinateErrorBound > 0.0) {
        tolerance = precision.coordinateErrorBound;
        toleranceSource = "stl_input_precision_estimate";
    } else {
        tolerance = std::ldexp(coordinateScale, -24);
        toleranceSource = "legacy_geometry_scale_fallback";
    }
    if (!std::isfinite(tolerance) || tolerance <= 0.0)
        throw std::invalid_argument("Derived T-junction containment tolerance must be positive and finite");

    const double mainRadius = contract.mainDiameter * 0.5;
    const double branchRadius = contract.branchDiameter * 0.5;
    const std::array<const char*, 11> labels{{
        "vertex_0", "vertex_1", "vertex_2", "vertex_3",
        "edge_01", "edge_02", "edge_03", "edge_12", "edge_13", "edge_23",
        "centroid"}};
    constexpr std::array<std::array<int, 2>, 6> edges{{
        {{0,1}}, {{0,2}}, {{0,3}}, {{1,2}}, {{1,3}}, {{2,3}}}};
    TjunctionContainmentResult result;
    result.tolerance = tolerance;
    result.toleranceSource = toleranceSource;
    for (const GmshElement& element : mesh.elements) {
        if (element.entityDimension != 3) continue;
        if (element.type != 4 || element.nodeTags.size() != 4)
            throw std::runtime_error("OECD/NEA containment validation requires TETRA_4 volume elements");
        std::array<std::array<double, 3>, 4> points{};
        for (std::size_t i = 0; i < 4; ++i) {
            const auto node = mesh.nodeTagToIndex.find(element.nodeTags[i]);
            if (node == mesh.nodeTagToIndex.end())
                throw std::runtime_error("TETRA_4 references a node missing from the native mesh index");
            points[i] = mesh.nodes[node->second].coordinates;
        }
        std::array<std::array<double, 3>, 11> samples{};
        for (std::size_t i = 0; i < 4; ++i) samples[i] = points[i];
        for (std::size_t i = 0; i < edges.size(); ++i)
            for (std::size_t axis = 0; axis < 3; ++axis)
                samples[4 + i][axis] =
                    (points[edges[i][0]][axis] + points[edges[i][1]][axis]) * 0.5;
        for (std::size_t axis = 0; axis < 3; ++axis)
            samples[10][axis] =
                (points[0][axis] + points[1][axis] + points[2][axis] + points[3][axis]) * 0.25;

        for (std::size_t i = 0; i < samples.size(); ++i) {
            const auto& point = samples[i];
            const double mainAxial = std::max({
                -contract.mainInletLength - tolerance - point[0], 0.0,
                point[0] - (contract.mainOutletLength + tolerance)});
            const double mainRadial = std::max(
                0.0, std::hypot(point[1], point[2]) - (mainRadius + tolerance));
            const double branchAxial = std::max({
                -tolerance - point[2], 0.0, point[2] - (contract.branchInletLength + tolerance)});
            const double branchRadial = std::max(
                0.0, std::hypot(point[0], point[1]) - (branchRadius + tolerance));
            const bool inMain = mainAxial == 0.0 && mainRadial == 0.0;
            const bool inBranch = branchAxial == 0.0 && branchRadial == 0.0;
            if (!inMain && !inBranch) {
                std::ostringstream message;
                message << std::setprecision(12)
                        << "Tetrahedron " << element.tag << " sample " << labels[i]
                        << " at (" << point[0] << ", " << point[1] << ", " << point[2]
                        << ") is outside the OECD/NEA Boolean-union fluid domain; "
                        << "main_axial_excess=" << mainAxial
                        << ", main_radial_excess=" << mainRadial
                        << ", branch_axial_excess=" << branchAxial
                        << ", branch_radial_excess=" << branchRadial
                        << ", tolerance=" << tolerance
                        << ", tolerance_source=" << toleranceSource
                        << ", input_precision_source=" << precision.source;
                throw std::runtime_error(message.str());
            }
            ++result.sampleCount;
        }
        ++result.tetrahedronCount;
    }
    if (result.tetrahedronCount == 0)
        throw std::runtime_error("OECD/NEA containment validation found no TETRA_4 elements");
    return result;
}

} // namespace
TjunctionContainmentValidator::TjunctionContainmentValidator(TjunctionContainmentOptions options)
    : options_(std::move(options)) {}
NativeMeshValidationResult TjunctionContainmentValidator::Validate(
    const GmshMesh& mesh, const InputPrecisionMetadata& precision) const
{
    if (options_.geometryId.empty()) throw std::invalid_argument("T-junction geometry identity must not be empty");
    const TjunctionContainmentResult containment = ValidateTjunctionContainment(mesh, options_, precision);
    NativeMeshValidationResult result;
    result.validatorId = "geometry.circular_t_junction.boolean_union_containment";
    result.status = "PASS";
    result.message = std::to_string(containment.sampleCount) + " tetrahedron samples are inside the analytic Boolean-union domain."; 
    result.eventStage = "geometry_containment_validated";
    result.evidence = {
        {"checked_tetrahedra", containment.tetrahedronCount}, {"checked_samples", containment.sampleCount},
        {"containment_tolerance_m", containment.tolerance}, {"containment_tolerance_source", containment.toleranceSource},
        {"input_precision_tolerance_m", precision.coordinateErrorBound}, {"input_precision_source", precision.source}
    };
    result.legacyReportKey = "geometry_validation";
    result.legacyReport = {
        {"status", "PASS"}, {"geometry", options_.geometryId}, {"validator_id", result.validatorId},
        {"checked_tetrahedra", containment.tetrahedronCount}, {"checked_samples", containment.sampleCount},
        {"containment_tolerance_m", containment.tolerance}, {"containment_tolerance_source", containment.toleranceSource},
        {"input_precision_tolerance_m", precision.coordinateErrorBound}, {"input_precision_source", precision.source}
    };
    return result;
}
} // namespace ONEFLOW
