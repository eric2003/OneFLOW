#pragma once
#include <nlohmann/json.hpp>
#include <string>
namespace ONEFLOW {
struct GmshMesh;
struct InputPrecisionMetadata { double coordinateErrorBound{0.0}; std::string source; };
struct NativeMeshValidationResult {
    std::string validatorId;
    std::string status{"PASS"};
    std::string message;
    nlohmann::json evidence{nlohmann::json::object()};
    std::string legacyReportKey;
    nlohmann::json legacyReport{nlohmann::json::object()};
    std::string eventStage;
};
class INativeMeshValidator {
public:
    virtual ~INativeMeshValidator() = default;
    virtual NativeMeshValidationResult Validate(const GmshMesh&, const InputPrecisionMetadata&) const = 0;
};
} // namespace ONEFLOW
