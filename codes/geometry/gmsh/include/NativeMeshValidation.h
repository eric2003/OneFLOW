#pragma once
#include <nlohmann/json.hpp>
#include <stdexcept>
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
// Enforces the common result contract before the volume pipeline can succeed.
// WARN is non-blocking; FAIL and unknown states are never silently accepted.
inline void ValidateNativeMeshValidationResult(const NativeMeshValidationResult& result)
{
    if (result.validatorId.empty())
        throw std::invalid_argument("Native mesh validator returned an empty validator ID");
    if (result.status != "PASS" && result.status != "WARN" && result.status != "FAIL")
        throw std::invalid_argument("Native mesh validator returned an unsupported status: " + result.status);
    if (!result.evidence.is_object())
        throw std::invalid_argument("Native mesh validator evidence must be a JSON object");
    if (!result.legacyReportKey.empty() && !result.legacyReport.is_object())
        throw std::invalid_argument("Native mesh validator legacy report must be a JSON object");
    if (result.status == "FAIL") {
        const std::string detail = result.message.empty() ? "no failure message supplied" : result.message;
        throw std::runtime_error("Native mesh validator '" + result.validatorId + "' failed: " + detail);
    }
}

class INativeMeshValidator {
public:
    virtual ~INativeMeshValidator() = default;
    virtual NativeMeshValidationResult Validate(const GmshMesh&, const InputPrecisionMetadata&) const = 0;
};
} // namespace ONEFLOW
