#pragma once
#include "NativeMeshValidation.h"
#include <string>
namespace ONEFLOW {
struct TjunctionContainmentOptions {
    double mainDiameter{0.0};
    double branchDiameter{0.0};
    double mainInletLength{0.0};
    double mainOutletLength{0.0};
    double branchInletLength{0.0};
    double tolerance{0.0};
    std::string geometryId{"oecd_nea_vattenfall_t_junction"};
};
class TjunctionContainmentValidator final : public INativeMeshValidator {
public:
    explicit TjunctionContainmentValidator(TjunctionContainmentOptions options);
    NativeMeshValidationResult Validate(const GmshMesh&, const InputPrecisionMetadata&) const override;
private:
    TjunctionContainmentOptions options_;
};
} // namespace ONEFLOW
