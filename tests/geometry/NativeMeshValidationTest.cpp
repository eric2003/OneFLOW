#include "NativeMeshValidation.h"

#include <gtest/gtest.h>

#include <stdexcept>

namespace {
ONEFLOW::NativeMeshValidationResult MakeResult(const std::string& status)
{
    ONEFLOW::NativeMeshValidationResult result;
    result.validatorId = "test.validator";
    result.status = status;
    result.message = "test detail";
    result.evidence = {{"sample_count", 3}};
    return result;
}
}

TEST(NativeMeshValidationTest, AcceptsPass)
{
    EXPECT_NO_THROW(ONEFLOW::ValidateNativeMeshValidationResult(MakeResult("PASS")));
}

TEST(NativeMeshValidationTest, AcceptsWarningAsNonBlocking)
{
    EXPECT_NO_THROW(ONEFLOW::ValidateNativeMeshValidationResult(MakeResult("WARN")));
}

TEST(NativeMeshValidationTest, RejectsFail)
{
    EXPECT_THROW(ONEFLOW::ValidateNativeMeshValidationResult(MakeResult("FAIL")), std::runtime_error);
}

TEST(NativeMeshValidationTest, RejectsUnknownStatus)
{
    EXPECT_THROW(ONEFLOW::ValidateNativeMeshValidationResult(MakeResult("SKIPPED")), std::invalid_argument);
}

TEST(NativeMeshValidationTest, RejectsMissingValidatorId)
{
    auto result = MakeResult("PASS");
    result.validatorId.clear();
    EXPECT_THROW(ONEFLOW::ValidateNativeMeshValidationResult(result), std::invalid_argument);
}

TEST(NativeMeshValidationTest, RejectsNonObjectEvidence)
{
    auto result = MakeResult("PASS");
    result.evidence = nullptr;
    EXPECT_THROW(ONEFLOW::ValidateNativeMeshValidationResult(result), std::invalid_argument);
}

TEST(NativeMeshValidationTest, RejectsNonObjectLegacyReport)
{
    auto result = MakeResult("PASS");
    result.legacyReportKey = "legacy";
    result.legacyReport = nullptr;
    EXPECT_THROW(ONEFLOW::ValidateNativeMeshValidationResult(result), std::invalid_argument);
}
