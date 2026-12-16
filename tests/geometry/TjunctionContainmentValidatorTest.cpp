#include "TjunctionContainmentValidator.h"
#include "GmshMeshReader.h"
#include <gtest/gtest.h>
#include <cmath>
#include <stdexcept>
namespace {
ONEFLOW::GmshMesh MakeContainedTetrahedron() {
    ONEFLOW::GmshMesh mesh;
    mesh.nodes = {{10, {{0.0, 0.0, 0.0}}}, {20, {{0.1, 0.0, 0.0}}}, {30, {{0.0, 0.1, 0.0}}}, {40, {{0.0, 0.0, 0.1}}}};
    for (std::size_t i=0; i<mesh.nodes.size(); ++i) mesh.nodeTagToIndex.emplace(mesh.nodes[i].tag,i);
    mesh.elements.push_back({1,4,3,1,{10,20,30,40}}); return mesh;
}
ONEFLOW::TjunctionContainmentOptions MakeContract() {
    ONEFLOW::TjunctionContainmentOptions c;
    c.mainDiameter=2.0; c.branchDiameter=2.0; c.mainInletLength=1.0; c.mainOutletLength=1.0; c.branchInletLength=1.0; c.tolerance=1.0e-6; return c;
}
}
TEST(TjunctionContainmentValidatorTest, PreservesContainmentAlgorithmAndReportsEvidence) {
    ONEFLOW::TjunctionContainmentValidator v(MakeContract());
    const auto r=v.Validate(MakeContainedTetrahedron(), {2.0e-8, "stl_float32_half_ulp"});
    EXPECT_EQ(r.validatorId, "geometry.circular_t_junction.boolean_union_containment"); EXPECT_EQ(r.status,"PASS");
    EXPECT_EQ(r.evidence.at("checked_tetrahedra"),1); EXPECT_EQ(r.evidence.at("checked_samples"),11);
    EXPECT_DOUBLE_EQ(r.evidence.at("containment_tolerance_m").get<double>(),1.0e-6); EXPECT_EQ(r.evidence.at("containment_tolerance_source"),"explicit");
    EXPECT_EQ(r.legacyReportKey,"geometry_validation"); EXPECT_EQ(r.legacyReport.at("geometry"),"oecd_nea_vattenfall_t_junction");
}
TEST(TjunctionContainmentValidatorTest, UsesInputPrecisionWhenNoExplicitToleranceExists) {
    auto c=MakeContract(); c.tolerance=0.0; ONEFLOW::TjunctionContainmentValidator v(c);
    const auto r=v.Validate(MakeContainedTetrahedron(), {2.5e-8,"float32_half_ulp"});
    EXPECT_DOUBLE_EQ(r.evidence.at("containment_tolerance_m").get<double>(),2.5e-8); EXPECT_EQ(r.evidence.at("containment_tolerance_source"),"stl_input_precision_estimate");
}
TEST(TjunctionContainmentValidatorTest, KeepsLegacyScaleFallbackWhenPrecisionIsUnavailable) {
    auto c=MakeContract(); c.tolerance=0.0; ONEFLOW::TjunctionContainmentValidator v(c); const auto r=v.Validate(MakeContainedTetrahedron(),{});
    EXPECT_DOUBLE_EQ(r.evidence.at("containment_tolerance_m").get<double>(),std::ldexp(2.0,-24)); EXPECT_EQ(r.evidence.at("containment_tolerance_source"),"legacy_geometry_scale_fallback");
}
TEST(TjunctionContainmentValidatorTest, RejectsInvalidGeometryContract) {
    auto c=MakeContract(); c.branchDiameter=0.0; ONEFLOW::TjunctionContainmentValidator v(c); EXPECT_THROW(v.Validate(MakeContainedTetrahedron(),{}),std::invalid_argument);
}
TEST(TjunctionContainmentValidatorTest, RejectsMeshesWithoutTetrahedra) {
    ONEFLOW::TjunctionContainmentValidator v(MakeContract()); EXPECT_THROW(v.Validate(ONEFLOW::GmshMesh{},{}),std::runtime_error);
}
