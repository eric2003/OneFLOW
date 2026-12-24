#include <gtest/gtest.h>
#include <cmath>
#include "GmshMeshReader.h"
#include <stdexcept>
#include <string>
#include <vector>
#include <fstream>
#include <iterator>
#include <sstream>
namespace {
const std::string mesh22=R"MSH($MeshFormat
2.2 0 8
$EndMeshFormat
$PhysicalNames
2
2 1 "wall"
2 2 "main_inflow"
$EndPhysicalNames
$Nodes
4
10 0 0 0
20 1 0 0
30 0 1 0
40 1 1 0
$EndNodes
$Elements
2
1 2 2 1 10 10 20 30
2 2 2 2 20 20 40 30
$EndElements
)MSH";
const std::string msh41PhysicalGroups=R"MSH($MeshFormat
4.1 0 8
$EndMeshFormat
$PhysicalNames
2
2 1 "wall"
2 2 "main_left"
$EndPhysicalNames
$Entities
0 0 2 0
1 0 0 0 1 1 0 1 1 0
2 0 0 0 1 1 0 1 2 0
$EndEntities
$Nodes
2 4 10 40
2 1 0 3
10 20 30
0 0 0
1 0 0
0 1 0
2 2 0 1
40
0 0 1
$EndNodes
$Elements
2 2 1 2
2 1 2 1
1 10 20 30
2 2 2 1
2 10 30 40
$EndElements
)MSH";
const std::string mesh=R"MSH($MeshFormat
4.1 0 8
$EndMeshFormat
$Nodes
4 4 10 40
0 1 0 1
10
0 0 0
0 2 0 1
20
1 0 0
0 3 0 1
30
1 1 0
0 4 0 1
40
0 1 0
$EndNodes
$Elements
5 6 1 6
1 1 1 1
1 10 20
1 2 1 1
2 20 30
1 3 1 1
3 30 40
1 4 1 1
4 40 10
2 1 2 2
5 10 20 30
6 10 30 40
$EndElements
)MSH";
}
TEST(GmshMeshReaderTest, ReadsMsh41PhysicalSurfaceAssociations) {
    const auto parsed = ONEFLOW::ReadGmsh41AsciiMesh(msh41PhysicalGroups);
    ASSERT_EQ(parsed.version, "4.1");
    ASSERT_EQ(parsed.physicalNames.size(), 2u);
    EXPECT_EQ(parsed.physicalNames.at({2, 1}), "wall");
    EXPECT_EQ(parsed.physicalNames.at({2, 2}), "main_left");
    EXPECT_EQ(parsed.entityPhysicalTags.at({2, 1}), (std::vector<long long>{1}));
    EXPECT_EQ(parsed.entityPhysicalTags.at({2, 2}), (std::vector<long long>{2}));
    ASSERT_EQ(parsed.elements.size(), 2u);
    EXPECT_EQ(parsed.elements[0].entityDimension, 2);
    EXPECT_EQ(parsed.elements[0].entityTag, 1);
    EXPECT_EQ(parsed.elements[1].entityTag, 2);
}

TEST(GmshMeshReaderTest, ReadsCoordinatesEntityAndOrderedConnectivity) {
 auto m=ONEFLOW::ReadGmsh41AsciiMesh(mesh);ASSERT_EQ(m.nodes.size(),4u);ASSERT_EQ(m.elements.size(),6u);
 EXPECT_EQ(m.nodes[0].tag,10);EXPECT_DOUBLE_EQ(m.nodes[2].coordinates[1],1.0);
 EXPECT_EQ(m.elements[4].tag,5);EXPECT_EQ(m.elements[4].type,2);EXPECT_EQ(m.elements[4].entityDimension,2);
 EXPECT_EQ(m.elements[4].nodeTags,(std::vector<long long>{10,20,30}));
}
TEST(GmshMeshReaderTest, RejectsDuplicateNodeTags) {
 auto bad=mesh;auto p=bad.find("20\n1 0 0");ASSERT_NE(p,std::string::npos);bad.replace(p,8,"10\n1 0 0");
 EXPECT_THROW(ONEFLOW::ReadGmsh41AsciiMesh(bad),std::runtime_error);
}
TEST(GmshMeshReaderTest, RejectsUnknownNodeReferences) {
 auto bad=mesh;auto p=bad.find("5 10 20 30");ASSERT_NE(p,std::string::npos);bad.replace(p,10,"5 10 20 999");
 EXPECT_THROW(ONEFLOW::ReadGmsh41AsciiMesh(bad),std::runtime_error);
}
TEST(GmshMeshReaderTest, RejectsUnsupportedElementTypes) {
 auto bad=mesh;auto p=bad.find("2 1 2 2");ASSERT_NE(p,std::string::npos);bad.replace(p,7,"2 1 99 2");
 EXPECT_THROW(ONEFLOW::ReadGmsh41AsciiMesh(bad),std::runtime_error);
}

TEST(GmshMeshReaderTest, ValidatesBoundaryForArbitraryTetrahedralCellCounts) {
    ONEFLOW::GmshMesh mesh;
    const std::vector<std::array<long long, 3>> coordinates = {
        {{0, 0, 0}}, {{1, 0, 0}}, {{0, 1, 0}},
        {{0, 0, 1}}, {{0, 0, -1}}
    };
    for (std::size_t i = 0; i < coordinates.size(); ++i) {
        ONEFLOW::GmshNode node;
        node.tag = static_cast<long long>(i + 1);
        node.coordinates = {{
            static_cast<double>(coordinates[i][0]),
            static_cast<double>(coordinates[i][1]),
            static_cast<double>(coordinates[i][2])
        }};
        mesh.nodeTagToIndex.emplace(node.tag, mesh.nodes.size());
        mesh.nodes.push_back(node);
    }
    auto add = [&mesh](int dimension, int type, std::initializer_list<long long> nodes) {
        ONEFLOW::GmshElement element;
        element.entityDimension = dimension;
        element.type = type;
        element.nodeTags.assign(nodes.begin(), nodes.end());
        mesh.elements.push_back(std::move(element));
    };
    add(3, 4, {1, 2, 3, 4});
    add(3, 4, {1, 3, 2, 5});
    add(2, 2, {1, 2, 4});
    add(2, 2, {2, 3, 4});
    add(2, 2, {1, 3, 4});
    add(2, 2, {1, 2, 5});
    add(2, 2, {2, 3, 5});
    add(2, 2, {1, 3, 5});

    const auto report = ONEFLOW::ValidateGmshTetrahedralTopology(mesh);
    EXPECT_EQ(report.tetrahedronCount, 2u);
    EXPECT_EQ(report.boundaryFaceCount, 6u);
    EXPECT_EQ(report.internalFaceCount, 1u);
    EXPECT_EQ(report.surfaceTriangleCount, 6u);
}

TEST(GmshMeshReaderTest, RejectsSurfaceTrianglesThatDoNotMatchTetrahedralFaces) {
    ONEFLOW::GmshMesh mesh;
    auto add = [&mesh](int dimension, int type, std::initializer_list<long long> nodes) {
        ONEFLOW::GmshElement element;
        element.entityDimension = dimension;
        element.type = type;
        element.nodeTags.assign(nodes.begin(), nodes.end());
        mesh.elements.push_back(std::move(element));
    };
    add(3, 4, {1, 2, 3, 4});
    add(3, 4, {1, 3, 2, 5});
    add(2, 2, {2, 4, 5});
    add(2, 2, {2, 3, 4});
    add(2, 2, {1, 3, 4});
    add(2, 2, {1, 2, 5});
    add(2, 2, {2, 3, 5});
    add(2, 2, {1, 3, 5});
    EXPECT_THROW(
        ONEFLOW::ValidateGmshTetrahedralTopology(mesh),
        std::runtime_error);
}


TEST(GmshMeshReaderTest, ReportsUnitMeanRatioForRegularTetrahedron) {
    ONEFLOW::GmshMesh mesh;
    const double root3 = std::sqrt(3.0);
    const double rootTwoThirds = std::sqrt(2.0 / 3.0);
    const std::array<std::array<double, 3>, 4> coordinates{{
        {{0.0, 0.0, 0.0}},
        {{1.0, 0.0, 0.0}},
        {{0.5, root3 / 2.0, 0.0}},
        {{0.5, root3 / 6.0, rootTwoThirds}}
    }};
    for (std::size_t i = 0; i < coordinates.size(); ++i) {
        ONEFLOW::GmshNode node;
        node.tag = static_cast<long long>(i + 1);
        node.coordinates = coordinates[i];
        mesh.nodeTagToIndex.emplace(node.tag, mesh.nodes.size());
        mesh.nodes.push_back(node);
    }
    ONEFLOW::GmshElement tetrahedron;
    tetrahedron.entityDimension = 3;
    tetrahedron.type = 4;
    tetrahedron.nodeTags = {1, 2, 3, 4};
    mesh.elements.push_back(tetrahedron);

    const auto report = ONEFLOW::BuildGmshMeshReadReport(mesh);
    EXPECT_EQ(report.tetrahedronCount, 1u);
    EXPECT_EQ(report.degenerateTetrahedronCount, 0u);
    EXPECT_NEAR(report.minimumTetrahedronVolume, std::sqrt(2.0) / 12.0, 1.0e-12);
    EXPECT_NEAR(report.maximumTetrahedronVolume, std::sqrt(2.0) / 12.0, 1.0e-12);
    EXPECT_NEAR(report.minimumTetrahedronMeanRatio, 1.0, 1.0e-12);
    EXPECT_NEAR(report.maximumTetrahedronMeanRatio, 1.0, 1.0e-12);

    const std::string json = ONEFLOW::GmshMeshReadReportToJson(report);
    EXPECT_NE(json.find("\"tetra_4_geometry\""), std::string::npos);
    EXPECT_NE(json.find("\"minimum_mean_ratio\""), std::string::npos);
}

TEST(GmshMeshReaderTest, ReportsDegenerateTetrahedronWithoutHidingItsQuality) {
    ONEFLOW::GmshMesh mesh;
    const std::array<std::array<double, 3>, 4> coordinates{{
        {{0.0, 0.0, 0.0}},
        {{1.0, 0.0, 0.0}},
        {{0.0, 1.0, 0.0}},
        {{1.0, 1.0, 0.0}}
    }};
    for (std::size_t i = 0; i < coordinates.size(); ++i) {
        ONEFLOW::GmshNode node;
        node.tag = static_cast<long long>(i + 1);
        node.coordinates = coordinates[i];
        mesh.nodeTagToIndex.emplace(node.tag, mesh.nodes.size());
        mesh.nodes.push_back(node);
    }
    ONEFLOW::GmshElement tetrahedron;
    tetrahedron.entityDimension = 3;
    tetrahedron.type = 4;
    tetrahedron.nodeTags = {1, 2, 3, 4};
    mesh.elements.push_back(tetrahedron);

    const auto report = ONEFLOW::BuildGmshMeshReadReport(mesh);
    EXPECT_EQ(report.tetrahedronCount, 1u);
    EXPECT_EQ(report.degenerateTetrahedronCount, 1u);
    EXPECT_DOUBLE_EQ(report.minimumTetrahedronVolume, 0.0);
    EXPECT_DOUBLE_EQ(report.maximumTetrahedronVolume, 0.0);
    EXPECT_DOUBLE_EQ(report.minimumTetrahedronMeanRatio, 0.0);
    EXPECT_DOUBLE_EQ(report.maximumTetrahedronMeanRatio, 0.0);
}

TEST(GmshMeshReaderTest, ReadsBundledSquareMshFileAndBuildsDiagnosticReport) {
    const std::string path =
        std::string(ONEFLOW_SOURCE_DIR) + "/grid/conversion/gmsh_to_cgns/grid/square.msh";
    std::ifstream input(path);
    ASSERT_TRUE(input.good()) << path;
    const std::string content{
        std::istreambuf_iterator<char>(input),
        std::istreambuf_iterator<char>()
    };
    const auto mesh = ONEFLOW::ReadGmsh41AsciiMesh(content);
    ASSERT_EQ(mesh.nodes.size(), 4u);
    ASSERT_EQ(mesh.elements.size(), 6u);
    ASSERT_EQ(mesh.nodeTagToIndex.size(), 4u);
    EXPECT_EQ(mesh.nodeTagToIndex.at(10), 0u);
    EXPECT_EQ(mesh.nodeTagToIndex.at(40), 3u);
    EXPECT_EQ(mesh.nodes.at(mesh.nodeTagToIndex.at(30)).tag, 30);

    const auto report = ONEFLOW::BuildGmshMeshReadReport(mesh);
    EXPECT_EQ(report.nodeCount, 4u);
    EXPECT_EQ(report.elementCount, 6u);
    EXPECT_EQ(report.elementTypeCounts.at(1), 4u);
    EXPECT_EQ(report.elementTypeCounts.at(2), 2u);
    EXPECT_EQ(report.triangleCount, 2u);
    EXPECT_EQ(report.degenerateTriangleCount, 0u);
    EXPECT_EQ(report.positiveXYTriangleCount, 2u);
    EXPECT_DOUBLE_EQ(report.minimumCoordinates[0], 0.0);
    EXPECT_DOUBLE_EQ(report.maximumCoordinates[0], 1.0);
    EXPECT_DOUBLE_EQ(report.minimumCoordinates[1], 0.0);
    EXPECT_DOUBLE_EQ(report.maximumCoordinates[1], 1.0);
    EXPECT_DOUBLE_EQ(report.minimumTriangleArea, 0.5);
    EXPECT_DOUBLE_EQ(report.maximumTriangleArea, 0.5);
    EXPECT_EQ(report.tetrahedronCount, 0u);
    EXPECT_EQ(report.degenerateTetrahedronCount, 0u);

    const std::string json = ONEFLOW::GmshMeshReadReportToJson(report);
    EXPECT_NE(json.find("\"status\": \"READ_SUCCESS\""), std::string::npos);
    EXPECT_NE(json.find("\"physical_groups\": \"PARSED\""), std::string::npos);
    EXPECT_NE(json.find("\"physical_group_count\": 5"), std::string::npos);
    ASSERT_EQ(mesh.physicalNames.size(), 5u);
    EXPECT_EQ(mesh.physicalNames.at({1, 1}), "inflow");
    EXPECT_EQ(mesh.physicalNames.at({1, 2}), "outflow");
    EXPECT_EQ(mesh.physicalNames.at({1, 3}), "symmetry");
    EXPECT_EQ(mesh.physicalNames.at({1, 4}), "farfield");
    EXPECT_EQ(mesh.physicalNames.at({2, 5}), "fluid_domain");
    ASSERT_EQ(mesh.entityPhysicalTags.size(), 9u);
    EXPECT_EQ(mesh.entityPhysicalTags.at({1, 1}), (std::vector<long long>{3}));
    EXPECT_EQ(mesh.entityPhysicalTags.at({1, 2}), (std::vector<long long>{2}));
    EXPECT_EQ(mesh.entityPhysicalTags.at({1, 3}), (std::vector<long long>{4}));
    EXPECT_EQ(mesh.entityPhysicalTags.at({1, 4}), (std::vector<long long>{1}));
    EXPECT_EQ(mesh.entityPhysicalTags.at({2, 1}), (std::vector<long long>{5}));
    const std::string markdown = GmshMeshReportToMarkdown(mesh, "square.cgns");
    EXPECT_NE(markdown.find("## Overall Summary"), std::string::npos);
    EXPECT_NE(markdown.find("## Geometric Entities"), std::string::npos);
    EXPECT_NE(markdown.find("inflow"), std::string::npos);
    EXPECT_NE(markdown.find("4 nodes, 6 elements"), std::string::npos);
}

TEST(GmshMeshReaderTest, ReadsTwoQuadRouteFixtureAndPreservesInternalInterfaceSemantics) {
    const std::string path =
        std::string(ONEFLOW_SOURCE_DIR) + "/grid/conversion/gmsh_to_cgns/grid/two_quads.msh";
    std::ifstream input(path);
    ASSERT_TRUE(input.good()) << path;
    const std::string content{
        std::istreambuf_iterator<char>(input),
        std::istreambuf_iterator<char>()
    };

    const auto mesh = ONEFLOW::ReadGmsh41AsciiMesh(content);
    ASSERT_EQ(mesh.nodes.size(), 6u);
    ASSERT_EQ(mesh.elements.size(), 9u);
    ASSERT_EQ(mesh.physicalNames.size(), 5u);
    EXPECT_EQ(mesh.physicalNames.at({1, 1}), "inflow");
    EXPECT_EQ(mesh.physicalNames.at({1, 2}), "outflow");
    EXPECT_EQ(mesh.physicalNames.at({1, 3}), "symmetry");
    EXPECT_EQ(mesh.physicalNames.at({1, 4}), "farfield");
    EXPECT_EQ(mesh.physicalNames.at({2, 5}), "fluid_domain");

    const auto report = ONEFLOW::BuildGmshMeshReadReport(mesh);
    EXPECT_EQ(report.nodeCount, 6u);
    EXPECT_EQ(report.elementCount, 9u);
    EXPECT_EQ(report.elementTypeCounts.at(1), 7u);
    EXPECT_EQ(report.elementTypeCounts.at(3), 2u);

    ASSERT_EQ(mesh.entityPhysicalTags.size(), 15u);
    EXPECT_EQ(mesh.entityPhysicalTags.at({1, 1}), (std::vector<long long>{1}));
    EXPECT_EQ(mesh.entityPhysicalTags.at({1, 2}), (std::vector<long long>{3}));
    EXPECT_TRUE(mesh.entityPhysicalTags.at({1, 3}).empty());
    EXPECT_EQ(mesh.entityPhysicalTags.at({1, 4}), (std::vector<long long>{3}));
    EXPECT_EQ(mesh.entityPhysicalTags.at({1, 5}), (std::vector<long long>{2}));
    EXPECT_EQ(mesh.entityPhysicalTags.at({1, 6}), (std::vector<long long>{4}));
    EXPECT_EQ(mesh.entityPhysicalTags.at({1, 7}), (std::vector<long long>{4}));
    EXPECT_EQ(mesh.entityPhysicalTags.at({2, 1}), (std::vector<long long>{5}));
    EXPECT_EQ(mesh.entityPhysicalTags.at({2, 2}), (std::vector<long long>{5}));

    std::size_t quadCells = 0;
    std::size_t lineElements = 0;
    for (const auto& element : mesh.elements) {
        if (element.entityDimension == 2 && element.type == 3) {
            ++quadCells;
            EXPECT_EQ(element.nodeTags.size(), 4u);
        }
        if (element.entityDimension == 1 && element.type == 1) {
            ++lineElements;
            EXPECT_EQ(element.nodeTags.size(), 2u);
        }
    }
    EXPECT_EQ(quadCells, 2u);
    EXPECT_EQ(lineElements, 7u);
}

TEST(GmshMeshReaderTest, ReadsMsh22AsciiPhysicalSurfaceGroups) {
    const auto parsed = ONEFLOW::ReadGmsh22AsciiMesh(mesh22);
    ASSERT_EQ(parsed.version, "2.2");
    ASSERT_EQ(parsed.nodes.size(), 4u);
    ASSERT_EQ(parsed.elements.size(), 2u);
    EXPECT_EQ(parsed.physicalNames.at({2, 1}), "wall");
    EXPECT_EQ(parsed.physicalNames.at({2, 2}), "main_inflow");
    EXPECT_EQ(parsed.entityPhysicalTags.at({2, 10}), (std::vector<long long>{1}));
    EXPECT_EQ(parsed.entityPhysicalTags.at({2, 20}), (std::vector<long long>{2}));
    EXPECT_EQ(parsed.elements[0].nodeTags, (std::vector<long long>{10, 20, 30}));
}
TEST(GmshMeshReaderTest, RejectsBinaryOrUnsupportedMsh22Format) {
    auto bad = mesh22;
    const auto marker = bad.find("2.2 0 8");
    ASSERT_NE(marker, std::string::npos);
    bad.replace(marker, 7, "2.2 1 8");
    EXPECT_THROW(ONEFLOW::ReadGmsh22AsciiMesh(bad), std::runtime_error);
}
TEST(GmshMeshReaderTest, RejectsMsh22ElementsWithUnknownNodes) {
    auto bad = mesh22;
    const auto marker = bad.find("10 20 30");
    ASSERT_NE(marker, std::string::npos);
    bad.replace(marker, 8, "10 20 99");
    EXPECT_THROW(ONEFLOW::ReadGmsh22AsciiMesh(bad), std::runtime_error);
}

TEST(GmshMeshReaderTest, DispatchesSupportedAsciiVersionsFromMeshFormat) {
    const auto parsed41 = ONEFLOW::ReadGmshAsciiMesh(msh41PhysicalGroups);
    EXPECT_EQ(parsed41.version, "4.1");
    EXPECT_EQ(parsed41.nodes.size(), 4u);
    EXPECT_EQ(parsed41.elements.size(), 2u);

    const auto parsed22 = ONEFLOW::ReadGmshAsciiMesh(mesh22);
    EXPECT_EQ(parsed22.version, "2.2");
    EXPECT_EQ(parsed22.nodes.size(), 4u);
    EXPECT_EQ(parsed22.elements.size(), 2u);
}

TEST(GmshMeshReaderTest, RejectsBinaryAndUnsupportedVersionsInAutoDispatch) {
    auto binary = msh41PhysicalGroups;
    const auto binaryMarker = binary.find("4.1 0 8");
    ASSERT_NE(binaryMarker, std::string::npos);
    binary.replace(binaryMarker, 7, "4.1 1 8");
    EXPECT_THROW(ONEFLOW::ReadGmshAsciiMesh(binary), std::runtime_error);

    auto unsupported = msh41PhysicalGroups;
    const auto versionMarker = unsupported.find("4.1 0 8");
    ASSERT_NE(versionMarker, std::string::npos);
    unsupported.replace(versionMarker, 7, "4.2 0 8");
    EXPECT_THROW(ONEFLOW::ReadGmshAsciiMesh(unsupported), std::runtime_error);
}
