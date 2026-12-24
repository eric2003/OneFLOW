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
#include "GmshMshConverter.h"

#include <gtest/gtest.h>

#include <cstdlib>
#include <filesystem>
#include <fstream>
#include <stdexcept>
#include <string>

namespace
{
std::filesystem::path MakeTemporaryDirectory()
{
    static unsigned int sequence = 0;
    const auto path = std::filesystem::temp_directory_path() /
        ("oneflow-gmsh-msh-converter-" + std::to_string(++sequence));
    std::filesystem::remove_all(path);
    std::filesystem::create_directories(path);
    return path;
}

std::filesystem::path TwoQuadsFixture()
{
    return std::filesystem::path(ONEFLOW_SOURCE_DIR) /
        "grid" / "conversion" / "gmsh_to_cgns" / "grid" / "two_quads.msh";
}

TEST(GmshMshConverterTest, RejectsEmptyExecutableAndInvalidPaths)
{
    EXPECT_THROW(
        ONEFLOW::ConvertGmshMshFile(
            "", TwoQuadsFixture(), "unused.msh", ONEFLOW::GmshMshFormat::Msh22),
        std::invalid_argument);
    EXPECT_THROW(
        ONEFLOW::ConvertGmshMshFile(
            "gmsh", {}, "unused.msh", ONEFLOW::GmshMshFormat::Msh22),
        std::invalid_argument);
}

TEST(GmshMshConverterTest, DoesNotOverwriteExistingDestination)
{
    const auto directory = MakeTemporaryDirectory();
    const auto destination = directory / "existing.msh";
    {
        std::ofstream output(destination);
        output << "keep";
    }
    EXPECT_THROW(
        ONEFLOW::ConvertGmshMshFile(
            "missing-gmsh-executable", TwoQuadsFixture(), destination,
            ONEFLOW::GmshMshFormat::Msh22),
        std::runtime_error);
    std::ifstream input(destination);
    std::string content;
    input >> content;
    EXPECT_EQ(content, "keep");
    std::filesystem::remove_all(directory);
}

TEST(GmshMshConverterTest, ReportsUnavailableGmshExecutable)
{
    const auto directory = MakeTemporaryDirectory();
    EXPECT_THROW(
        ONEFLOW::ConvertGmshMshFile(
            "oneflow-gmsh-executable-that-does-not-exist",
            TwoQuadsFixture(), directory / "converted.msh",
            ONEFLOW::GmshMshFormat::Msh22),
        std::runtime_error);
    EXPECT_FALSE(std::filesystem::exists(directory / "converted.msh"));
    std::filesystem::remove_all(directory);
}

TEST(GmshMshConverterTest, ConvertsBothSupportedVersionsAndPreservesMeshSemantics)
{
    const char* configuredExecutable = std::getenv("GMSH_EXECUTABLE");
    std::string executable = configuredExecutable == nullptr ? "" : configuredExecutable;
#ifdef ONEFLOW_GMSH_EXECUTABLE
    if ( executable.empty() ) executable = ONEFLOW_GMSH_EXECUTABLE;
#endif
    if ( executable.empty() )
        GTEST_SKIP() << "Gmsh was not found; set GMSH_EXECUTABLE to enable the CLI integration test.";

    const auto directory = MakeTemporaryDirectory();
    const auto msh22 = directory / "converted-22.msh";
    const auto roundTrip41 = directory / "round-trip-41.msh";

    const auto to22 = ONEFLOW::ConvertGmshMshFile(
        executable, TwoQuadsFixture(), msh22, ONEFLOW::GmshMshFormat::Msh22);
    EXPECT_EQ(to22.sourceFormat, ONEFLOW::GmshMshFormat::Msh41);
    EXPECT_EQ(to22.convertedMesh.version, "2.2");
    EXPECT_EQ(to22.sourceMesh.nodeCount, to22.convertedMesh.nodeCount);
    EXPECT_EQ(to22.sourceMesh.elementCount, to22.convertedMesh.elementCount);

    const auto to41 = ONEFLOW::ConvertGmshMshFile(
        executable, msh22, roundTrip41, ONEFLOW::GmshMshFormat::Msh41);
    EXPECT_EQ(to41.sourceFormat, ONEFLOW::GmshMshFormat::Msh22);
    EXPECT_EQ(to41.convertedMesh.version, "4.1");
    EXPECT_EQ(to41.sourceMesh.nodeCount, to41.convertedMesh.nodeCount);
    EXPECT_EQ(to41.sourceMesh.elementCount, to41.convertedMesh.elementCount);

    std::filesystem::remove_all(directory);
}
}
