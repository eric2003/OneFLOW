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

#include <atomic>
#include <chrono>
#include <cstdlib>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <random>
#include <stdexcept>
#include <system_error>
#include <string>

namespace
{
class TemporaryDirectory
{
public:
    TemporaryDirectory()
    {
        static std::atomic<unsigned long long> sequence{0};
        std::random_device random;
        const auto root = std::filesystem::temp_directory_path();
        for (unsigned int attempt = 0; attempt < 128; ++attempt)
        {
            const auto stamp = std::chrono::steady_clock::now()
                .time_since_epoch().count();
            const auto token =
                (static_cast<unsigned long long>(random()) << 32) ^
                static_cast<unsigned long long>(random()) ^
                sequence.fetch_add(1, std::memory_order_relaxed) ^
                static_cast<unsigned long long>(stamp);
            const auto candidate = root /
                ("oneflow-gmsh-msh-converter-" + std::to_string(token));
            std::error_code error;
            if (std::filesystem::create_directory(candidate, error))
            {
                path_ = candidate;
                return;
            }
            if (error && error != std::errc::file_exists)
                throw std::filesystem::filesystem_error(
                    "Cannot create Gmsh converter test directory",
                    candidate, error);
        }
        throw std::runtime_error(
            "Could not allocate a unique Gmsh converter test directory");
    }

    TemporaryDirectory(const TemporaryDirectory&) = delete;
    TemporaryDirectory& operator=(const TemporaryDirectory&) = delete;

    ~TemporaryDirectory()
    {
        if (path_.empty()) return;
        std::error_code error;
        std::filesystem::remove_all(path_, error);
        if (error)
            std::cerr << "Failed to clean up owned Gmsh converter test directory '"
                      << path_.string() << "': " << error.message() << '\n';
    }

    const std::filesystem::path& Path() const noexcept { return path_; }

private:
    std::filesystem::path path_;
};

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
    const TemporaryDirectory directory;
    const auto destination = directory.Path() / "existing.msh";
    {
        std::ofstream output(destination);
        output << "keep";
    }
    std::string errorMessage;
    try
    {
        ONEFLOW::ConvertGmshMshFile(
            "missing-gmsh-executable", TwoQuadsFixture(), destination,
            ONEFLOW::GmshMshFormat::Msh22);
        FAIL() << "Expected conversion to reject an existing destination";
    }
    catch (const std::runtime_error& error)
    {
        errorMessage = error.what();
    }

    EXPECT_NE(
        errorMessage.find("destination already exists"),
        std::string::npos)
        << "Unexpected failure reason: " << errorMessage;

    std::ifstream input(destination, std::ios::binary);
    ASSERT_TRUE(input) << "Existing destination disappeared";
    const std::string content{
        std::istreambuf_iterator<char>(input),
        std::istreambuf_iterator<char>()
    };
    EXPECT_EQ(content, "keep");

    std::size_t entryCount = 0;
    for (const auto& entry : std::filesystem::directory_iterator(directory.Path()))
    {
        (void)entry;
        ++entryCount;
    }
    EXPECT_EQ(entryCount, 1u)
        << "Rejected conversion must not leave temporary output files";
}

TEST(GmshMshConverterTest, ReportsUnavailableGmshExecutable)
{
    const TemporaryDirectory directory;
    EXPECT_THROW(
        ONEFLOW::ConvertGmshMshFile(
            "oneflow-gmsh-executable-that-does-not-exist",
            TwoQuadsFixture(), directory.Path() / "converted.msh",
            ONEFLOW::GmshMshFormat::Msh22),
        std::runtime_error);
    EXPECT_FALSE(std::filesystem::exists(directory.Path() / "converted.msh"));
    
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

    const TemporaryDirectory directory;
    const auto msh22 = directory.Path() / "converted-22.msh";
    const auto roundTrip41 = directory.Path() / "round-trip-41.msh";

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

    
}
}
