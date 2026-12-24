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
#pragma once

#include "GmshMeshReader.h"

#include <filesystem>
#include <string>

namespace ONEFLOW
{
enum class GmshMshFormat
{
    Msh22,
    Msh41
};

struct GmshMshConversionReport
{
    GmshMshFormat sourceFormat{ GmshMshFormat::Msh41 };
    GmshMshFormat targetFormat{ GmshMshFormat::Msh41 };
    GmshMeshReadReport sourceMesh;
    GmshMeshReadReport convertedMesh;
    std::string processOutput;
};

// Converts an ASCII MSH 2.2/4.1 file through the Gmsh CLI. The destination
// must not already exist. The converted file is parsed again and checked for
// preservation of node/element topology and Physical Group membership.
GmshMshConversionReport ConvertGmshMshFile(
    const std::string& gmshExecutable,
    const std::filesystem::path& source,
    const std::filesystem::path& destination,
    GmshMshFormat targetFormat );
}
