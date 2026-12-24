/*---------------------------------------------------------------------------*\
    OneFLOW - LargeScale Multiphysics Scientific Simulation Environment
    Copyright (C) 2017-2026 He Xin and the OneFLOW contributors.
-------------------------------------------------------------------------------
License
    This file is part of OneFLOW.

    OneFLOW is free software: you can redistribute it and/or modify it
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
#include "HXVector.h"
#include <string>

BeginNameSpace( ONEFLOW )

#ifdef ENABLE_CGNS
#include "cgnslib.h"

using CgInt = cgsize_t;
using CgIntField = HXVector< CgInt >;
using CgLinkField = HXVector< CgIntField >;

class CgnsTraits
{
public:
    using char33 = char[ 33 ];
};

std::string GetCgnsPointSetName         ( int cgnsPointSetType );
std::string GetCgnsBcName( int cgnsBcType );
std::string GetCgnsGridLocationName     ( int cgnsGridLocation );
std::string GetCgnsZoneTypeName         ( int cgnsZoneType );

#else
// The legacy topology registry uses CGNS ElementType_t numeric IDs as stable
// internal indices. Keep this project-owned subset available without the CGNS
// library; it does not provide CGNS file I/O or vendor types.
enum ElementType_t
{
    ElementTypeNull = 0,
    ElementTypeUserDefined = 1,
    NODE = 2, BAR_2 = 3, BAR_3 = 4, TRI_3 = 5, TRI_6 = 6,
    QUAD_4 = 7, QUAD_8 = 8, QUAD_9 = 9,
    TETRA_4 = 10, TETRA_10 = 11, PYRA_5 = 12, PYRA_14 = 13,
    PENTA_6 = 14, PENTA_15 = 15, PENTA_18 = 16,
    HEXA_8 = 17, HEXA_20 = 18, HEXA_27 = 19, MIXED = 20,
    PYRA_13 = 21, NGON_n = 22, NFACE_n = 23, BAR_4 = 24,
    TRI_9 = 25, TRI_10 = 26, QUAD_12 = 27, QUAD_16 = 28,
    TETRA_16 = 29, TETRA_20 = 30, PYRA_21 = 31, PYRA_29 = 32,
    PYRA_30 = 33, PENTA_24 = 34, PENTA_38 = 35, PENTA_40 = 36,
    HEXA_32 = 37, HEXA_56 = 38, HEXA_64 = 39, BAR_5 = 40,
    TRI_12 = 41, TRI_15 = 42, QUAD_P4_16 = 43, QUAD_25 = 44,
    TETRA_22 = 45, TETRA_34 = 46, TETRA_35 = 47, PYRA_P4_29 = 48,
    PYRA_50 = 49, PYRA_55 = 50, PENTA_33 = 51, PENTA_66 = 52,
    PENTA_75 = 53, HEXA_44 = 54, HEXA_98 = 55, HEXA_125 = 56
};
constexpr int NofValidElementTypes = 57;
#endif
EndNameSpace
