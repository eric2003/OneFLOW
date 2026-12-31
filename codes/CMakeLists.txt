message ( STATUS "") 
message ( STATUS "CMAKE_CURRENT_LIST_FILE = ${CMAKE_CURRENT_LIST_FILE}." )
message ( STATUS "CMAKE_CURRENT_BINARY_DIR = ${CMAKE_CURRENT_BINARY_DIR}." )
message ( STATUS "CMAKE_CURRENT_SOURCE_DIR = ${CMAKE_CURRENT_SOURCE_DIR}." )

set ( PRJ_INCLUDE_DIRS )
set ( PRJ_LIBRARIES )
set ( PRJ_LINK_DIRS )
set ( PRJ_COMPILE_DEF )
set ( PRJ_COMPILE_FEATURES )
set ( USER_LIBS )

list ( APPEND PRJ_COMPILE_FEATURES cxx_std_20 )
list ( APPEND PRJ_COMPILE_DEF _HAS_STD_BYTE=0 )

set ( oneAPI_LIB_DIR )
set ( LIB_COMPILER_TYPE VS2022 )
#set ( LIB_COMPILER_TYPE oneAPI2022 )
set ( LIB_TYPE STATIC )
if ( CMAKE_SYSTEM_NAME MATCHES "Linux" )
elseif ( CMAKE_SYSTEM_NAME MATCHES "Windows" )
    #Cancel the warning of fopen in C language
    list ( APPEND PRJ_COMPILE_DEF _CRT_SECURE_NO_WARNINGS )
    set ( oneAPI_LIB_DIR "C:/Program Files (x86)/Intel/oneAPI/compiler/latest/windows/compiler/lib/intel64/" )
    list ( APPEND PRJ_LINK_DIRS ${oneAPI_LIB_DIR} )
    #list ( APPEND PRJ_COMPILE_DEF USE_METIS_DLL )
endif()

set ( BIT64_FLAG TRUE CACHE BOOL "64bit or 32bit code" )
set ( AUTO_ACC TRUE CACHE BOOL "auto acc or not")

set ( ONEFLOW_ACCEL_BACKEND "AUTO" CACHE STRING
      "Default OneFLOW compute backend (AUTO, CPU, HIP, CUDA, or KOKKOS)" )
set_property ( CACHE ONEFLOW_ACCEL_BACKEND PROPERTY STRINGS AUTO CPU HIP CUDA KOKKOS )
option ( ONEFLOW_ENABLE_MULTI_DEVICE
         "Keep rank/device mapping information in the backend runtime" ON )
option ( ONEFLOW_ENABLE_HIP
         "Explicitly build the native HIP backend" OFF )
option ( ONEFLOW_AUTO_ENABLE_HIP
         "Build HIP automatically when compiler, package, and device architecture are detected" ON )
option ( ONEFLOW_ENABLE_CUDA
         "Build the legacy CUDA sources explicitly" OFF )

string ( TOUPPER "${ONEFLOW_ACCEL_BACKEND}" ONEFLOW_ACCEL_BACKEND_UPPER )
set ( ONEFLOW_ACCEL_BACKEND_VALUES AUTO CPU HIP CUDA KOKKOS )
if ( NOT ONEFLOW_ACCEL_BACKEND_UPPER IN_LIST ONEFLOW_ACCEL_BACKEND_VALUES )
    message ( FATAL_ERROR
        "Unsupported ONEFLOW_ACCEL_BACKEND=${ONEFLOW_ACCEL_BACKEND}. "
        "Expected one of: AUTO, CPU, HIP, CUDA, KOKKOS." )
endif()
if ( ONEFLOW_ACCEL_BACKEND_UPPER STREQUAL "CUDA"
     AND NOT ONEFLOW_ENABLE_CUDA )
    message ( FATAL_ERROR
        "CUDA is a reserved extension point. Set ONEFLOW_ENABLE_CUDA=ON "
        "only when the legacy CUDA source path is intentionally enabled." )
endif()
if ( ONEFLOW_ACCEL_BACKEND_UPPER STREQUAL "KOKKOS" )
    message ( FATAL_ERROR
        "KOKKOS is reserved but is not enabled in the current OneFLOW port." )
endif()

list ( APPEND PRJ_COMPILE_DEF
       ONEFLOW_DEFAULT_ACCEL_BACKEND="${ONEFLOW_ACCEL_BACKEND_UPPER}" )
if ( ONEFLOW_ENABLE_MULTI_DEVICE )
    list ( APPEND PRJ_COMPILE_DEF ONEFLOW_ENABLE_MULTI_DEVICE )
endif()

set ( ONEFLOW_BUILD_HIP OFF )
set ( ONEFLOW_HIP_EXPLICIT OFF )
if ( ONEFLOW_ENABLE_HIP OR ONEFLOW_ACCEL_BACKEND_UPPER STREQUAL "HIP" )
    set ( ONEFLOW_HIP_EXPLICIT ON )
endif()

# Optional: resolve the build-time accelerator SDK (hip/DCU, cuda) from a single
# prefix before any backend probing. No-op when no SDK is requested, so CPU and
# CI configurations are unaffected.
include ( OneFLOWAccelSDK )
OneFLOW_ConfigureAccelSDK ()

if ( ONEFLOW_HIP_EXPLICIT
     OR ( ONEFLOW_AUTO_ENABLE_HIP
          AND ONEFLOW_ACCEL_BACKEND_UPPER STREQUAL "AUTO" ) )
    DetectHIPArchitectures ( ONEFLOW_DETECTED_HIP_ARCHITECTURES )
    if ( ONEFLOW_DETECTED_HIP_ARCHITECTURES )
        set ( CMAKE_HIP_ARCHITECTURES "${ONEFLOW_DETECTED_HIP_ARCHITECTURES}"
              CACHE STRING "HIP/DCU architecture list" FORCE )
    endif()

    find_package ( hip CONFIG QUIET )
    include ( CheckLanguage )
    check_language ( HIP )
    if ( hip_FOUND AND CMAKE_HIP_COMPILER
         AND CMAKE_HIP_ARCHITECTURES )
        set ( ONEFLOW_BUILD_HIP ON )
    elseif ( ONEFLOW_HIP_EXPLICIT )
        message ( FATAL_ERROR
            "HIP was explicitly requested, but the HIP package, compiler, or "
            "device architecture was not detected. Set CMAKE_HIP_COMPILER and "
            "CMAKE_HIP_ARCHITECTURES explicitly when cross-compiling." )
    endif()
endif()

message ( STATUS "ONEFLOW_ACCEL_BACKEND=${ONEFLOW_ACCEL_BACKEND_UPPER}" )
message ( STATUS "ONEFLOW_ENABLE_MULTI_DEVICE=${ONEFLOW_ENABLE_MULTI_DEVICE}" )
message ( STATUS "ONEFLOW_ENABLE_HIP=${ONEFLOW_ENABLE_HIP}" )
message ( STATUS "ONEFLOW_AUTO_ENABLE_HIP=${ONEFLOW_AUTO_ENABLE_HIP}" )
message ( STATUS "ONEFLOW_BUILD_HIP=${ONEFLOW_BUILD_HIP}" )
message ( STATUS "ONEFLOW_ENABLE_CUDA=${ONEFLOW_ENABLE_CUDA}" )
if ( ONEFLOW_BUILD_HIP )
    message ( STATUS "CMAKE_HIP_ARCHITECTURES=${CMAKE_HIP_ARCHITECTURES}" )
    enable_language ( HIP )
    list ( APPEND PRJ_COMPILE_DEF ONEFLOW_ENABLE_HIP )
    list ( APPEND PRJ_INCLUDE_DIRS ${hip_INCLUDE_DIRS} )
    list ( APPEND PRJ_LIBRARIES hip::host )

    GetHIPFiles(
        ${CMAKE_CURRENT_SOURCE_DIR}
        HIP_HEADER_LIST
        HIP_SRC_LIST
        HIP_LOCAL_INCLUDE_DIRS )

    add_subdirectory ( accel )
endif()

if ( ONEFLOW_ENABLE_CUDA )
    find_package ( CUDAToolkit REQUIRED )
else()
    set ( CUDAToolkit_FOUND OFF )
endif()
find_package ( OpenACC )

message ( STATUS "OpenACC_FOUND      = ${OpenACC_FOUND}" )
message ( STATUS "OpenACC_C_FOUND    = ${OpenACC_C_FOUND}" )
message ( STATUS "OpenACC_CXX_FOUND  = ${OpenACC_CXX_FOUND}" )
message ( STATUS "OpenACC_C_FLAGS    = ${OpenACC_C_FLAGS}" )
message ( STATUS "OpenACC_CXX_FLAGS  = ${OpenACC_CXX_FLAGS}" )

#set ( GPUFLAGS "-gpu=managed -Minfo=all,ccff -Mneginfo" )
#set ( GPUFLAGS "-gpu=managed -Minfo=all,ccff" )
set ( GPUFLAGS "-gpu=managed -Minfo=accel" )

if ( OpenACC_CXX_FOUND AND AUTO_ACC )
    list ( APPEND PRJ_COMPILE_DEF ENABLE_OPENACC )
    message ( STATUS "ENV{NVCC_COMPILER}  = $ENV{NVCC_COMPILER}" )
    if ( $ENV{NVCC_COMPILER} MATCHES "NVCC_COMPILER" )
        list ( APPEND PRJ_COMPILE_DEF NVCC_COMPILER_ENABLED )
        if ( ONEFLOW_FLOATING_POINT_MODE STREQUAL "FAST" )
            set ( ACC_FLAG "-fast ${GPUFLAGS}" )
        else()
            set ( ACC_FLAG "${GPUFLAGS}" )
        endif()
    else()
        if ( ONEFLOW_FLOATING_POINT_MODE STREQUAL "FAST" )
            set ( ACC_FLAG "-Ofast -foffload=disable" )
        else()
            # Keep OpenACC enabled without silently enabling relaxed FP semantics.
            set ( ACC_FLAG "-foffload=disable" )
        endif()
    endif()
    message ( STATUS "OpenACC floating-point mode = ${ONEFLOW_FLOATING_POINT_MODE}" )
    set ( OpenACC_CXX_FLAGS "${OpenACC_CXX_FLAGS} ${ACC_FLAG}" )
endif ()

message ( STATUS "OpenACC_CXX_FLAGS now = ${OpenACC_CXX_FLAGS}" )

find_package ( OpenMP REQUIRED COMPONENTS CXX )
if ( OpenMP_CXX_FOUND )
    list ( APPEND PRJ_COMPILE_DEF ENABLE_OPENMP )
    message ( STATUS "OpenMP_CXX_INCLUDE_DIRS  = ${OpenMP_CXX_INCLUDE_DIRS}" )
    message ( STATUS "OpenMP_CXX_LIBRARIES  = ${OpenMP_CXX_LIBRARIES}" )
    message ( STATUS "OpenMP_CXX_FLAGS  = ${OpenMP_CXX_FLAGS}" )
    # Keep the complete OpenMP usage requirements attached to the runtime
    # target: compiler flags, header search paths, and runtime linkage.
    list ( APPEND PRJ_LIBRARIES OpenMP::OpenMP_CXX )
else ()
    message ( FATAL_ERROR "OpenMP C++ support is required by OneFLOW runtime sources." )
endif ()
if ( OpenACC_CXX_FOUND AND AUTO_ACC )
    set ( CMAKE_CXX_FLAGS "${CMAKE_CXX_FLAGS} ${OpenACC_CXX_FLAGS}" )
endif ()

message ( STATUS "CMAKE_CXX_FLAGS now = ${CMAKE_CXX_FLAGS}" )

if ( CUDAToolkit_FOUND )
    enable_language( CUDA )
    set ( CMAKE_CUDA_STANDARD 14 )
	
	message ( STATUS "CUDAToolkit_VERSION = ${CUDAToolkit_VERSION}" )

	string(REGEX MATCH "^[0-9]+" CUDA_MAJOR_VERSION ${CUDAToolkit_VERSION})
	
	message ( STATUS "CUDA_MAJOR_VERSION = ${CUDA_MAJOR_VERSION}" )
	
	if (CUDA_MAJOR_VERSION VERSION_GREATER_EQUAL "13")
		set(CMAKE_CUDA_ARCHITECTURES "75;80;86;89;90;100;120")
	elseif (CUDA_MAJOR_VERSION VERSION_GREATER_EQUAL "12")
		set(CMAKE_CUDA_ARCHITECTURES "75;80;86;89;90")
	else()
		set(CMAKE_CUDA_ARCHITECTURES "60;72;75")
	endif()
	
    set ( CUDA_INCLUDE_DIRS )
    set ( CUDA_PRJ_COMPILE_DEF )
    list ( APPEND PRJ_COMPILE_DEF ENABLE_CUDA )
    list ( APPEND CUDA_PRJ_COMPILE_DEF ${PRJ_COMPILE_DEF} )
    
    GetCUDAFiles( ${CMAKE_CURRENT_SOURCE_DIR} CUDA_HEADER_LIST CUDA_SRC_LIST CUDA_LOCAL_INCLUDE_DIRS )
    
    list ( APPEND CUDA_INCLUDE_DIRS ${CMAKE_CUDA_TOOLKIT_INCLUDE_DIRECTORIES} )
    list ( APPEND CUDA_INCLUDE_DIRS ${CUDA_LOCAL_INCLUDE_DIRS} )
    
    set ( CUDA_LIB "CUDA_LIB" )
    add_library( ${CUDA_LIB} STATIC 
        ${CUDA_SRC_LIST}
    )
    target_include_directories ( ${CUDA_LIB}
        PRIVATE 
            ${CUDA_INCLUDE_DIRS}
    )
    
    target_compile_definitions ( ${CUDA_LIB}
        PRIVATE
           ${CUDA_PRJ_COMPILE_DEF} 
    )
    
    list ( APPEND PRJ_INCLUDE_DIRS ${CUDA_INCLUDE_DIRS} )
    list ( APPEND PRJ_LIBRARIES ${CUDA_LIB} )
    list ( APPEND USER_LIBS ${CUDA_LIB} )
else()
    message ( STATUS "No CUDA support" )
endif()

message ( STATUS "The CMAKE_C_COMPILER is ${CMAKE_C_COMPILER}" )
message ( STATUS "The CMAKE_CXX_COMPILER is ${CMAKE_CXX_COMPILER}" )
message ( STATUS "The CMAKE_C_FLAGS is ${CMAKE_C_FLAGS}" )
message ( STATUS "The CMAKE_CXX_FLAGS is ${CMAKE_CXX_FLAGS}" )
message ( STATUS "The CMAKE_EXE_LINKER_FLAGS is ${CMAKE_EXE_LINKER_FLAGS}" )

message ( STATUS "The CFLAGS is ${CFLAGS}" )
message ( STATUS "The CXXFLAGS is ${CXXFLAGS}" )
message ( STATUS "The LDFLAGS is ${LDFLAGS}" )

if ( BIT64_FLAG )
    set ( ARCH "x64" )
else()
    set ( ARCH "x86" )
endif()

# MPI library settings
option ( MPI_ENABLE "ON for using MPI library" ON )

if ( MPI_ENABLE )
    list ( APPEND PRJ_COMPILE_DEF ENABLE_MPI )

    if ( ${CMAKE_SYSTEM_NAME} MATCHES "Windows" )
        if ( NOT MPI_INCLUDE_DIRS )
            set ( MPI_INCLUDE_DIRS
                  "C:/Program Files (x86)/Microsoft SDKs/MPI/include"
                  CACHE PATH "path to mpi headers" )
        endif()

        if ( NOT MPI_LIBRARIES )
            set ( MPI_LIBRARIES
                  "C:/Program Files (x86)/Microsoft SDKs/MPI/Lib/${ARCH}/msmpi.lib"
                  CACHE PATH "path to mpi library" )
        endif()
    else()
        set ( MPI_INCLUDE_DIRS "$ENV{MPI_HOME_INC}"
              CACHE PATH "path to mpi headers" )
        set ( MPI_LIBRARIES "$ENV{MPI_HOME_LIB}"
              CACHE PATH "path to mpi library" )
    endif()

    message ( STATUS "The MPI_LIBRARIES is ${MPI_LIBRARIES}" )

    list ( APPEND PRJ_LIBRARIES ${MPI_LIBRARIES} )
    list ( APPEND PRJ_INCLUDE_DIRS ${MPI_INCLUDE_DIRS} )
endif()


# METIS library settings
option ( METIS_ENABLE "ON for using METIS partitioning library" ON )

if ( METIS_ENABLE )
    list ( APPEND PRJ_COMPILE_DEF ENABLE_METIS )

    if ( ${CMAKE_SYSTEM_NAME} MATCHES "Windows" )
        if ( NOT METIS_ROOT )
            set ( METIS_ROOT
                  "C:/dev/METIS/METIS-${LIB_COMPILER_TYPE}-STATIC" )
        endif()

        if ( NOT METIS_INCLUDE_DIRS )
            set ( METIS_INCLUDE_DIRS
                  "${METIS_ROOT}/include"
                  CACHE PATH "path to METIS headers" )
        endif()

        if ( NOT METIS_LIBRARIES )
            set ( METIS_LIBRARIES
                  "${METIS_ROOT}/lib/metis.lib"
                  CACHE PATH "path to METIS library" )
        endif()
    else()
        set ( METIS_INCLUDE_DIRS $ENV{METIS_HOME_INC} )
        set ( METIS_LIBRARIES $ENV{METIS_HOME_LIB} )
    endif()

    list ( APPEND PRJ_LIBRARIES ${METIS_LIBRARIES} )
    list ( APPEND PRJ_INCLUDE_DIRS ${METIS_INCLUDE_DIRS} )
endif()


# CGNS library settings
option ( CGNS_ENABLE "ON for using CGNS library" ON )

if ( CGNS_ENABLE )
    list ( APPEND PRJ_COMPILE_DEF ENABLE_CGNS )

    if ( ${CMAKE_SYSTEM_NAME} MATCHES "Windows" )
        if ( NOT CGNS_ROOT )
            #set ( CGNS_ROOT "C:/dev/cgns/4.4.0" )
            set ( CGNS_ROOT "C:/dev/cgns/4.5.2" )
        endif()

        set ( CGNS_LIBNAME "cgnsdll.lib" )

        if ( NOT CGNS_INCLUDE_DIRS )
            set ( CGNS_INCLUDE_DIRS
                  "${CGNS_ROOT}/include"
                  CACHE PATH "path to CGNS headers" )
        endif()

        if ( NOT CGNS_LIBRARIES )
            set ( CGNS_LIBRARIES
                  "${CGNS_ROOT}/lib/${CGNS_LIBNAME}"
                  CACHE PATH "path to CGNS library" )
        endif()
    else()
        set ( CGNS_INCLUDE_DIRS $ENV{CGNS_HOME_INC}
              CACHE PATH "path to CGNS headers" )
        set ( CGNS_LIBRARIES $ENV{CGNS_HOME_LIB}
              CACHE PATH "path to CGNS library" )
    endif()

    message ( STATUS "The CGNS_INCLUDE_DIRS is ${CGNS_INCLUDE_DIRS}" )

    list ( APPEND PRJ_LIBRARIES ${CGNS_LIBRARIES} )
    list ( APPEND PRJ_INCLUDE_DIRS ${CGNS_INCLUDE_DIRS} )

    # Detect the optional library-version query API against the headers and
    # library that this build actually uses. Standard CGNS 4.5.2 does not
    # provide these functions, so do not assume they exist.
    include ( CheckCXXSourceCompiles )
    set ( _ONEFLOW_SAVED_REQUIRED_INCLUDES "${CMAKE_REQUIRED_INCLUDES}" )
    set ( _ONEFLOW_SAVED_REQUIRED_LIBRARIES "${CMAKE_REQUIRED_LIBRARIES}" )
    set ( CMAKE_REQUIRED_INCLUDES ${CGNS_INCLUDE_DIRS} )
    set ( CMAKE_REQUIRED_LIBRARIES ${CGNS_LIBRARIES} )
    unset ( ONEFLOW_CGNS_HAS_RUNTIME_VERSION_API CACHE )
    check_cxx_source_compiles ( [=[
        #include <cgnslib.h>
        int main()
        {
            int versionNumber = 0;
            char * versionString = nullptr;
            cg_get_cgns_version( &versionNumber );
            cg_get_cgns_version_string( &versionString );
            return versionNumber < 0;
        }
    ]=] ONEFLOW_CGNS_HAS_RUNTIME_VERSION_API )
    set ( CMAKE_REQUIRED_INCLUDES "${_ONEFLOW_SAVED_REQUIRED_INCLUDES}" )
    set ( CMAKE_REQUIRED_LIBRARIES "${_ONEFLOW_SAVED_REQUIRED_LIBRARIES}" )

    if ( ONEFLOW_CGNS_HAS_RUNTIME_VERSION_API )
        message ( STATUS "CGNS runtime version query API is available" )
        list ( APPEND PRJ_COMPILE_DEF ONEFLOW_CGNS_HAS_RUNTIME_VERSION_API )
    else()
        message ( STATUS "CGNS runtime version query API is unavailable; runtime module path will still be reported" )
    endif()

endif()

# Runtime environment inspection uses the platform dynamic-loader API even
# when optional solver I/O dependencies such as CGNS are disabled.
if ( WIN32 )
    # EnumProcessModules is provided by the Windows Process Status API.
    list ( APPEND PRJ_LIBRARIES Psapi )
endif()
if ( CMAKE_DL_LIBS )
    list ( APPEND PRJ_LIBRARIES ${CMAKE_DL_LIBS} )
endif()

set ( JsonPrjDir "${PRJ_ROOT_DIR}/${THIRD_PARTY_DIR}/jsoncpp" )
set ( JsonHeaderDir ${JsonPrjDir} )

oneflow_discover_module_sources(
    "${CMAKE_CURRENT_SOURCE_DIR}"
    PRJ_SRC_LIST
    PRJ_HEADER_LIST
    PRJ_LOCAL_INCLUDE_DIRS
)

# Preserve the legacy Visual Studio source-group hierarchy. The discovery
# helper owns file enumeration; this loop owns IDE presentation only.
foreach(_oneflow_file IN LISTS PRJ_HEADER_LIST PRJ_SRC_LIST)
    file(RELATIVE_PATH _oneflow_group
        "${CMAKE_CURRENT_SOURCE_DIR}" "${_oneflow_file}")
    file(TO_CMAKE_PATH "${_oneflow_group}" _oneflow_group)
    get_filename_component(_oneflow_group "${_oneflow_group}" DIRECTORY)
    if(NOT _oneflow_group STREQUAL "")
        source_group("${_oneflow_group}" FILES "${_oneflow_file}")
    endif()
endforeach()

list ( FILTER PRJ_SRC_LIST EXCLUDE REGEX "/codes/accel/src/HipSmoke\\.cpp$" )
if ( ONEFLOW_BUILD_HIP )
    list ( APPEND PRJ_HEADER_LIST ${HIP_HEADER_LIST} )
    list ( APPEND PRJ_SRC_LIST ${HIP_SRC_LIST} )
    list ( APPEND PRJ_INCLUDE_DIRS ${HIP_LOCAL_INCLUDE_DIRS} )
endif()
list ( APPEND PRJ_INCLUDE_DIRS ${PRJ_LOCAL_INCLUDE_DIRS} )

if ( NOT CGNS_ENABLE )
    list ( FILTER PRJ_SRC_LIST EXCLUDE REGEX "/codes/cgns/" )
    list ( FILTER PRJ_HEADER_LIST EXCLUDE REGEX "/codes/cgns/" )
    list ( FILTER PRJ_INCLUDE_DIRS EXCLUDE REGEX "/codes/cgns/" )
    # These legacy adapters include CGNS APIs but live outside codes/cgns.
    # The runtime target must apply the same optional-source boundary as the
    # GeometryCore tests; otherwise a CPU-only application still compiles them.
    list ( FILTER PRJ_SRC_LIST EXCLUDE REGEX
        "/codes/(geometry/core/src/(GridConversion|GridElem|Su2Grid|UnstructuredMeshData|UnstructuredCgnsZoneWriter)|special/src/CgnsTest|scalar/src/ScalarCgns)\\.cpp$" )
    # GridConversionUnavailable is the sole implementation of ConvertGrid
    # when the legacy CGNS conversion adapter is disabled.
    list ( FILTER PRJ_SRC_LIST EXCLUDE REGEX "/codes/geometry/core/src/GridConversion\\.cpp$" )
else()
    # The real dispatcher and unavailable stub define the same public symbol.
    # Select exactly one implementation for every build configuration.
    list ( FILTER PRJ_SRC_LIST EXCLUDE REGEX "/codes/geometry/core/src/GridConversionUnavailable\\.cpp$" )
endif()

if ( NOT CGNS_ENABLE OR NOT METIS_ENABLE )
    # This legacy scalar partition chain needs both optional libraries.
    list ( FILTER PRJ_SRC_LIST EXCLUDE REGEX
        "/codes/scalar/src/(MetisGrid|ScalarMetis|ScalarGrid|ScalarZone)\\.cpp$" )
endif()

# Build the reusable geometry kernel once. Both the OneFLOW application
# and future geometry frontends link this library instead of compiling the
# same implementation files into separate executables.
set ( ONEFLOW_GEOMETRY_KERNEL_SOURCES
    ${CMAKE_CURRENT_SOURCE_DIR}/geometry/gmsh/src/GmshMeshReader.cpp
    ${CMAKE_CURRENT_SOURCE_DIR}/geometry/gmsh/src/NativeVolumeMeshPipeline.cpp
    ${CMAKE_CURRENT_SOURCE_DIR}/geometry/gmsh/src/TjunctionContainmentValidator.cpp
    ${CMAKE_CURRENT_SOURCE_DIR}/geometry/gmsh/src/NativeStlVolumeMeshPipeline.cpp
    ${CMAKE_CURRENT_SOURCE_DIR}/geometry/gmsh/src/TriangleRegionProvenance.cpp
    ${CMAKE_CURRENT_SOURCE_DIR}/geometry/gmsh/src/CfdBoundaryAdapter.cpp
    ${CMAKE_CURRENT_SOURCE_DIR}/geometry/stl/src/GeometryHash.cpp
    ${CMAKE_CURRENT_SOURCE_DIR}/geometry/stl/src/StlMeshIO.cpp
    ${CMAKE_CURRENT_SOURCE_DIR}/geometry/stl/src/StlMeshInspector.cpp
    ${CMAKE_CURRENT_SOURCE_DIR}/geometry/stl/src/StlSurfaceRegionManifest.cpp
    ${CMAKE_CURRENT_SOURCE_DIR}/geometry/stl/src/TjunctionSurfaceExporter.cpp
    ${CMAKE_CURRENT_SOURCE_DIR}/geometry/stl/src/StlSurfaceCut.cpp
    ${CMAKE_CURRENT_SOURCE_DIR}/geometry/stl/src/StlSurfaceCutExport.cpp
    ${CMAKE_CURRENT_SOURCE_DIR}/geometry/stl/src/StlSurfaceSweep.cpp
    ${CMAKE_CURRENT_SOURCE_DIR}/geometry/stl/src/StlSurfaceTopology.cpp
)
set ( ONEFLOW_GEOMETRY_KERNEL_HEADERS
    ${CMAKE_CURRENT_SOURCE_DIR}/geometry/gmsh/include/GmshMeshReader.h
    ${CMAKE_CURRENT_SOURCE_DIR}/geometry/gmsh/include/NativeVolumeMeshPipeline.h
    ${CMAKE_CURRENT_SOURCE_DIR}/geometry/gmsh/include/NativeMeshValidation.h
    ${CMAKE_CURRENT_SOURCE_DIR}/geometry/gmsh/include/TjunctionContainmentValidator.h
    ${CMAKE_CURRENT_SOURCE_DIR}/geometry/gmsh/include/NativeStlVolumeMeshPipeline.h
    ${CMAKE_CURRENT_SOURCE_DIR}/geometry/gmsh/include/TriangleRegionProvenance.h
    ${CMAKE_CURRENT_SOURCE_DIR}/geometry/gmsh/include/CfdBoundaryAdapter.h
    ${CMAKE_CURRENT_SOURCE_DIR}/geometry/stl/include/GeometryHash.h
    ${CMAKE_CURRENT_SOURCE_DIR}/geometry/stl/include/StlMeshIO.h
    ${CMAKE_CURRENT_SOURCE_DIR}/geometry/stl/include/StlMeshInspector.h
    ${CMAKE_CURRENT_SOURCE_DIR}/geometry/stl/include/StlSurfaceRegionManifest.h
    ${CMAKE_CURRENT_SOURCE_DIR}/geometry/stl/include/TjunctionSurfaceExporter.h
    ${CMAKE_CURRENT_SOURCE_DIR}/geometry/stl/include/StlSurfaceCut.h
    ${CMAKE_CURRENT_SOURCE_DIR}/geometry/stl/include/StlSurfaceCutExport.h
    ${CMAKE_CURRENT_SOURCE_DIR}/geometry/stl/include/StlSurfaceSweep.h
    ${CMAKE_CURRENT_SOURCE_DIR}/geometry/stl/include/StlSurfaceTopology.h
    ${CMAKE_CURRENT_SOURCE_DIR}/geometry/stl/include/StlVertexWelding.h
)
list ( REMOVE_ITEM PRJ_SRC_LIST ${ONEFLOW_GEOMETRY_KERNEL_SOURCES} )
list ( REMOVE_ITEM PRJ_HEADER_LIST ${ONEFLOW_GEOMETRY_KERNEL_HEADERS} )
list ( FILTER PRJ_SRC_LIST EXCLUDE REGEX "/codes/geometry/constructors/src/" )

add_library ( OneFLOW_Geometry STATIC
    ${ONEFLOW_GEOMETRY_KERNEL_SOURCES}
    ${ONEFLOW_GEOMETRY_KERNEL_HEADERS}
)
target_include_directories ( OneFLOW_Geometry
    PUBLIC
        ${CMAKE_CURRENT_SOURCE_DIR}/geometry/stl/include
        ${CMAKE_CURRENT_SOURCE_DIR}/geometry/gmsh/include
        ${CMAKE_CURRENT_SOURCE_DIR}/geometry/core/include
        ${CMAKE_CURRENT_SOURCE_DIR}/io/include
        ${CMAKE_CURRENT_SOURCE_DIR}/basic/include
)
target_compile_features ( OneFLOW_Geometry
    PUBLIC
        cxx_std_20
)
target_link_libraries ( OneFLOW_Geometry
    PUBLIC
        nlohmann_json::nlohmann_json
)

# Gmsh CLI integration is a separate execution layer: reading MSH files and
# using the geometry kernel do not require the external Gmsh executable.
add_library ( OneFLOW_GmshTools STATIC
    ${CMAKE_CURRENT_SOURCE_DIR}/geometry/gmsh/src/GmshMshConverter.cpp
    ${CMAKE_CURRENT_SOURCE_DIR}/io/src/ProcessRunner.cpp
)
target_include_directories ( OneFLOW_GmshTools
    PUBLIC
        ${CMAKE_CURRENT_SOURCE_DIR}/geometry/gmsh/include
        ${CMAKE_CURRENT_SOURCE_DIR}/io/include
)
target_compile_features ( OneFLOW_GmshTools PUBLIC cxx_std_20 )
target_link_libraries ( OneFLOW_GmshTools PUBLIC OneFLOW_Geometry )

# Reusable analytic geometry constructors are part of the geometry kernel.
target_sources ( OneFLOW_Geometry PRIVATE
    ${CMAKE_CURRENT_SOURCE_DIR}/geometry/constructors/src/PipeGeometryConstructors.cpp
    ${CMAKE_CURRENT_SOURCE_DIR}/geometry/constructors/include/PipeGeometryConstructors.h
    ${CMAKE_CURRENT_SOURCE_DIR}/geometry/constructors/src/RectangularDuctGeometryConstructors.cpp
    ${CMAKE_CURRENT_SOURCE_DIR}/geometry/constructors/include/RectangularDuctGeometryConstructors.h
    ${CMAKE_CURRENT_SOURCE_DIR}/geometry/constructors/src/HexagonalDuctGeometryConstructors.cpp
    ${CMAKE_CURRENT_SOURCE_DIR}/geometry/constructors/include/HexagonalDuctGeometryConstructors.h
    ${CMAKE_CURRENT_SOURCE_DIR}/geometry/constructors/src/RectangularDiffuserGeometryConstructors.cpp
    ${CMAKE_CURRENT_SOURCE_DIR}/geometry/constructors/include/RectangularDiffuserGeometryConstructors.h
    ${CMAKE_CURRENT_SOURCE_DIR}/geometry/constructors/src/RectangularCBendDiffuserGeometryConstructors.cpp
    ${CMAKE_CURRENT_SOURCE_DIR}/geometry/constructors/include/RectangularCBendDiffuserGeometryConstructors.h
)
target_include_directories ( OneFLOW_Geometry PUBLIC
    ${CMAKE_CURRENT_SOURCE_DIR}/geometry/constructors/include
)

# Shared native geometry command-line frontend.
add_executable ( OneFLOW_Geometry_CLI
    ${CMAKE_CURRENT_SOURCE_DIR}/../tools/geometry_cli/OneFLOW_Geometry_CLI.cpp
    ${CMAKE_CURRENT_SOURCE_DIR}/../tools/geometry_cli/RectangularDuctGeometryCLI.cpp
    ${CMAKE_CURRENT_SOURCE_DIR}/../tools/geometry_cli/RectangularDuctGeometryCLI.h
    ${CMAKE_CURRENT_SOURCE_DIR}/../tools/geometry_cli/HexagonalDuctGeometryCLI.cpp
    ${CMAKE_CURRENT_SOURCE_DIR}/../tools/geometry_cli/HexagonalDuctGeometryCLI.h
    ${CMAKE_CURRENT_SOURCE_DIR}/../tools/geometry_cli/RectangularDiffuserGeometryCLI.cpp
    ${CMAKE_CURRENT_SOURCE_DIR}/../tools/geometry_cli/RectangularDiffuserGeometryCLI.h
    ${CMAKE_CURRENT_SOURCE_DIR}/../tools/geometry_cli/RectangularCBendDiffuserGeometryCLI.cpp
    ${CMAKE_CURRENT_SOURCE_DIR}/../tools/geometry_cli/RectangularCBendDiffuserGeometryCLI.h
    ${CMAKE_CURRENT_SOURCE_DIR}/../tools/geometry_cli/VariableSectionPipeGeometryCLI.cpp
    ${CMAKE_CURRENT_SOURCE_DIR}/../tools/geometry_cli/VariableSectionPipeGeometryCLI.h
    ${CMAKE_CURRENT_SOURCE_DIR}/../tools/geometry_cli/OECDNEAVattenfallTeeGeometryCLI.h
    ${CMAKE_CURRENT_SOURCE_DIR}/../tools/geometry_cli/CrawfordYJunctionGeometryCLI.cpp
    ${CMAKE_CURRENT_SOURCE_DIR}/../tools/geometry_cli/CrawfordYJunctionGeometryCLI.h
    ${CMAKE_CURRENT_SOURCE_DIR}/../tools/geometry_cli/CircularTeeGeometryCLI.cpp
    ${CMAKE_CURRENT_SOURCE_DIR}/../tools/geometry_cli/CircularTeeGeometryCLI.h
    ${CMAKE_CURRENT_SOURCE_DIR}/../tools/geometry_cli/SquarePipeTeeGeometryCLI.cpp
    ${CMAKE_CURRENT_SOURCE_DIR}/../tools/geometry_cli/SquarePipeTeeGeometryCLI.h
    ${CMAKE_CURRENT_SOURCE_DIR}/../grid/stl_to_gmsh/3d/pipe_tee/oecd_nea_vattenfall/geometry/cpp/generate_pipe_tee.cpp
)
target_link_libraries ( OneFLOW_Geometry_CLI PRIVATE OneFLOW_Geometry )
target_link_libraries ( OneFLOW_Geometry_CLI PRIVATE OneFLOW_GmshTools )
target_link_libraries ( OneFLOW_Geometry_CLI PRIVATE nlohmann_json::nlohmann_json )
target_compile_features ( OneFLOW_Geometry_CLI PRIVATE cxx_std_20 )
target_include_directories ( OneFLOW_Geometry_CLI PRIVATE
    ${CMAKE_CURRENT_SOURCE_DIR}/io/include
    ${CMAKE_CURRENT_SOURCE_DIR}/basic/include
)

GetGlobalValue ( THIRD_PROPERTY::INCLUDE_DIRS THIRD_INCLUDE_DIRS )

list ( APPEND PRJ_INCLUDE_DIRS ${THIRD_INCLUDE_DIRS} )

message( STATUS "THIRD_INCLUDE_DIRS = ${THIRD_INCLUDE_DIRS}" )

GetGlobalValue ( THIRD_PROPERTY::LIBRARIES THIRD_LIBRARIES )
GetGlobalValue ( THIRD_PROPERTY::DEFINE_SYMBOL THIRD_DEFINE_SYMBOL )

list ( APPEND PRJ_LIBRARIES ${THIRD_LIBRARIES} )
list ( APPEND PRJ_LIBRARIES nlohmann_json::nlohmann_json )
list ( APPEND PRJ_LIBRARIES nanoflann::nanoflann )
list ( APPEND PRJ_COMPILE_DEF ${THIRD_DEFINE_SYMBOL} )

if ( BIT64_FLAG )
    list ( APPEND PRJ_COMPILE_DEF X64 )
endif( BIT64_FLAG )

if ( WIN32 )
    list ( APPEND PRJ_COMPILE_DEF HX_PARALLEL )
    list ( APPEND PRJ_COMPILE_DEF HX_CGNS )
    list ( APPEND PRJ_COMPILE_DEF USE_DLL )
elseif ( MPI_ENABLE )
    list ( APPEND PRJ_COMPILE_DEF HX_PARALLEL )
    list ( APPEND PRJ_COMPILE_DEF HX_CGNS )
endif ()

# OneFLOW remains a single executable at this stage. Keep its runtime sources
# as an object collection so the application and production integration tests
# consume the same compiled translation units without creating a library boundary.
list ( FILTER PRJ_SRC_LIST EXCLUDE REGEX "/codes/main/src/OneFlow\\.cpp$" )

add_library ( OneFLOW_RuntimeObjects OBJECT
    ${PRJ_SRC_LIST}
    ${PRJ_HEADER_LIST}
)

target_include_directories ( OneFLOW_RuntimeObjects
    PUBLIC
        ${PRJ_INCLUDE_DIRS}
)

target_link_directories ( OneFLOW_RuntimeObjects
    PUBLIC
        ${PRJ_LINK_DIRS}
)

target_link_libraries ( OneFLOW_RuntimeObjects
    PUBLIC
        ${PRJ_LIBRARIES}
        OneFLOW_Geometry
)

target_compile_features ( OneFLOW_RuntimeObjects
    PUBLIC
        ${PRJ_COMPILE_FEATURES}
)

# Disable fused multiply-add in both host and HIP translation units so the
# device Green-Gauss / flux kernels reproduce the host oracle bit-for-bit on
# near-zero cancellations.  Host gcc and device clang otherwise fuse
# `a*b+c` into an FMA, which differs by ~1 ulp; on symmetry-plane w and other
# near-zero residuals that 1-ulp gap survives the whole solve and keeps the
# cross-backend residual gate from reaching 1e-12.  The 1D HIP contract target
# already uses this flag (cmake/OneFLOWEulerContract.cmake:64).
target_compile_options ( OneFLOW_RuntimeObjects
    PRIVATE
        -ffp-contract=off
)

target_compile_definitions ( OneFLOW_RuntimeObjects
    PUBLIC
        ${PRJ_COMPILE_DEF}
)

target_compile_definitions ( OneFLOW_RuntimeObjects
    PUBLIC
        ONEFLOW_PROJECT_VERSION=\"${PROJECT_VERSION}\"
        ONEFLOW_COMPILER_ID=\"${CMAKE_CXX_COMPILER_ID}\"
        ONEFLOW_COMPILER_VERSION=\"${CMAKE_CXX_COMPILER_VERSION}\"
        ONEFLOW_BUILD_CONFIGURATION=\"$<CONFIG>\"
)

add_executable ( ${PROJECT_NAME}
    ${CMAKE_CURRENT_SOURCE_DIR}/main/src/OneFlow.cpp
)

target_link_libraries ( ${PROJECT_NAME}
    PRIVATE
        OneFLOW_RuntimeObjects
)

# The runtime objects include HIP translation units when the backend is enabled.
# The consuming executable then needs the HIP link rule in its own scope, which
# enable_language() provides; without it CMake fails at generate time with
# "CMAKE_HIP_LINK_EXECUTABLE not set" after the sources moved into an object
# collection.
if ( ONEFLOW_BUILD_HIP )
    enable_language ( HIP )
    target_link_libraries ( ${PROJECT_NAME} PRIVATE hip::host )
endif()

set ( PRJ_SYSTEM_DIR ${PRJ_ROOT_DIR}/system/ )
set ( PRJ_DOCUMENT_DIR ${PRJ_ROOT_DIR}/docs/ )

install ( TARGETS ${PROJECT_NAME} OneFLOW_Geometry OneFLOW_GmshTools OneFLOW_Geometry_CLI ${USER_LIBS} ${THIRD_LIBRARIES}
    RUNTIME DESTINATION bin 
    LIBRARY DESTINATION lib
    ARCHIVE DESTINATION lib
)
install ( DIRECTORY "${PRJ_SYSTEM_DIR}" DESTINATION "bin/system" )
install ( DIRECTORY "${PRJ_DOCUMENT_DIR}" DESTINATION "doc" )

message ( STATUS "--- Exit ${CMAKE_CURRENT_LIST_FILE}! ---" )
