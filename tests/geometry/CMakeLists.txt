set(CMAKE_FOLDER ${CMAKE_FOLDER}/geometry)

# ==============================================================================
# 1. Third-party library configuration (METIS and CGNS)
# ==============================================================================
option ( METIS_ENABLE "ON for using METIS partitioning library" ON )
if ( METIS_ENABLE )
    list ( APPEND PRJ_COMPILE_DEF ENABLE_METIS )
    if ( ${CMAKE_SYSTEM_NAME} MATCHES "Windows" )
        if ( NOT METIS_ROOT )
            set ( METIS_ROOT "C:/dev/METIS/METIS-${LIB_COMPILER_TYPE}-STATIC" )
        endif()
        if ( NOT METIS_INCLUDE_DIRS )
            set ( METIS_INCLUDE_DIRS "${METIS_ROOT}/include" CACHE PATH "path to METIS headers" )
        endif()
        if ( NOT METIS_LIBRARIES )
            set ( METIS_LIBRARIES "${METIS_ROOT}/lib/metis.lib" CACHE PATH "path to METIS library" )
        endif()
    else()
        set ( METIS_INCLUDE_DIRS $ENV{METIS_HOME_INC} )
        set ( METIS_LIBRARIES $ENV{METIS_HOME_LIB} )
    endif()
endif()

option ( CGNS_ENABLE "ON for using CGNS library" ON )
if ( CGNS_ENABLE )
    if ( ${CMAKE_SYSTEM_NAME} MATCHES "Windows" )
        if ( NOT CGNS_ROOT )
            set ( CGNS_ROOT "C:/dev/cgns/4.4.0" )
        endif()
        set ( CGNS_LIBNAME "cgnsdll.lib" )
        if ( NOT CGNS_INCLUDE_DIRS )
            set ( CGNS_INCLUDE_DIRS "${CGNS_ROOT}/include" CACHE PATH "path to CGNS headers" )
        endif()
        if ( NOT CGNS_LIBRARIES )
            set ( CGNS_LIBRARIES "${CGNS_ROOT}/lib/${CGNS_LIBNAME}" CACHE PATH "path to CGNS library" )
        endif()
    else()
        set ( CGNS_INCLUDE_DIRS $ENV{CGNS_HOME_INC} CACHE PATH "path to CGNS headers" )
        set ( CGNS_LIBRARIES $ENV{CGNS_HOME_LIB} CACHE PATH "path to CGNS library" )
    endif()
    message ( STATUS "The CGNS_INCLUDE_DIRS is ${CGNS_INCLUDE_DIRS}" )
    message ( STATUS "The CGNS_LIBRARIES is ${CGNS_LIBRARIES}" ) 
endif()

# ==============================================================================
# 2. Source and header directory definitions
# ==============================================================================
set ( INCLUDE_DIRS
    ${CMAKE_SOURCE_DIR}/codes/geometry/core/include
    ${CMAKE_SOURCE_DIR}/codes/geometry/gmsh/include
    ${CMAKE_SOURCE_DIR}/codes/geometry/stl/include
    ${CMAKE_SOURCE_DIR}/codes/global/include
    ${CMAKE_SOURCE_DIR}/codes/basic/include
    ${CMAKE_SOURCE_DIR}/codes/io/include
    ${CMAKE_SOURCE_DIR}/codes/task/include
    ${CMAKE_SOURCE_DIR}/codes/cgns/include
    ${CMAKE_SOURCE_DIR}/codes/database/include
    ${CMAKE_SOURCE_DIR}/codes/array/include
    ${CMAKE_SOURCE_DIR}/codes/special/include
    ${CMAKE_SOURCE_DIR}/codes/adt/include
    ${CMAKE_SOURCE_DIR}/codes/zone/include
    ${CMAKE_SOURCE_DIR}/codes/partition/include
    ${CMAKE_SOURCE_DIR}/codes/multigrid/include
    ${CMAKE_SOURCE_DIR}/codes/parallel/include
    ${CMAKE_SOURCE_DIR}/codes/scalar/include
    ${CMAKE_SOURCE_DIR}/codes/main/include
    ${METIS_INCLUDE_DIRS}
    ${CGNS_INCLUDE_DIRS}
)

set ( SRC_DIRS
    ${CMAKE_SOURCE_DIR}/codes/geometry/core/src/GridGeneration.cpp
    ${CMAKE_SOURCE_DIR}/codes/geometry/core/src/GridWorkflow.cpp
    ${CMAKE_SOURCE_DIR}/codes/geometry/gmsh/src/GmshMeshReader.cpp
    ${CMAKE_SOURCE_DIR}/codes/geometry/stl/src/GeometryHash.cpp
    ${CMAKE_SOURCE_DIR}/codes/geometry/stl/src/StlMeshIO.cpp
    ${CMAKE_SOURCE_DIR}/codes/geometry/stl/src/StlMeshInspector.cpp
    ${CMAKE_SOURCE_DIR}/codes/geometry/stl/src/StlSurfaceTopology.cpp
    ${CMAKE_SOURCE_DIR}/codes/geometry/stl/src/StlSurfaceCut.cpp
    ${CMAKE_SOURCE_DIR}/codes/geometry/stl/src/StlSurfaceCutExport.cpp
    ${CMAKE_SOURCE_DIR}/codes/geometry/stl/src/StlSurfaceSweep.cpp
    ${CMAKE_SOURCE_DIR}/codes/geometry/core/src/GridTypes.cpp
    ${CMAKE_SOURCE_DIR}/codes/geometry/core/src/GridLayout.cpp
    ${CMAKE_SOURCE_DIR}/codes/geometry/core/src/GridMediator.cpp
    ${CMAKE_SOURCE_DIR}/codes/geometry/core/src/DomainInp.cpp
    ${CMAKE_SOURCE_DIR}/codes/geometry/core/src/Plot3D.cpp
    # Shared unstructured mesh model and CGNS writer used by Gmsh and SU2 adapters.
    ${CMAKE_SOURCE_DIR}/codes/partition/src/Partition.cpp
    ${CMAKE_SOURCE_DIR}/codes/partition/src/StructuredPartition.cpp
    ${CMAKE_SOURCE_DIR}/codes/basic/src/Word.cpp
    ${CMAKE_SOURCE_DIR}/codes/io/src/Prj.cpp
    ${CMAKE_SOURCE_DIR}/codes/io/src/PrjCmdLineArgs.cpp
    ${CMAKE_SOURCE_DIR}/codes/io/src/SimulationCommandLine.cpp
    ${CMAKE_SOURCE_DIR}/codes/io/src/CommentLine.cpp
    ${CMAKE_SOURCE_DIR}/codes/io/src/TextFileParser.cpp
    ${CMAKE_SOURCE_DIR}/codes/io/src/FileO.cpp
    ${CMAKE_SOURCE_DIR}/codes/io/src/FileUtils.cpp
    ${CMAKE_SOURCE_DIR}/codes/io/src/ProcessRunner.cpp
    ${CMAKE_SOURCE_DIR}/codes/io/src/LogFile.cpp
    ${CMAKE_SOURCE_DIR}/codes/io/src/PIO.cpp
    ${CMAKE_SOURCE_DIR}/codes/io/src/PIOFileAccess.cpp
    ${CMAKE_SOURCE_DIR}/codes/special/src/ClassicGridWorkflow.cpp
    ${CMAKE_SOURCE_DIR}/codes/special/src/ClassicGridGeneration.cpp
    ${CMAKE_SOURCE_DIR}/codes/special/src/GridCreate.cpp
    ${CMAKE_SOURCE_DIR}/codes/special/src/Cavity.cpp
    ${CMAKE_SOURCE_DIR}/codes/special/src/Rae2822.cpp
    ${CMAKE_SOURCE_DIR}/codes/special/src/Cylinder.cpp
    ${CMAKE_SOURCE_DIR}/codes/special/src/GridMachine.cpp
    ${CMAKE_SOURCE_DIR}/codes/special/src/GridLayoutParser.cpp
    ${CMAKE_SOURCE_DIR}/codes/special/src/Transfinite.cpp
    ${CMAKE_SOURCE_DIR}/codes/special/src/CurveLine.cpp
    ${CMAKE_SOURCE_DIR}/codes/special/src/CurveMachine.cpp
    ${CMAKE_SOURCE_DIR}/codes/special/src/PointMachine.cpp
    ${CMAKE_SOURCE_DIR}/codes/special/src/LineMachine.cpp
    ${CMAKE_SOURCE_DIR}/codes/special/src/DomainMachine.cpp
    ${CMAKE_SOURCE_DIR}/codes/special/src/BlockMachine.cpp
    ${CMAKE_SOURCE_DIR}/codes/special/src/SegmentCtrl.cpp
    ${CMAKE_SOURCE_DIR}/codes/special/src/LineInfo.cpp
    ${CMAKE_SOURCE_DIR}/codes/special/src/CircleInfo.cpp
    ${CMAKE_SOURCE_DIR}/codes/special/src/BlockFaceSolver.cpp
    ${CMAKE_SOURCE_DIR}/codes/special/src/CurveMesh.cpp
    ${CMAKE_SOURCE_DIR}/codes/special/src/CurveInfo.cpp
    ${CMAKE_SOURCE_DIR}/codes/special/src/LineMeshImp.cpp
    ${CMAKE_SOURCE_DIR}/codes/special/src/SimpleDomain.cpp
    ${CMAKE_SOURCE_DIR}/codes/special/src/MLine.cpp
    ${CMAKE_SOURCE_DIR}/codes/special/src/SDomain.cpp
    ${CMAKE_SOURCE_DIR}/codes/special/src/MDomain.cpp
    ${CMAKE_SOURCE_DIR}/codes/special/src/BlkMesh.cpp
    ${CMAKE_SOURCE_DIR}/codes/special/src/Block3D.cpp
    ${CMAKE_SOURCE_DIR}/codes/special/src/Block2D.cpp
    ${CMAKE_SOURCE_DIR}/codes/special/src/BlockElem.cpp
    ${CMAKE_SOURCE_DIR}/codes/special/src/LineMesh.cpp
    ${CMAKE_SOURCE_DIR}/codes/special/src/CircleLineMesh.cpp
    ${CMAKE_SOURCE_DIR}/codes/special/src/CalcCoor.cpp
    ${CMAKE_SOURCE_DIR}/codes/task/src/GridState.cpp
    ${CMAKE_SOURCE_DIR}/codes/task/src/ActionState.cpp
    ${CMAKE_SOURCE_DIR}/codes/task/src/TaskState.cpp
    ${CMAKE_SOURCE_DIR}/codes/cgns/src/CgnsFactory.cpp
    ${CMAKE_SOURCE_DIR}/codes/cgns/src/CgnsZbase.cpp
    ${CMAKE_SOURCE_DIR}/codes/cgns/src/CgnsZbaseUtils.cpp
    ${CMAKE_SOURCE_DIR}/codes/cgns/src/CgnsGlobal.cpp
    ${CMAKE_SOURCE_DIR}/codes/cgns/src/CgnsSection.cpp
    ${CMAKE_SOURCE_DIR}/codes/cgns/src/CgnsZsection.cpp
    ${CMAKE_SOURCE_DIR}/codes/cgns/src/CgnsZbcBoco.cpp
    ${CMAKE_SOURCE_DIR}/codes/cgns/src/CgnsBcBoco.cpp
    ${CMAKE_SOURCE_DIR}/codes/cgns/src/CgnsZone.cpp
    ${CMAKE_SOURCE_DIR}/codes/cgns/src/CgnsCoor.cpp
    ${CMAKE_SOURCE_DIR}/codes/cgns/src/CgnsFile.cpp
    ${CMAKE_SOURCE_DIR}/codes/cgns/src/CgnsBase.cpp
    ${CMAKE_SOURCE_DIR}/codes/cgns/src/CgnsBaseUtils.cpp
    ${CMAKE_SOURCE_DIR}/codes/cgns/src/CgnsVariable.cpp
    ${CMAKE_SOURCE_DIR}/codes/cgns/src/HXCgns.cpp
    ${CMAKE_SOURCE_DIR}/codes/cgns/src/CgnsZoneUtils.cpp
    ${CMAKE_SOURCE_DIR}/codes/cgns/src/CgnsZbc.cpp
    ${CMAKE_SOURCE_DIR}/codes/cgns/src/CgnsFamilyBc.cpp
    ${CMAKE_SOURCE_DIR}/codes/cgns/src/CgnsZbc1to1.cpp
    ${CMAKE_SOURCE_DIR}/codes/cgns/src/CgnsZbcConn.cpp
    ${CMAKE_SOURCE_DIR}/codes/cgns/src/CgnsBcLink.cpp
    ${CMAKE_SOURCE_DIR}/codes/cgns/src/CgnsBc1to1.cpp
    ${CMAKE_SOURCE_DIR}/codes/cgns/src/CgnsBcConn.cpp
    ${CMAKE_SOURCE_DIR}/codes/cgns/src/CgnsPeriod.cpp
    ${CMAKE_SOURCE_DIR}/codes/geometry/core/src/CalcGrid.cpp
    ${CMAKE_SOURCE_DIR}/codes/geometry/core/src/GridInfoWriter.cpp
    ${CMAKE_SOURCE_DIR}/codes/geometry/core/src/GridInfoSnapshotAdapter.cpp
    ${CMAKE_SOURCE_DIR}/codes/geometry/core/src/GridInfoJsonWriter.cpp
    ${CMAKE_SOURCE_DIR}/codes/geometry/core/src/StrGrid.cpp
    ${CMAKE_SOURCE_DIR}/codes/geometry/core/src/BcRecord.cpp
    ${CMAKE_SOURCE_DIR}/codes/geometry/core/src/PointLocator.cpp
    ${CMAKE_SOURCE_DIR}/codes/geometry/core/src/ElementHome.cpp
    ${CMAKE_SOURCE_DIR}/codes/geometry/core/src/NodeMesh.cpp
    ${CMAKE_SOURCE_DIR}/codes/geometry/core/src/UnsGrid.cpp
    ${CMAKE_SOURCE_DIR}/codes/geometry/core/src/FaceTopo.cpp
    ${CMAKE_SOURCE_DIR}/codes/geometry/core/src/CellTopo.cpp
    ${CMAKE_SOURCE_DIR}/codes/geometry/core/src/InterFace.cpp
    ${CMAKE_SOURCE_DIR}/codes/geometry/core/src/Boundary.cpp
    ${CMAKE_SOURCE_DIR}/codes/geometry/core/src/PointManager.cpp
    ${CMAKE_SOURCE_DIR}/codes/geometry/core/src/UnitElement.cpp
    ${CMAKE_SOURCE_DIR}/codes/geometry/core/src/FaceSolver.cpp
    ${CMAKE_SOURCE_DIR}/codes/geometry/core/src/FaceSearch.cpp
    ${CMAKE_SOURCE_DIR}/codes/geometry/core/src/IFaceLink.cpp
    ${CMAKE_SOURCE_DIR}/codes/geometry/core/src/ElemFeature.cpp
    ${CMAKE_SOURCE_DIR}/codes/geometry/core/src/Grid.cpp
    ${CMAKE_SOURCE_DIR}/codes/geometry/core/src/FaceMesh.cpp
    ${CMAKE_SOURCE_DIR}/codes/geometry/core/src/CellMesh.cpp
    ${CMAKE_SOURCE_DIR}/codes/geometry/core/src/SlipFace.cpp
    ${CMAKE_SOURCE_DIR}/codes/global/src/Ctrl.cpp
    ${CMAKE_SOURCE_DIR}/codes/global/src/Dimension.cpp
    ${CMAKE_SOURCE_DIR}/codes/global/src/Tolerance.cpp
    ${CMAKE_SOURCE_DIR}/codes/database/src/DataPara.cpp
    ${CMAKE_SOURCE_DIR}/codes/database/src/DataBase.cpp
    ${CMAKE_SOURCE_DIR}/codes/database/src/DataPage.cpp
    ${CMAKE_SOURCE_DIR}/codes/database/src/DataBook.cpp
    ${CMAKE_SOURCE_DIR}/codes/database/src/DataStorage.cpp
    ${CMAKE_SOURCE_DIR}/codes/database/src/DataBaseType.cpp
    ${CMAKE_SOURCE_DIR}/codes/database/src/DataField.cpp
    ${CMAKE_SOURCE_DIR}/codes/database/src/DataBaseIO.cpp
    ${CMAKE_SOURCE_DIR}/codes/multigrid/src/BgGrid.cpp
    ${CMAKE_SOURCE_DIR}/codes/zone/src/ZoneState.cpp
    ${CMAKE_SOURCE_DIR}/codes/zone/src/Zone.cpp
    ${CMAKE_SOURCE_DIR}/codes/zone/src/GridGroup.cpp
    ${CMAKE_SOURCE_DIR}/codes/main/src/SimuBase.cpp
    ${CMAKE_SOURCE_DIR}/codes/parallel/src/BasicParallel.cpp
    ${CMAKE_SOURCE_DIR}/codes/parallel/src/Parallel.cpp
    ${CMAKE_SOURCE_DIR}/codes/scalar/src/ScalarCgns.cpp
    ${CMAKE_SOURCE_DIR}/codes/scalar/src/ScalarIFace.cpp
)

# The legacy conversion dispatcher and its serializers require CGNS. Keep them
# out of CPU-only builds; the native geometry library/CLI has no CGNS dependency.
if (CGNS_ENABLE)
    list(APPEND SRC_DIRS
        ${CMAKE_SOURCE_DIR}/codes/geometry/core/src/GridConversion.cpp
        ${CMAKE_SOURCE_DIR}/codes/geometry/core/src/GridElem.cpp
        ${CMAKE_SOURCE_DIR}/codes/geometry/core/src/Su2Grid.cpp
        ${CMAKE_SOURCE_DIR}/codes/geometry/core/src/UnstructuredMeshData.cpp
        ${CMAKE_SOURCE_DIR}/codes/geometry/core/src/UnstructuredCgnsZoneWriter.cpp
        ${CMAKE_SOURCE_DIR}/codes/special/src/CgnsTest.cpp
    )
else()
    list(APPEND SRC_DIRS
        ${CMAKE_SOURCE_DIR}/codes/geometry/core/src/GridConversionUnavailable.cpp
    )
endif()

# ScalarGrid combines CGNS serialization with METIS partitioning.
if (CGNS_ENABLE AND METIS_ENABLE)
    list(APPEND SRC_DIRS
        ${CMAKE_SOURCE_DIR}/codes/scalar/src/ScalarZone.cpp
        ${CMAKE_SOURCE_DIR}/codes/scalar/src/ScalarGrid.cpp
    )
endif()

# ==============================================================================
# 3. Build a shared static library to avoid recompiling core sources for each test
# ==============================================================================
add_library(OneFLOW_GeometryCore STATIC ${SRC_DIRS})

target_include_directories(OneFLOW_GeometryCore PUBLIC ${INCLUDE_DIRS})
target_compile_features(OneFLOW_GeometryCore PUBLIC cxx_std_20)

if ( METIS_ENABLE )
    target_compile_definitions(OneFLOW_GeometryCore PUBLIC ENABLE_METIS)
    target_link_libraries(OneFLOW_GeometryCore PUBLIC ${METIS_LIBRARIES})
endif()

if ( CGNS_ENABLE )
    target_compile_definitions(OneFLOW_GeometryCore PUBLIC ENABLE_CGNS)
    target_link_libraries(OneFLOW_GeometryCore PUBLIC ${CGNS_LIBRARIES})
endif()

if ( WIN32 )
    target_compile_definitions(OneFLOW_GeometryCore PUBLIC USE_DLL)
endif()

target_link_libraries(OneFLOW_GeometryCore PUBLIC nlohmann_json::nlohmann_json)

function(add_oneflow_gtest TEST_NAME TEST_SRC)
    add_executable(${TEST_NAME} ${TEST_SRC})
    target_link_libraries(${TEST_NAME} PRIVATE OneFLOW_GeometryCore GTest::gtest_main)
    gtest_discover_tests(${TEST_NAME} DISCOVERY_MODE PRE_TEST)
endfunction()

add_oneflow_gtest(GridGenerationTest GridGenerationTest.cpp)
add_oneflow_gtest(CgnsFactoryLifecycleTest CgnsFactoryLifecycleTest.cpp)
add_oneflow_gtest(FaceSolverLifecycleTest FaceSolverLifecycleTest.cpp)
add_oneflow_gtest(ElemFeatureLifecycleTest ElemFeatureLifecycleTest.cpp)
add_oneflow_gtest(PointLocatorLifecycleTest PointLocatorLifecycleTest.cpp)
add_oneflow_gtest(PointMachineLifecycleTest PointMachineLifecycleTest.cpp)
add_oneflow_gtest(CellMeshLifecycleTest CellMeshLifecycleTest.cpp)
add_oneflow_gtest(NodeMeshBoundsTest NodeMeshBoundsTest.cpp)
add_oneflow_gtest(BcManagerLifecycleTest BcManagerLifecycleTest.cpp)
add_oneflow_gtest(FaceTopoLifecycleTest FaceTopoLifecycleTest.cpp)
add_oneflow_gtest(UnsGridTopologyTest UnsGridTopologyTest.cpp)
add_oneflow_gtest(UnsGridBoundaryTopologyRoundTripTest UnsGridBoundaryTopologyRoundTripTest.cpp)
add_oneflow_gtest(GridSummaryAdapterTest GridSummaryAdapterTest.cpp)
add_oneflow_gtest(GmshMeshReaderTest GmshMeshReaderTest.cpp)
add_oneflow_gtest(NativeMeshValidationTest NativeMeshValidationTest.cpp)
add_executable(TjunctionContainmentValidatorTest TjunctionContainmentValidatorTest.cpp)
target_link_libraries(TjunctionContainmentValidatorTest PRIVATE OneFLOW_Geometry GTest::gtest_main)
gtest_discover_tests(TjunctionContainmentValidatorTest DISCOVERY_MODE PRE_TEST)
add_executable(NativeStlVolumeMeshPipelineTest
    NativeStlVolumeMeshPipelineTest.cpp
    ${CMAKE_SOURCE_DIR}/codes/io/src/ProcessRunner.cpp
)
target_include_directories(NativeStlVolumeMeshPipelineTest PRIVATE
    ${CMAKE_SOURCE_DIR}/codes/io/include
)
target_link_libraries(NativeStlVolumeMeshPipelineTest PRIVATE OneFLOW_Geometry GTest::gtest_main)
gtest_discover_tests(NativeStlVolumeMeshPipelineTest DISCOVERY_MODE PRE_TEST)
add_oneflow_gtest(StlMeshIOTest StlMeshIOTest.cpp)
add_oneflow_gtest(StlMeshInspectorTest StlMeshInspectorTest.cpp)
add_executable(StlSurfaceRegionManifestTest StlSurfaceRegionManifestTest.cpp)
target_link_libraries(StlSurfaceRegionManifestTest PRIVATE OneFLOW_Geometry GTest::gtest_main)
gtest_discover_tests(StlSurfaceRegionManifestTest DISCOVERY_MODE PRE_TEST)

add_executable(TjunctionSurfaceExporterTest TjunctionSurfaceExporterTest.cpp)
target_link_libraries(TjunctionSurfaceExporterTest PRIVATE OneFLOW_Geometry GTest::gtest_main)
gtest_discover_tests(TjunctionSurfaceExporterTest DISCOVERY_MODE PRE_TEST)

add_executable(StlIndexedPolygonClipTest StlIndexedPolygonClipTest.cpp)\ntarget_link_libraries(StlIndexedPolygonClipTest PRIVATE OneFLOW_Geometry GTest::gtest_main)\ngtest_discover_tests(StlIndexedPolygonClipTest DISCOVERY_MODE PRE_TEST)\n\nadd_executable(StlSurfaceCutTest StlSurfaceCutTest.cpp)
target_link_libraries(StlSurfaceCutTest PRIVATE OneFLOW_Geometry GTest::gtest_main)
gtest_discover_tests(StlSurfaceCutTest DISCOVERY_MODE PRE_TEST)
target_compile_definitions(StlSurfaceCutTest PRIVATE ONEFLOW_SOURCE_DIR="${CMAKE_SOURCE_DIR}")

if (ONEFLOW_ENABLE_GMSH_INTEGRATION_TESTS)
    target_compile_definitions(StlMeshIOTest PRIVATE
        ONEFLOW_ENABLE_GMSH_INTEGRATION_TESTS=1)
else()
    target_compile_definitions(StlMeshIOTest PRIVATE
        ONEFLOW_ENABLE_GMSH_INTEGRATION_TESTS=0)
endif()
add_oneflow_gtest(ProcessRunnerTest ProcessRunnerTest.cpp)

add_executable(GmshMshConverterTest GmshMshConverterTest.cpp)
target_link_libraries(GmshMshConverterTest PRIVATE OneFLOW_GmshTools GTest::gtest_main)
target_compile_definitions(GmshMshConverterTest PRIVATE
    ONEFLOW_SOURCE_DIR="${CMAKE_SOURCE_DIR}"
)
find_program(ONEFLOW_GMSH_EXECUTABLE NAMES gmsh gmsh.exe)
if (ONEFLOW_GMSH_EXECUTABLE)
    target_compile_definitions(GmshMshConverterTest PRIVATE
        ONEFLOW_GMSH_EXECUTABLE="${ONEFLOW_GMSH_EXECUTABLE}"
    )
endif()
# Run the external Gmsh round-trip test. TestStage writes START/END/INCOMPLETE
# diagnostics to stderr so CI logs identify the last reached stage. Keep an
# outer CTest timeout as a final guard against a hung external process.
gtest_discover_tests(GmshMshConverterTest
    DISCOVERY_MODE PRE_TEST
    PROPERTIES TIMEOUT 120
)
add_oneflow_gtest(StlVertexWeldingTest StlVertexWeldingTest.cpp)
add_oneflow_gtest(StlSurfaceSweepTest StlSurfaceSweepTest.cpp)
add_executable(PipeGeometryConstructorsTest PipeGeometryConstructorsTest.cpp)
target_link_libraries(PipeGeometryConstructorsTest PRIVATE OneFLOW_Geometry GTest::gtest_main)
gtest_discover_tests(PipeGeometryConstructorsTest DISCOVERY_MODE PRE_TEST)
add_oneflow_gtest(GmshCgnsConversionTest GmshCgnsConversionTest.cpp)
add_oneflow_gtest(GmshTwoQuadsOneFlowTest GmshTwoQuadsOneFlowTest.cpp)
target_compile_definitions(GmshTwoQuadsOneFlowTest PRIVATE ONEFLOW_SOURCE_DIR="${CMAKE_SOURCE_DIR}")
target_compile_definitions(GmshCgnsConversionTest PRIVATE ONEFLOW_SOURCE_DIR="${CMAKE_SOURCE_DIR}")
target_compile_definitions(GmshMeshReaderTest PRIVATE ONEFLOW_SOURCE_DIR="${CMAKE_SOURCE_DIR}")
add_oneflow_gtest(GridInfoSnapshotTest GridInfoSnapshotTest.cpp)
add_oneflow_gtest(GridElemLifecycleTest GridElemLifecycleTest.cpp)
add_oneflow_gtest(ScalarIFaceLifecycleTest ScalarIFaceLifecycleTest.cpp)
if (CGNS_ENABLE AND METIS_ENABLE)
    add_oneflow_gtest(ScalarGridTopologyTest ScalarGridTopologyTest.cpp)
endif()

add_oneflow_gtest(GridLayoutParserTest GridLayoutParserTest.cpp)
add_oneflow_gtest(GridLayoutGenerationTest GridLayoutGenerationTest.cpp)
add_oneflow_gtest(DomainMachineTest DomainMachineTest.cpp)
target_compile_definitions(GridLayoutParserTest PRIVATE ONEFLOW_SOURCE_DIR="${CMAKE_SOURCE_DIR}")
target_compile_definitions(GridLayoutGenerationTest PRIVATE ONEFLOW_SOURCE_DIR="${CMAKE_SOURCE_DIR}")

add_oneflow_gtest(CellTopoConnectivityTest CellTopoConnectivityTest.cpp)
add_oneflow_gtest(ElementHomeTest ElementHomeTest.cpp)
add_oneflow_gtest(FaceSearchBasicTest FaceSearchBasicTest.cpp)
add_oneflow_gtest(FaceSolverStageTest FaceSolverStageTest.cpp)
add_oneflow_gtest(RegionNameRegistryTest RegionNameRegistryTest.cpp)
if (CGNS_ENABLE)
    add_oneflow_gtest(BcTypeMapTest BcTypeMapTest.cpp)
endif()
add_oneflow_gtest(FaceTopoReorderLinkTest FaceTopoReorderLinkTest.cpp)
add_oneflow_gtest(HXLookupTest HXLookupTest.cpp)
add_oneflow_gtest(BcClassificationTest BcClassificationTest.cpp)
add_oneflow_gtest(InterfaceChildFaceIdsTest InterfaceChildFaceIdsTest.cpp)
add_oneflow_gtest(QuadDiagonalSplitTest QuadDiagonalSplitTest.cpp)
add_oneflow_gtest(GlobalFaceMappingTest GlobalFaceMappingTest.cpp)
add_oneflow_gtest(RegisterLocalInterfaceFaceTest RegisterLocalInterfaceFaceTest.cpp)
add_oneflow_gtest(ExpandBcRecordSplitTest ExpandBcRecordSplitTest.cpp)
add_oneflow_gtest(BuildInverseInterfaceMapTest BuildInverseInterfaceMapTest.cpp)
add_oneflow_gtest(RebuildZoneL2gNewTest RebuildZoneL2gNewTest.cpp)
add_oneflow_gtest(RebuildFaceCellSidesTest RebuildFaceCellSidesTest.cpp)
add_oneflow_gtest(CollectBoundaryInterfaceChildCountsTest CollectBoundaryInterfaceChildCountsTest.cpp)
add_oneflow_gtest(RebuildFaceNodeListsTest RebuildFaceNodeListsTest.cpp)
add_oneflow_gtest(FindRemoteInterfacePartnerTest FindRemoteInterfacePartnerTest.cpp)
add_oneflow_gtest(CountInterfaceFacesMissingPartnerTest CountInterfaceFacesMissingPartnerTest.cpp)
add_oneflow_gtest(InitNewInterfaceMappingBuffersTest InitNewInterfaceMappingBuffersTest.cpp)
add_oneflow_gtest(FaceNodesContainedInVertexSetTest FaceNodesContainedInVertexSetTest.cpp)
add_oneflow_gtest(CollectBoundaryBcEntriesTest CollectBoundaryBcEntriesTest.cpp)
add_oneflow_gtest(BindCellToFaceSidesTest BindCellToFaceSidesTest.cpp)
add_oneflow_gtest(FillUnsetStagedBcSlotsTest FillUnsetStagedBcSlotsTest.cpp)
add_oneflow_gtest(IsEligibleForStagedBcAssignmentTest IsEligibleForStagedBcAssignmentTest.cpp)
add_oneflow_gtest(ReorderBoundaryFirstAndValidateTest ReorderBoundaryFirstAndValidateTest.cpp)
add_oneflow_gtest(IFaceLinkMapAccessorsTest IFaceLinkMapAccessorsTest.cpp)
add_oneflow_gtest(IFaceLinkPointLocatorInjectionTest IFaceLinkPointLocatorInjectionTest.cpp)
add_oneflow_gtest(MultiZoneInterfaceSplitE2ETest MultiZoneInterfaceSplitE2ETest.cpp)
add_oneflow_gtest(CollectUnreferencedGlobalInterfaceFacesTest CollectUnreferencedGlobalInterfaceFacesTest.cpp)
add_oneflow_gtest(ComputeSegmentMidpointTest ComputeSegmentMidpointTest.cpp)
add_oneflow_gtest(LineSplitPureStagesTest LineSplitPureStagesTest.cpp)
add_oneflow_gtest(IFaceLinkSplitBookkeepingTest IFaceLinkSplitBookkeepingTest.cpp)
add_oneflow_gtest(TwoParentSharedChildMappingTest TwoParentSharedChildMappingTest.cpp)
add_oneflow_gtest(RequireSoleZoneIdForGlobalFaceTest RequireSoleZoneIdForGlobalFaceTest.cpp)
add_oneflow_gtest(IFaceLinkFaceSearchAccessorsTest IFaceLinkFaceSearchAccessorsTest.cpp)
