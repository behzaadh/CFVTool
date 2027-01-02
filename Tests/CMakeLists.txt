include(FetchContent)
FetchContent_Declare(
    googletest
    URL https://github.com/google/googletest/archive/refs/tags/v1.14.0.zip
)
set(gtest_force_shared_crt ON CACHE BOOL "" FORCE)
set(INSTALL_GTEST OFF CACHE BOOL "" FORCE)
FetchContent_MakeAvailable(googletest)

set(TEST_DATA_DIR "${CMAKE_CURRENT_SOURCE_DIR}")

function(cfvtool_add_test name)
    add_executable(${name} ${ARGN})
    target_link_libraries(${name} PRIVATE CFVTool GTest::gtest_main Eigen3::Eigen)
    target_include_directories(${name} PRIVATE "${PROJECT_SOURCE_DIR}/src")
    target_compile_definitions(${name} PRIVATE TEST_DATA_DIR="${TEST_DATA_DIR}")
    add_test(NAME ${name} COMMAND ${name})
    set_tests_properties(${name} PROPERTIES LABELS "unit")
    set_property(GLOBAL APPEND PROPERTY CFVTOOL_TEST_TARGETS ${name})
endfunction()

cfvtool_add_test(TestMesh test_mesh.cpp)
cfvtool_add_test(TestBoundary1D test_boundary_1d.cpp)
cfvtool_add_test(TestBoundary2D test_boundary_2d.cpp)
cfvtool_add_test(TestDiffusion test_diffusion.cpp)
cfvtool_add_test(TestSolver test_solver.cpp)
cfvtool_add_test(TestOperators test_operators.cpp)
cfvtool_add_test(TestGeometry test_geometry.cpp)
cfvtool_add_test(TestFieldOperations test_field_operations.cpp)
cfvtool_add_test(TestCoupledSystems test_coupled_systems.cpp)
# The same tests on a computer with oneMKL, but without using it
add_test(NAME TestCoupledSystems_without_MKL COMMAND TestCoupledSystems)
set_tests_properties(TestCoupledSystems_without_MKL PROPERTIES LABELS "unit" ENVIRONMENT "CFVTOOL_MKL=off")
cfvtool_add_test(TestTwoPhaseFlow test_two_phase_flow.cpp)
cfvtool_add_test(TestRandomField test_random_field.cpp)
cfvtool_add_test(TestVtuWriter test_vtu_writer.cpp)
cfvtool_add_test(TestIntegration integration_uniform_test.cpp)

if(CFVTOOL_ENABLE_FLUID_PROPERTIES)
    cfvtool_add_test(TestSteamTables test_steam_tables.cpp)
    cfvtool_add_test(TestFluidProperties test_fluid_properties.cpp)
endif()

if(CFVTOOL_ENABLE_QT_GRAPHS)
    add_executable(TestQtGraphs test_qt_graphs.cpp)
    target_link_libraries(TestQtGraphs PRIVATE CFVTool CFVToolQtGraphs GTest::gtest_main)
    target_include_directories(TestQtGraphs PRIVATE "${PROJECT_SOURCE_DIR}/src")
    add_test(NAME TestQtGraphs
        COMMAND ${CMAKE_COMMAND} -E env
            "QT_QPA_PLATFORM=offscreen"
            "PATH=${CFVTOOL_QT_TEST_PATH}"
            $<TARGET_FILE:TestQtGraphs>)
    set_tests_properties(TestQtGraphs PROPERTIES LABELS "unit")
    set_property(GLOBAL APPEND PROPERTY CFVTOOL_TEST_TARGETS TestQtGraphs)
endif()

# Convenience target: build every Google Test executable and run the whole
# unit-test suite in one step, e.g.  cmake --build <dir> --target run_tests
get_property(_cfvtool_test_targets GLOBAL PROPERTY CFVTOOL_TEST_TARGETS)
if(_cfvtool_test_targets AND NOT TARGET run_tests)
    add_custom_target(run_tests
        COMMAND ${CMAKE_CTEST_COMMAND} --output-on-failure -L unit -C $<CONFIG>
        DEPENDS ${_cfvtool_test_targets}
        WORKING_DIRECTORY ${PROJECT_BINARY_DIR}
        COMMENT "Building and running all Google Test (unit) tests"
        USES_TERMINAL)
endif()
