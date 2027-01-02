cmake_minimum_required(VERSION 3.14)

# Without a build type GCC and Clang do not optimize, which makes the solver about 25 times slower. This must be
# before project(), which chooses Debug for the compiler of Visual Studio with Ninja or NMake.
# Visual Studio and Xcode ignore this variable: use `cmake --build <dir> --config Release`.
if(CMAKE_SOURCE_DIR STREQUAL CMAKE_CURRENT_SOURCE_DIR AND NOT CMAKE_BUILD_TYPE AND NOT DEFINED ENV{CMAKE_BUILD_TYPE})
    set(CMAKE_BUILD_TYPE Release CACHE STRING "Debug, Release, RelWithDebInfo or MinSizeRel" FORCE)
endif()

project(CFVTool VERSION 1.0.0 LANGUAGES CXX)

# As part of another project (FetchContent or add_subdirectory), only the library is built by default.
if(CMAKE_SOURCE_DIR STREQUAL PROJECT_SOURCE_DIR)
    set(CFVTOOL_TOP_LEVEL ON)
else()
    set(CFVTOOL_TOP_LEVEL OFF)
endif()

if(NOT EXISTS "${PROJECT_SOURCE_DIR}/3rdParty/eigen-5.0.0/CMakeLists.txt")
    message(STATUS "Extracting Eigen to 3rdParty/eigen-5.0.0")
    execute_process(COMMAND "${CMAKE_COMMAND}" -E tar xf eigen-5.0.0.zip
        WORKING_DIRECTORY "${PROJECT_SOURCE_DIR}/3rdParty" RESULT_VARIABLE CFVTOOL_EIGEN_RESULT)
    if(NOT CFVTOOL_EIGEN_RESULT EQUAL 0)
        message(FATAL_ERROR "Could not extract 3rdParty/eigen-5.0.0.zip to 3rdParty/eigen-5.0.0")
    endif()
endif()

add_subdirectory("${PROJECT_SOURCE_DIR}/3rdParty/eigen-5.0.0" EXCLUDE_FROM_ALL)

set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_INCLUDE_CURRENT_DIR ON)

set(CFVTool_SOURCES
    src/cfvtool.cpp
    src/boundary/BoundaryCondition.cpp
    src/fields/FieldVariables.cpp
    src/discretization/Discretization.cpp
    src/discretization/RhieChow.cpp
    src/solvers/SolvePDE.cpp
    src/solvers/MklLibrary.cpp
    src/solvers/MklSolvers.cpp
    src/solvers/BlockSystem.cpp
    src/physics/TwoPhaseFlow.cpp
    src/physics/RandomField.cpp
    src/visualization/VtuWriter.cpp
)

option(BUILD_SHARED_LIBS "Build Shared Libraries" OFF)

option(CFVTOOL_ENABLE_QT_GRAPHS
    "Build Qt Graphs interactive visualization (requires Qt 6.8+ with Graphs module)"
    OFF)

option(CFVTOOL_ENABLE_FLUID_PROPERTIES
    "Build the steam tables and the CO2, brine and nitrogen properties"
    OFF)

option(CFVTOOL_ENABLE_OPENMP
    "Run Eigen's iterative solver on several threads"
    OFF)

option(CFVTOOL_ENABLE_MKL
    "Use the multi-threaded solvers PARDISO (direct) and FGMRES (iterative) if Intel oneMKL is installed"
    ON)

option(CFVTOOL_BUILD_TESTS "Build the Google Test suite" ${CFVTOOL_TOP_LEVEL})
option(CFVTOOL_BUILD_EXAMPLES "Build the programs in Examples/" ${CFVTOOL_TOP_LEVEL})
option(CFVTOOL_BUILD_PYTHON "Build the Python module cfvtool4py (requires pybind11)" OFF)
option(CFVTOOL_BUILD_MATLAB "Build the MATLAB package cfvtool (requires MATLAB R2018a or later)" OFF)
option(CFVTOOL_BUILD_JULIA "Build the Julia package CFVTool" OFF)
option(CFVTOOL_BUILD_PROFILING "Build the programs in profiling/, which measure the linear solvers" OFF)

set(LIB_TYPE STATIC)
if(BUILD_SHARED_LIBS)
    set(LIB_TYPE SHARED)
endif()

if(CFVTOOL_ENABLE_FLUID_PROPERTIES)
    list(APPEND CFVTool_SOURCES
        src/physics/SteamTables.cpp
        src/physics/FluidProperties.cpp)
    message(STATUS "CFVTOOL_ENABLE_FLUID_PROPERTIES=ON — building the fluid properties")
else()
    message(STATUS "CFVTOOL_ENABLE_FLUID_PROPERTIES=OFF — fluid properties disabled")
endif()

add_library(CFVTool ${LIB_TYPE} ${CFVTool_SOURCES})
add_library(CFVTool::CFVTool ALIAS CFVTool)
target_include_directories(CFVTool PUBLIC
    "$<BUILD_INTERFACE:${PROJECT_SOURCE_DIR}/src>"
    "$<INSTALL_INTERFACE:include/CFVTool>")
# CFVToolConfig.cmake makes the target CFVTool::Eigen for projects that use the installed library.
target_link_libraries(CFVTool PUBLIC "$<BUILD_INTERFACE:Eigen3::Eigen>" "$<INSTALL_INTERFACE:CFVTool::Eigen>")
target_compile_features(CFVTool PUBLIC cxx_std_17)
# Eigen chooses the alignment of its memory from the compiler options, such as /arch:AVX2. A program with
# other options than the library would crash, so both always use the same value.
target_compile_definitions(CFVTool PUBLIC EIGEN_MAX_ALIGN_BYTES=16)
# Visual Studio needs separate libraries for Debug and Release, and both can be in the same folder.
set_target_properties(CFVTool PROPERTIES DEBUG_POSTFIX d)
target_compile_definitions(CFVTool PRIVATE CFVTOOL_LIBRARY)

if(CFVTOOL_ENABLE_OPENMP)
    find_package(OpenMP REQUIRED COMPONENTS CXX)
    # PUBLIC, because programs that use the library compile the same Eigen templates.
    target_link_libraries(CFVTool PUBLIC OpenMP::OpenMP_CXX)
    message(STATUS "CFVTOOL_ENABLE_OPENMP=ON — iterative solver runs on several threads")
else()
    message(STATUS "CFVTOOL_ENABLE_OPENMP=OFF — iterative solver runs on one thread")
endif()

# oneMKL is loaded when a program runs, so nothing of it is needed here. See src/solvers/MklLibrary.cpp.
target_link_libraries(CFVTool PRIVATE ${CMAKE_DL_LIBS})
if(CFVTOOL_ENABLE_MKL)
    target_compile_definitions(CFVTool PRIVATE CFVTOOL_ENABLE_MKL)
    message(STATUS "CFVTOOL_ENABLE_MKL=ON — uses Intel oneMKL if it is installed where the program runs")
else()
    message(STATUS "CFVTOOL_ENABLE_MKL=OFF — direct solver is always Eigen SparseLU")
endif()

# Installation: another project uses it with find_package(CFVTool) and the target CFVTool::CFVTool.
install(TARGETS CFVTool EXPORT CFVToolTargets
    ARCHIVE DESTINATION lib
    LIBRARY DESTINATION lib
    RUNTIME DESTINATION bin)
install(FILES src/cfvtool.h src/CFVTool_global.h DESTINATION include/CFVTool)
# Module headers included by cfvtool.h. The Qt header is installed by its own target and the
# headers of the fluid properties only together with their implementation.
install(DIRECTORY src/fields src/discretization src/solvers src/physics src/visualization
    DESTINATION include/CFVTool
    FILES_MATCHING PATTERN "*.hpp"
    PATTERN "qt" EXCLUDE
    PATTERN "SteamTables.hpp" EXCLUDE
    PATTERN "FluidProperties.hpp" EXCLUDE)
if(CFVTOOL_ENABLE_FLUID_PROPERTIES)
    install(FILES src/physics/SteamTables.hpp src/physics/FluidProperties.hpp
        DESTINATION include/CFVTool/physics)
endif()

install(EXPORT CFVToolTargets NAMESPACE CFVTool:: DESTINATION lib/cmake/CFVTool)
include(CMakePackageConfigHelpers)
set(CFVTOOL_USES_OPENMP ${CFVTOOL_ENABLE_OPENMP})
configure_package_config_file(cmake/CFVToolConfig.cmake.in "${PROJECT_BINARY_DIR}/CFVToolConfig.cmake"
    INSTALL_DESTINATION lib/cmake/CFVTool)
write_basic_package_version_file("${PROJECT_BINARY_DIR}/CFVToolConfigVersion.cmake" COMPATIBILITY SameMajorVersion)
install(FILES "${PROJECT_BINARY_DIR}/CFVToolConfig.cmake" "${PROJECT_BINARY_DIR}/CFVToolConfigVersion.cmake"
    DESTINATION lib/cmake/CFVTool)
# The headers of CFVTool need Eigen, so the installation has its own copy.
install(DIRECTORY 3rdParty/eigen-5.0.0/Eigen DESTINATION include/eigen3 PATTERN "CMakeLists.txt" EXCLUDE)
file(GLOB CFVTOOL_EIGEN_LICENSES 3rdParty/eigen-5.0.0/COPYING.*)
install(FILES ${CFVTOOL_EIGEN_LICENSES} DESTINATION share/doc/CFVTool/eigen)
# A small project to start with
install(DIRECTORY cmake/example DESTINATION .)

enable_testing()

add_subdirectory(doc)
add_subdirectory(Doxygen)

if(CFVTOOL_ENABLE_QT_GRAPHS)
    add_subdirectory(src/visualization/qt)
    message(STATUS "CFVTOOL_ENABLE_QT_GRAPHS=ON — building CFVToolQtGraphs")
else()
    message(STATUS "CFVTOOL_ENABLE_QT_GRAPHS=OFF — Qt Graphs visualization disabled")
endif()

if(CFVTOOL_BUILD_TESTS)
    add_subdirectory(Tests)
endif()
if(CFVTOOL_BUILD_EXAMPLES)
    add_subdirectory(Examples)
endif()
if(CFVTOOL_BUILD_PYTHON OR CFVTOOL_BUILD_MATLAB OR CFVTOOL_BUILD_JULIA)
    set_target_properties(CFVTool PROPERTIES POSITION_INDEPENDENT_CODE ON)
    add_subdirectory(interfaces)
endif()
if(CFVTOOL_BUILD_PROFILING)
    add_subdirectory(profiling)
endif()
