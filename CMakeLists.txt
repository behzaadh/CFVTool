cmake_minimum_required(VERSION 3.14)

project(CFVTool VERSION 1.0.0 LANGUAGES CXX)

# Without a build type GCC and Clang do not optimize, which makes the solver about 25 times slower.
# Visual Studio and Xcode ignore this variable: use `cmake --build <dir> --config Release`.
get_property(CFVTOOL_MULTI_CONFIG GLOBAL PROPERTY GENERATOR_IS_MULTI_CONFIG)
if(CMAKE_SOURCE_DIR STREQUAL PROJECT_SOURCE_DIR AND NOT CFVTOOL_MULTI_CONFIG AND NOT CMAKE_BUILD_TYPE)
    message(STATUS "No build type given — using Release")
    set(CMAKE_BUILD_TYPE Release CACHE STRING "Debug, Release, RelWithDebInfo or MinSizeRel" FORCE)
endif()

if(NOT EXISTS "${PROJECT_SOURCE_DIR}/3rdParty/eigen-5.0.0/CMakeLists.txt")
    message(FATAL_ERROR
        "Eigen 5.0.0 not found. Extract 3rdParty/eigen-5.0.0.zip to 3rdParty/eigen-5.0.0/")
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

option(CFVTOOL_BUILD_TESTS "Build the Google Test suite" ON)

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
target_include_directories(CFVTool PUBLIC "${PROJECT_SOURCE_DIR}/src")
target_link_libraries(CFVTool PUBLIC Eigen3::Eigen)
target_compile_definitions(CFVTool PRIVATE CFVTOOL_LIBRARY)

install(TARGETS CFVTool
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
add_subdirectory(Examples)
