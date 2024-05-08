cmake_minimum_required(VERSION 2.91.0)

project(CFVTool)

# You have to set these variables as Windows environment variables:
# EIGEN3_INCLUDE_DIR <- %EIGEN3_ROOT%
# EIGEN3_DIR <- %EIGEN3_ROOT%\cmake
#
# EIGEN3_INCLUDE_DIR: variable needed for file %EIGEN3_ROOT%/cmake/FindEigen3.cmake
#
# CMAKE_MODULE_PATH: Search path for the module Eigen3 to be loaded by find_package
#
SET(EIGEN3_INCLUDE_DIR "C:/Users/behzadh/Documents/DTU_Gitlab/CFVTool/3rdParty/eigen-3.4.0")
SET(CMAKE_MODULE_PATH "${EIGEN3_INCLUDE_DIR}/cmake")
SET(EIGEN3_DIR "${EIGEN3_INCLUDE_DIR}/cmake")

find_package(Eigen3 3.4 REQUIRED)
# include_directories is needed for the compiler to know where looking for Eigen3 header files to be included
include_directories( ${EIGEN3_INCLUDE_DIR} )

set(CMAKE_INCLUDE_CURRENT_DIR ON)
set(CMAKE_CXX_STANDARD 11)
set(CMAKE_CXX_STANDARD_REQUIRED ON)

set(CFVTool_SOURCES
  src/cfvtool.cpp
  src/cfvtool.h
)

# setup include directories
include_directories("${PROJECT_SOURCE_DIR}/src")

# dll/shared objects
OPTION(BUILD_SHARED_LIBS "Build Shared Libraries" OFF)
SET(LIB_TYPE STATIC)
if (BUILD_SHARED_LIBS)
  SET(LIB_TYPE SHARED)
endif()
add_library(CFVTool ${LIB_TYPE} ${CFVTool_SOURCES})

SET(CFVTool_Headers
${PROJECT_SOURCE_DIR}/src/CFVTool_global.h
${PROJECT_SOURCE_DIR}/src/cfvtool.h
)

# tests
enable_testing()

# subdirs
add_subdirectory("${CMAKE_SOURCE_DIR}/doc")
add_subdirectory("${CMAKE_SOURCE_DIR}/Doxygen")
add_subdirectory("${CMAKE_SOURCE_DIR}/Tests")

target_compile_definitions(CFVTool PRIVATE CFVTOOL_LIBRARY)
