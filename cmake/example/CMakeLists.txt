# A small project that uses the ready CFVTool library. Copy this folder to start your own program.
cmake_minimum_required(VERSION 3.14)

# Optimize the program if you don't choose another build type. This must be before "project".
if(NOT CMAKE_BUILD_TYPE)
    set(CMAKE_BUILD_TYPE Release CACHE STRING "Debug or Release" FORCE)
endif()

project(MySimulation LANGUAGES CXX)

# The folder with "include" and "lib". Change it if you move this project to another place.
list(APPEND CMAKE_PREFIX_PATH "${CMAKE_CURRENT_SOURCE_DIR}/..")
find_package(CFVTool 1.0 REQUIRED)

add_executable(simulation main.cpp)
target_link_libraries(simulation PRIVATE CFVTool::CFVTool)
