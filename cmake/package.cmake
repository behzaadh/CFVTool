# Builds the zip file with the ready C++ library, and tests it with the small project in cmake/example.
#
#   cmake -DPLATFORM=windows-msvc-x64 -P cmake/package.cmake
#
# The file is dist/CFVTool-<version>-<PLATFORM>.zip. Other options:
#   -DCONFIGS="Release;Debug"   both libraries, as Visual Studio needs (default: Release)
#   -DWORK=<folder>             folder for the builds (default: build-package)
#   -DOUTPUT=<folder>           folder for the zip file (default: dist)
# The compiler is the one that CMake chooses, see CMAKE_GENERATOR and CXX.
cmake_minimum_required(VERSION 3.18)

get_filename_component(source "${CMAKE_CURRENT_LIST_DIR}/.." ABSOLUTE)
if(NOT PLATFORM)
    message(FATAL_ERROR "PLATFORM is missing, for example -DPLATFORM=linux-x64")
endif()
foreach(default "CONFIGS=Release" "WORK=${source}/build-package" "OUTPUT=${source}/dist")
    string(REGEX MATCH "^([A-Z]+)=(.*)$" ignored "${default}")
    if(NOT ${CMAKE_MATCH_1})
        set(${CMAKE_MATCH_1} "${CMAKE_MATCH_2}")
    endif()
endforeach()
get_filename_component(WORK "${WORK}" ABSOLUTE)
get_filename_component(OUTPUT "${OUTPUT}" ABSOLUTE)

file(STRINGS "${source}/CMakeLists.txt" version REGEX "^project\\(CFVTool VERSION")
string(REGEX MATCH "[0-9]+\\.[0-9]+\\.[0-9]+" version "${version}")
set(name "CFVTool-${version}-${PLATFORM}")
file(REMOVE_RECURSE "${WORK}/${name}" "${WORK}/test")

function(run)
    execute_process(COMMAND ${ARGN} RESULT_VARIABLE result)
    if(NOT result EQUAL 0)
        message(FATAL_ERROR "Failed: ${ARGN}")
    endif()
endfunction()

# On macOS, one library for the processors of Apple and of Intel
file(WRITE "${WORK}/options.cmake" "")
if(PLATFORM STREQUAL "macos")
    file(WRITE "${WORK}/options.cmake" "set(CMAKE_OSX_ARCHITECTURES \"arm64;x86_64\" CACHE STRING \"\")\n")
endif()

foreach(config IN LISTS CONFIGS)
    set(build "${WORK}/${PLATFORM}-${config}")
    set(tests OFF)
    if(config STREQUAL "Release")
        set(tests ON)
    endif()
    run("${CMAKE_COMMAND}" -C "${WORK}/options.cmake" -S "${source}" -B "${build}" -DCMAKE_BUILD_TYPE=${config} -DCFVTOOL_BUILD_TESTS=${tests}
        -DCFVTOOL_BUILD_EXAMPLES=OFF -DCFVTOOL_ENABLE_FLUID_PROPERTIES=ON)
    run("${CMAKE_COMMAND}" --build "${build}" --config ${config} --parallel 4)
    if(tests)
        get_filename_component(tools "${CMAKE_COMMAND}" DIRECTORY)
        run("${tools}/ctest" --test-dir "${build}" -C ${config} -L unit --output-on-failure)
    endif()
    run("${CMAKE_COMMAND}" --install "${build}" --config ${config} --prefix "${WORK}/${name}")
endforeach()

file(MAKE_DIRECTORY "${OUTPUT}" "${WORK}/test")
file(REMOVE "${OUTPUT}/${name}.zip")
execute_process(COMMAND "${CMAKE_COMMAND}" -E tar cf "${OUTPUT}/${name}.zip" --format=zip "${name}"
    WORKING_DIRECTORY "${WORK}" RESULT_VARIABLE result)
if(NOT result EQUAL 0)
    message(FATAL_ERROR "Could not write ${OUTPUT}/${name}.zip")
endif()

# Do what a user does: extract the file, and build and run the small project.
file(ARCHIVE_EXTRACT INPUT "${OUTPUT}/${name}.zip" DESTINATION "${WORK}/test")
set(example "${WORK}/test/${name}/example")
foreach(config IN LISTS CONFIGS)
    run("${CMAKE_COMMAND}" -S "${example}" -B "${example}/build-${config}" -DCMAKE_BUILD_TYPE=${config})
    run("${CMAKE_COMMAND}" --build "${example}/build-${config}" --config ${config})
    file(GLOB_RECURSE program "${example}/build-${config}/simulation" "${example}/build-${config}/simulation.exe")
    execute_process(COMMAND ${program} WORKING_DIRECTORY "${example}" OUTPUT_VARIABLE output RESULT_VARIABLE result)
    message(STATUS "Example, ${config}:\n${output}")
    if(NOT result EQUAL 0 OR NOT output MATCHES "Mean value after 1 s: 0\\.507499")
        message(FATAL_ERROR "The example does not work with the ready library")
    endif()
endforeach()
message(STATUS "Finished: ${OUTPUT}/${name}.zip")
