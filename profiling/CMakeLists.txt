# One program for each linear solver. run_profiling.py runs them and plots the times.
set(CFVTOOL_PROFILING_PROGRAMS eigen_direct eigen_iterative_ilut)
if(CFVTOOL_ENABLE_MKL)
    list(APPEND CFVTOOL_PROFILING_PROGRAMS mkl_direct mkl_iterative_ilut)
endif()

foreach(name IN LISTS CFVTOOL_PROFILING_PROGRAMS)
    add_executable(${name} ${name}.cpp)
    target_link_libraries(${name} PRIVATE CFVTool)
    # Two steps only: checks that the program works.
    add_test(NAME profiling_${name} COMMAND ${name} 2 2)
endforeach()

# cmake --build <build folder> --target run_profiling
find_package(Python3 COMPONENTS Interpreter QUIET)
if(Python3_FOUND)
    add_custom_target(run_profiling
        COMMAND Python3::Interpreter "${CMAKE_CURRENT_SOURCE_DIR}/run_profiling.py"
            "$<TARGET_FILE_DIR:eigen_direct>" "--dll-path=${CFVTOOL_RUNTIME_DIRS}"
        DEPENDS ${CFVTOOL_PROFILING_PROGRAMS}
        USES_TERMINAL VERBATIM)
endif()

cfvtool_set_test_path()
