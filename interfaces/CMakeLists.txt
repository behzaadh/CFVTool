if(MINGW AND CFVTOOL_ENABLE_OPENMP)
    # The OpenMP library of MinGW stays a DLL, in the folder of the compiler.
    get_filename_component(compiler_folder "${CMAKE_CXX_COMPILER}" DIRECTORY)
    list(APPEND CFVTOOL_RUNTIME_DIRS "${compiler_folder}")
endif()

# Python module cfvtool4py, in <build folder>/python
if(CFVTOOL_BUILD_PYTHON)
    # Choose another Python with -DPython_EXECUTABLE=...
    set(PYBIND11_FINDPYTHON ON CACHE BOOL "Let pybind11 use FindPython")
    if(EXISTS "${PROJECT_SOURCE_DIR}/3rdParty/pybind11/CMakeLists.txt")
        add_subdirectory("${PROJECT_SOURCE_DIR}/3rdParty/pybind11" "${CMAKE_CURRENT_BINARY_DIR}/pybind11")
    else()
        find_package(pybind11 CONFIG REQUIRED)
    endif()
    pybind11_add_module(cfvtool4py python/cfvtool4py.cpp)
    target_link_libraries(cfvtool4py PRIVATE CFVTool)
    target_compile_definitions(cfvtool4py PRIVATE CFVTOOL_VERSION="${PROJECT_VERSION}")
    if(CFVTOOL_ENABLE_FLUID_PROPERTIES)
        target_compile_definitions(cfvtool4py PRIVATE CFVTOOL_ENABLE_FLUID_PROPERTIES)
    endif()
    if(MINGW)
        # Python does not search the PATH for the DLLs of MinGW.
        target_link_options(cfvtool4py PRIVATE -static)
    endif()
    # The empty expression stops Visual Studio from adding a folder per configuration.
    set_target_properties(cfvtool4py PROPERTIES
        OUTPUT_NAME _cfvtool4py
        LIBRARY_OUTPUT_DIRECTORY "${PROJECT_BINARY_DIR}/python/cfvtool4py$<0:>")
    configure_file(python/cfvtool4py/__init__.py.in "${PROJECT_BINARY_DIR}/python/cfvtool4py/__init__.py" @ONLY)
    # Files of the package for pip, see pyproject.toml
    install(TARGETS cfvtool4py DESTINATION cfvtool4py COMPONENT python EXCLUDE_FROM_ALL)
    install(FILES "${PROJECT_BINARY_DIR}/python/cfvtool4py/__init__.py"
        DESTINATION cfvtool4py COMPONENT python EXCLUDE_FROM_ALL)

    add_test(NAME TestPython
        COMMAND ${CMAKE_COMMAND} -E env "PYTHONPATH=${PROJECT_BINARY_DIR}/python"
            "${Python_EXECUTABLE}" "${CMAKE_CURRENT_SOURCE_DIR}/python/test_cfvtool4py.py")
    add_test(NAME ExamplePython
        COMMAND ${CMAKE_COMMAND} -E env "PYTHONPATH=${PROJECT_BINARY_DIR}/python"
            "${Python_EXECUTABLE}" "${CMAKE_CURRENT_SOURCE_DIR}/python/example.py")
endif()

# MATLAB package cfvtool, in <build folder>/matlab
if(CFVTOOL_BUILD_MATLAB)
    # Choose another version with -DMatlab_ROOT_DIR=...
    find_package(Matlab REQUIRED COMPONENTS MAIN_PROGRAM)
    matlab_add_mex(NAME cfvtool_mex SRC matlab/cfvtool_mex.cpp R2018a)
    target_link_libraries(cfvtool_mex CFVTool)
    if(MSVC)
        # MATLAB reports errors by throwing through its C functions. Without /EHs /EHc-, the compiler
        # assumes that C functions never throw, and every error damages the memory of MATLAB.
        target_compile_options(cfvtool_mex PRIVATE /bigobj /EHs /EHc-)
    elseif(MINGW)
        target_link_options(cfvtool_mex PRIVATE -static)
    endif()
    # Only the functions of the package can call a file in its folder "private".
    set_target_properties(cfvtool_mex PROPERTIES
        RUNTIME_OUTPUT_DIRECTORY "${PROJECT_BINARY_DIR}/matlab/+cfvtool/private$<0:>"
        LIBRARY_OUTPUT_DIRECTORY "${PROJECT_BINARY_DIR}/matlab/+cfvtool/private$<0:>")
    file(GLOB matlab_files CONFIGURE_DEPENDS RELATIVE "${CMAKE_CURRENT_SOURCE_DIR}/matlab/+cfvtool"
        matlab/+cfvtool/*.m matlab/+cfvtool/private/*.m)
    foreach(file IN LISTS matlab_files)
        configure_file("matlab/+cfvtool/${file}" "${PROJECT_BINARY_DIR}/matlab/+cfvtool/${file}" COPYONLY)
    endforeach()

    foreach(script test_cfvtool example)
        add_test(NAME Matlab_${script}
            COMMAND "${Matlab_MAIN_PROGRAM}" -batch
                "addpath('${PROJECT_BINARY_DIR}/matlab', '${CMAKE_CURRENT_SOURCE_DIR}/matlab'); ${script}")
    endforeach()
endif()

# Julia package CFVTool, in <build folder>/julia
if(CFVTOOL_BUILD_JULIA)
    set(julia_folder "${PROJECT_BINARY_DIR}/julia/CFVTool")
    add_library(cfvtool_julia SHARED julia/cfvtool_julia.cpp)
    target_link_libraries(cfvtool_julia PRIVATE CFVTool)
    if(CFVTOOL_ENABLE_FLUID_PROPERTIES)
        target_compile_definitions(cfvtool_julia PRIVATE CFVTOOL_ENABLE_FLUID_PROPERTIES)
    endif()
    if(MINGW)
        # Julia brings its own, possibly older, C++ library.
        target_link_options(cfvtool_julia PRIVATE -static)
    endif()
    set_target_properties(cfvtool_julia PROPERTIES
        PREFIX "" OUTPUT_NAME libcfvtool_julia
        RUNTIME_OUTPUT_DIRECTORY "${julia_folder}/lib$<0:>"
        LIBRARY_OUTPUT_DIRECTORY "${julia_folder}/lib$<0:>")
    file(GLOB_RECURSE julia_files CONFIGURE_DEPENDS RELATIVE "${CMAKE_CURRENT_SOURCE_DIR}/julia/CFVTool" julia/CFVTool/*)
    foreach(file IN LISTS julia_files)
        configure_file("julia/CFVTool/${file}" "${julia_folder}/${file}" COPYONLY)
    endforeach()
    string(REPLACE ";" "\n" folders "${CFVTOOL_RUNTIME_DIRS}")
    file(WRITE "${julia_folder}/lib/runtime_folders.txt" "${folders}\n")

    # Only the tests need Julia itself. On Windows, it is usually an app alias.
    find_program(JULIA_EXECUTABLE julia HINTS "$ENV{LOCALAPPDATA}/Microsoft/WindowsApps")
    if(JULIA_EXECUTABLE)
        foreach(script test_cfvtool example)
            add_test(NAME Julia_${script}
                COMMAND "${JULIA_EXECUTABLE}" --startup-file=no -e
                    "push!(LOAD_PATH, raw\"${PROJECT_BINARY_DIR}/julia\"); include(raw\"${CMAKE_CURRENT_SOURCE_DIR}/julia/${script}.jl\")")
        endforeach()
    else()
        message(STATUS "julia was not found: the Julia package is built without its tests (set JULIA_EXECUTABLE)")
    endif()
endif()

get_property(tests DIRECTORY PROPERTY TESTS)
if(CFVTOOL_RUNTIME_DIRS AND tests)
    set(path ${CFVTOOL_RUNTIME_DIRS} $ENV{PATH})
    string(REPLACE ";" "\\;" path "${path}")
    set_tests_properties(${tests} PROPERTIES ENVIRONMENT "PATH=${path}")
endif()
