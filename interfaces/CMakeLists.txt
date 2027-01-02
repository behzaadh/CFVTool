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
    if(CFVTOOL_ENABLE_FLUID_PROPERTIES)
        target_compile_definitions(cfvtool4py PRIVATE CFVTOOL_ENABLE_FLUID_PROPERTIES)
    endif()
    if(MINGW)
        # Python does not search the PATH for the DLLs of MinGW.
        target_link_options(cfvtool4py PRIVATE -static)
        if(CFVTOOL_ENABLE_OPENMP)
            # OpenMP stays a DLL, in the folder of the compiler. __init__.py adds these folders.
            get_filename_component(compiler_folder "${CMAKE_CXX_COMPILER}" DIRECTORY)
            list(APPEND CFVTOOL_RUNTIME_DIRS "${compiler_folder}")
        endif()
    endif()
    # The empty expression stops Visual Studio from adding a folder per configuration.
    set_target_properties(cfvtool4py PROPERTIES
        OUTPUT_NAME _cfvtool4py
        LIBRARY_OUTPUT_DIRECTORY "${PROJECT_BINARY_DIR}/python/cfvtool4py$<0:>")
    configure_file(python/cfvtool4py/__init__.py.in "${PROJECT_BINARY_DIR}/python/cfvtool4py/__init__.py" @ONLY)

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
    file(GLOB matlab_files CONFIGURE_DEPENDS matlab/+cfvtool/*.m)
    foreach(file IN LISTS matlab_files)
        get_filename_component(name "${file}" NAME)
        configure_file("${file}" "${PROJECT_BINARY_DIR}/matlab/+cfvtool/${name}" COPYONLY)
    endforeach()

    foreach(script test_cfvtool example)
        add_test(NAME Matlab_${script}
            COMMAND "${Matlab_MAIN_PROGRAM}" -batch
                "addpath('${PROJECT_BINARY_DIR}/matlab', '${CMAKE_CURRENT_SOURCE_DIR}/matlab'); ${script}")
    endforeach()
endif()

cfvtool_set_test_path()
