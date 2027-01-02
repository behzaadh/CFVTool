cmake_minimum_required(VERSION 3.14)

# Build an example and run it as a test. Further arguments are cases, as "case:fraction"; each one
# becomes its own test with the two values as command line arguments.
function(cfvtool_example name src)
    add_executable(${name} ${src})
    target_link_libraries(${name} PRIVATE CFVTool)
    target_include_directories(${name} PRIVATE "${PROJECT_SOURCE_DIR}/src")
    file(MAKE_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}/output")
    if(NOT ARGN)
        add_test(NAME ${name} COMMAND ${name}
            WORKING_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}")
    endif()
    foreach(case IN LISTS ARGN)
        string(REPLACE ":" ";" arguments "${case}")
        list(GET arguments 0 label)
        add_test(NAME ${name}_${label} COMMAND ${name} ${arguments}
            WORKING_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}")
    endforeach()
endfunction()

cfvtool_example(diffusion_tutorial_1d diffusion_tutorial_1d.cpp)
cfvtool_example(diffusion_tutorial_2d diffusion_tutorial_2d.cpp)
cfvtool_example(diffusion_tutorial_3d diffusion_tutorial_3d.cpp)
cfvtool_example(diffusion_dirichlet diffusion_dirichlet.cpp)
cfvtool_example(poisson_example poisson_example.cpp)
cfvtool_example(convection_diffusion_1d convection_diffusion_1d.cpp)
cfvtool_example(convection_tvd convection_tvd.cpp)
cfvtool_example(convection_diffusion_transient_1d convection_diffusion_transient_1d.cpp)
cfvtool_example(variables_in_space variables_in_space.cpp)
cfvtool_example(diffusion_spherical_1d diffusion_spherical_1d.cpp)
cfvtool_example(diffusion_radial_2d diffusion_radial_2d.cpp)
cfvtool_example(diffusion_explicit diffusion_explicit.cpp)
cfvtool_example(convection_diffusion_2d convection_diffusion_2d.cpp)
cfvtool_example(heat_conduction_fin heat_conduction_fin.cpp)
cfvtool_example(tracer_tvd tracer_tvd.cpp)
cfvtool_example(wave_equation_1d wave_equation_1d.cpp)
cfvtool_example(convection_diffusion_3d convection_diffusion_3d.cpp)
cfvtool_example(reaction_diffusion_1d reaction_diffusion_1d.cpp)
cfvtool_example(diffusion_1d_spherical_transient diffusion_1d_spherical_transient.cpp)
cfvtool_example(heat_transfer_1d heat_transfer_1d.cpp)
cfvtool_example(phase_change_enthalpy phase_change_enthalpy.cpp)
cfvtool_example(channel_flow channel_flow.cpp)
cfvtool_example(lid_driven_cavity lid_driven_cavity.cpp)
cfvtool_example(acidizing_core_flood acidizing_core_flood.cpp)
# The full runs take minutes, so the tests cover the first part of the simulated time.
cfvtool_example(two_phase_implicit two_phase_implicit.cpp
    line:1 heterogeneous:0.01 tvd:0.001 central:0.0003 well_pattern:0.0002 capillary:0.02 block:0.05
    wettability:0.03)
cfvtool_example(two_phase_impes two_phase_impes.cpp
    waterflood:0.05 block:0.05 cylinder:0.3 core:0.05 core_mixed_wet:0.05 cylinder_mixed_wet:0.02)
cfvtool_example(fractured_reservoir fractured_reservoir.cpp
    pressure:0.03 flow_rate:0.02 single_phase:0.3)
cfvtool_example(low_salinity_1d low_salinity_1d.cpp)
cfvtool_example(capillary_pressure_fit capillary_pressure_fit.cpp)
cfvtool_example(coupled_domains coupled_domains.cpp)
cfvtool_example(solver_comparison solver_comparison.cpp)

if(CFVTOOL_ENABLE_QT_GRAPHS)
    function(cfvtool_qt_example name src)
        add_executable(${name} ${src})
        target_link_libraries(${name} PRIVATE CFVTool CFVToolQtGraphs)
        target_include_directories(${name} PRIVATE "${PROJECT_SOURCE_DIR}/src")
        file(MAKE_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}/output")
        add_test(NAME ${name}
            COMMAND ${CMAKE_COMMAND} -E env
                "QT_QPA_PLATFORM=offscreen"
                "PATH=${CFVTOOL_QT_BIN_DIR};${CFVTOOL_RUNTIME_DIRS};$ENV{PATH}"
                $<TARGET_FILE:${name}>)
        set_tests_properties(${name} PROPERTIES
            WORKING_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}")
    endfunction()

    cfvtool_qt_example(qt_graphs_diffusion_1d qt_graphs_diffusion_1d.cpp)
    cfvtool_qt_example(qt_graphs_diffusion_2d qt_graphs_diffusion_2d.cpp)
endif()

cfvtool_set_test_path()
