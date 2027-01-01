cmake_minimum_required(VERSION 3.14)

function(cfvtool_example name src)
    add_executable(${name} ${src})
    target_link_libraries(${name} PRIVATE CFVTool)
    target_include_directories(${name} PRIVATE "${PROJECT_SOURCE_DIR}/src")
    file(MAKE_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}/output")
    add_test(NAME ${name} COMMAND ${name}
        WORKING_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}")
endfunction()

cfvtool_example(diffusion_tutorial_1d diffusion_tutorial_1d.cpp)
cfvtool_example(diffusion_tutorial_2d diffusion_tutorial_2d.cpp)
cfvtool_example(diffusion_tutorial_3d diffusion_tutorial_3d.cpp)
cfvtool_example(diffusion_dirichlet diffusion_dirichlet.cpp)
cfvtool_example(poisson_example poisson_example.cpp)
cfvtool_example(convection_diffusion_1d convection_diffusion_1d.cpp)
cfvtool_example(convection_tvd convection_tvd.cpp)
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

if(CFVTOOL_ENABLE_QT_GRAPHS)
    function(cfvtool_qt_example name src)
        add_executable(${name} ${src})
        target_link_libraries(${name} PRIVATE CFVTool CFVToolQtGraphs)
        target_include_directories(${name} PRIVATE "${PROJECT_SOURCE_DIR}/src")
        file(MAKE_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}/output")
        add_test(NAME ${name}
            COMMAND ${CMAKE_COMMAND} -E env
                "QT_QPA_PLATFORM=offscreen"
                "PATH=${CFVTOOL_QT_BIN_DIR};$ENV{PATH}"
                $<TARGET_FILE:${name}>)
        set_tests_properties(${name} PROPERTIES
            WORKING_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}")
    endfunction()

    cfvtool_qt_example(qt_graphs_diffusion_1d qt_graphs_diffusion_1d.cpp)
    cfvtool_qt_example(qt_graphs_diffusion_2d qt_graphs_diffusion_2d.cpp)
endif()
