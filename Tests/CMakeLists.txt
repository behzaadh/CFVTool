### tests
project(TestCFVTool CXX C)

# source
SET(TestCFVTool_SOURCES
    main.cpp
)

# test executable
add_executable(TestCFVTool ${TestCFVTool_SOURCES})

# copy the original file to the executable path
configure_file("${CMAKE_CURRENT_SOURCE_DIR}/boundaryCondition2D_BCMatrix.mtx"
    "${CMAKE_CURRENT_BINARY_DIR}/boundaryCondition2D_BCMatrix.mtx" COPYONLY)
configure_file("${CMAKE_CURRENT_SOURCE_DIR}/boundaryCondition2D_BCMatrix2.mtx"
    "${CMAKE_CURRENT_BINARY_DIR}/boundaryCondition2D_BCMatrix2.mtx" COPYONLY)
configure_file("${CMAKE_CURRENT_SOURCE_DIR}/boundaryCondition2D_BCMatrix3.mtx"
    "${CMAKE_CURRENT_BINARY_DIR}/boundaryCondition2D_BCMatrix3.mtx" COPYONLY)
configure_file("${CMAKE_CURRENT_SOURCE_DIR}/boundaryCondition2D_BCRHS.mtx"
    "${CMAKE_CURRENT_BINARY_DIR}/boundaryCondition2D_BCRHS.mtx" COPYONLY)
configure_file("${CMAKE_CURRENT_SOURCE_DIR}/boundaryConditionRadial2D_BCMatrix.mtx"
    "${CMAKE_CURRENT_BINARY_DIR}/boundaryConditionRadial2D_BCMatrix.mtx" COPYONLY)
configure_file("${CMAKE_CURRENT_SOURCE_DIR}/boundaryConditionRadial2D_BCMatrix2.mtx"
    "${CMAKE_CURRENT_BINARY_DIR}/boundaryConditionRadial2D_BCMatrix2.mtx" COPYONLY)
configure_file("${CMAKE_CURRENT_SOURCE_DIR}/boundaryConditionRadial2D_BCMatrix3.mtx"
    "${CMAKE_CURRENT_BINARY_DIR}/boundaryConditionRadial2D_BCMatrix3.mtx" COPYONLY)
configure_file("${CMAKE_CURRENT_SOURCE_DIR}/boundaryConditionRadial2D_BCRHS.mtx"
    "${CMAKE_CURRENT_BINARY_DIR}/boundaryConditionRadial2D_BCRHS.mtx" COPYONLY)

message("EEEEEEE:" ${CMAKE_CURRENT_BINARY_DIR})

# add created library
target_link_libraries(TestCFVTool CFVTool Eigen3::Eigen)

# test compile and run
add_test(TestCompileAndRun TestCFVTool)

