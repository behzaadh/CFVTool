# Qt needs a newer CMake than the core library (Qt 6.12 supports 3.25 and later).
cmake_minimum_required(VERSION 3.25)

find_package(Qt6 6.8 REQUIRED COMPONENTS Widgets Quick QuickWidgets Qml Graphs)

add_library(CFVToolQtGraphs STATIC
    QtGraphsViewer.cpp
)

target_link_libraries(CFVToolQtGraphs
    PUBLIC
        CFVTool
        Qt6::Widgets
    PRIVATE
        Qt6::Quick
        Qt6::QuickWidgets
        Qt6::Qml
        Qt6::Graphs
)

target_compile_definitions(CFVToolQtGraphs PUBLIC CFVTOOL_QT_GRAPHS)

# PATH for the tests in Tests/ and Examples/. Windows searches it for the DLLs of Qt and MKL. Other
# systems find the libraries without it (RPATH), and separate the folders with ":" instead of ";".
set(path "$ENV{PATH}")
if(WIN32)
    get_filename_component(qt_bin_dir "${Qt6Core_DIR}/../../../bin" ABSOLUTE)
    set(path "${qt_bin_dir};${CFVTOOL_RUNTIME_DIRS};${path}")
endif()
set(CFVTOOL_QT_TEST_PATH "${path}" CACHE INTERNAL "PATH of the Qt tests")

install(TARGETS CFVToolQtGraphs ARCHIVE DESTINATION lib)
install(FILES QtGraphsViewer.hpp DESTINATION include/CFVTool/visualization/qt)
