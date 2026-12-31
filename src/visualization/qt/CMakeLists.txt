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

# Qt DLL directory, used by CTest in Tests/ and Examples/
get_filename_component(CFVTOOL_QT_BIN_DIR "${Qt6Core_DIR}/../../../bin" ABSOLUTE)
set(CFVTOOL_QT_BIN_DIR "${CFVTOOL_QT_BIN_DIR}" CACHE INTERNAL "Qt runtime directory for CTest")

install(TARGETS CFVToolQtGraphs ARCHIVE DESTINATION lib)
install(FILES QtGraphsViewer.hpp DESTINATION include/CFVTool/visualization/qt)
