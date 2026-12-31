find_package(Qt6 6.8 REQUIRED COMPONENTS Core Gui Widgets Quick QuickWidgets Qml Graphs)

set(CMAKE_AUTOMOC ON)

add_library(CFVToolQtGraphs STATIC
    QtGraphsViewer.cpp
)

target_link_libraries(CFVToolQtGraphs
    PUBLIC
        CFVTool
        Qt6::Core
        Qt6::Gui
        Qt6::Widgets
        Qt6::Quick
        Qt6::QuickWidgets
        Qt6::Qml
        Qt6::Graphs
)

target_include_directories(CFVToolQtGraphs
    PUBLIC
        "${CMAKE_CURRENT_SOURCE_DIR}"
        "${CMAKE_SOURCE_DIR}/src"
)

target_compile_definitions(CFVToolQtGraphs PUBLIC CFVTOOL_QT_GRAPHS)

get_filename_component(CFVTOOL_QT_BIN_DIR "${Qt6Core_DIR}/../../../bin" ABSOLUTE)
set(CFVTOOL_QT_BIN_DIR "${CFVTOOL_QT_BIN_DIR}" CACHE INTERNAL "Qt runtime directory for CTest")

install(TARGETS CFVToolQtGraphs ARCHIVE DESTINATION lib)
install(FILES QtGraphsViewer.hpp DESTINATION include/CFVTool/visualization/qt)
