/**
 * @file QtGraphsViewer.hpp
 * @brief Interactive field plots using Qt Graphs (optional build).
 *
 * Enable with CMake: `-DCFVTOOL_ENABLE_QT_GRAPHS=ON` (requires Qt 6.8+ with Graphs).
 */

#ifndef CFVTOOL_QT_GRAPHS_VIEWER_H
#define CFVTOOL_QT_GRAPHS_VIEWER_H

#include "fields/FieldVariables.hpp"
#include <string>

class QWidget;

namespace CFVTool
{

    /**
     * @brief Plot style for `showScalarFieldQt`.
     *
     * - `Auto` — line plot for 1D, 3D surface for 2D/3D slices
     * - `Line1D` — force Qt Graphs line series (1D meshes only)
     * - `Surface2D` — 2D field map: one `LineSeries` per mesh row (\f$\phi\f$ vs \f$x\f$)
     */
    enum class QtPlotStyle
    {
        Auto,
        Line1D,
        Surface2D
    };

    /**
     * @brief Build a Qt Graphs plot widget without showing a window (for tests).
     *
     * Caller owns the returned widget and must delete it (or parent it).
     * Creates `QApplication` if none exists.
     */
    QWidget *createScalarFieldPlotWidget(const MeshStructure &mesh,
                                         const CellVariable &field,
                                         const std::string &title = "CFVTool field",
                                         QtPlotStyle style = QtPlotStyle::Auto);

    /**
     * @brief Display a scalar `CellVariable` in a Qt Graphs window (blocking).
     *
     * Creates a `QApplication` if none exists, shows the plot, and runs the event
     * loop until the window is closed.
     *
     * @return Qt application exit code (typically 0).
     */
    int showScalarFieldQt(const MeshStructure &mesh,
                          const CellVariable &field,
                          const std::string &title = "CFVTool field",
                          QtPlotStyle style = QtPlotStyle::Auto);

} // namespace CFVTool

#endif // CFVTOOL_QT_GRAPHS_VIEWER_H
