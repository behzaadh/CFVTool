// Interactive Qt Graphs check for 1D diffusion (same problem as diffusion_tutorial_1d).
// CTest: runs headless (no window). Interactive: set CFVTOOL_QT_SHOW=1
#include <cstdlib>
#include <iostream>
#include "cfvtool.h"

#ifdef CFVTOOL_QT_GRAPHS
#include "visualization/qt/QtGraphsViewer.hpp"
#include <QWidget>
#endif

int main()
{
    using namespace CFVTool;

    const int    Nx = 20;
    const double L  = 50.0;
    auto         m  = createMesh1D(Nx, L);
    auto         BC = createBC(m.MS);
    BC.Left.A(0, 0)  = 0;
    BC.Left.B(0, 0)  = 1;
    BC.Left.C(0, 0)  = 1;
    BC.Right.A(0, 0) = 0;
    BC.Right.B(0, 0) = 1;
    BC.Right.C(0, 0) = 0;

    auto Dface = harmonicMean(createCellVariable(m.MS, 1.0));
    auto bc    = boundaryCondition(BC);
    SpMat Mtotal = diffusionTerm(Dface) + std::get<0>(bc);
    auto  c      = solvePDE(m.MS, Mtotal, std::get<1>(bc));

    std::cout << "phi(left)=" << c.Value(1, 0) << " phi(right)=" << c.Value(Nx, 0) << '\n';

#ifdef CFVTOOL_QT_GRAPHS
    if (std::getenv("CFVTOOL_QT_SHOW")) {
        std::cout << "Opening Qt Graphs window (close to exit)...\n";
        return showScalarFieldQt(m.MS, c, "Diffusion 1D", QtPlotStyle::Line1D);
    }

    ::QWidget* plot = createScalarFieldPlotWidget(m.MS, c, "Diffusion 1D", QtPlotStyle::Line1D);
    if (!plot) {
        std::cerr << "Qt plot widget creation failed\n";
        return 1;
    }
    delete plot;
    std::cout << "Qt Graphs 1D plot OK (headless). Set CFVTOOL_QT_SHOW=1 to open GUI.\n";
#else
    std::cerr << "Rebuild with -DCFVTOOL_ENABLE_QT_GRAPHS=ON\n";
    return 1;
#endif
    return 0;
}
