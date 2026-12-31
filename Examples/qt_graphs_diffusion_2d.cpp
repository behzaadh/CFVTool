// Interactive Qt Graphs surface map for 2D diffusion.
// CTest: headless widget build. Interactive: set CFVTOOL_QT_SHOW=1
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

    auto m  = createMesh2D(20, 20, 1.0, 1.0);
    auto BC = createBC(m.MS);
    BC.Left.B.col(0).setOnes();
    BC.Left.C.col(0).setOnes();
    BC.Right.B.col(0).setOnes();
    BC.Right.C.col(0).setZero();

    auto Dface = harmonicMean(createCellVariable(m.MS, 1.0));
    auto bc    = boundaryCondition(BC);
    SpMat Mtotal = diffusionTerm(Dface) + std::get<0>(bc);
    auto  c      = solvePDE(m.MS, Mtotal, std::get<1>(bc));

    const auto interior = interiorValues(c);
    std::cout << "phi min=" << interior.minCoeff() << " max=" << interior.maxCoeff() << '\n';

#ifdef CFVTOOL_QT_GRAPHS
    if (std::getenv("CFVTOOL_QT_SHOW")) {
        std::cout << "Opening Qt Graphs surface (close to exit)...\n";
        return showScalarFieldQt(m.MS, c, "Diffusion 2D", QtPlotStyle::Surface2D);
    }

    ::QWidget* plot = createScalarFieldPlotWidget(m.MS, c, "Diffusion 2D", QtPlotStyle::Surface2D);
    if (!plot) {
        std::cerr << "Qt plot widget creation failed\n";
        return 1;
    }
    delete plot;
    std::cout << "Qt Graphs 2D surface OK (headless). Set CFVTOOL_QT_SHOW=1 to open GUI.\n";
#else
    std::cerr << "Rebuild with -DCFVTOOL_ENABLE_QT_GRAPHS=ON\n";
    return 1;
#endif
    return 0;
}
