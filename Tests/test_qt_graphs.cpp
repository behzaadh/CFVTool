#include <gtest/gtest.h>

#include "cfvtool.h"
#include "visualization/qt/QtGraphsViewer.hpp"

#include <QApplication>
#include <QWidget>

#include <cmath>

namespace
{

    CFVTool::CellVariable solveDiffusion1D(unsigned int Nx, double L)
    {
        using namespace CFVTool;
        auto m = createMesh1D(Nx, L);
        auto BC = createBC(m.MS);
        BC.Left.A(0, 0) = 0;
        BC.Left.B(0, 0) = 1;
        BC.Left.C(0, 0) = 1;
        BC.Right.A(0, 0) = 0;
        BC.Right.B(0, 0) = 1;
        BC.Right.C(0, 0) = 0;

        auto Dface = harmonicMean(createCellVariable(m.MS, 1.0));
        auto bc = boundaryCondition(BC);
        SpMat Mtotal = diffusionTerm(Dface) + std::get<0>(bc);
        return solvePDE(m.MS, Mtotal, std::get<1>(bc));
    }

    CFVTool::CellVariable solveDiffusion2D(unsigned int Nx, unsigned int Ny)
    {
        using namespace CFVTool;
        auto m = createMesh2D(Nx, Ny, 1.0, 1.0);
        auto BC = createBC(m.MS);
        BC.Left.B.col(0).setOnes();
        BC.Left.C.col(0).setOnes();
        BC.Right.B.col(0).setOnes();
        BC.Right.C.col(0).setZero();

        auto Dface = harmonicMean(createCellVariable(m.MS, 1.0));
        auto bc = boundaryCondition(BC);
        SpMat Mtotal = diffusionTerm(Dface) + std::get<0>(bc);
        return solvePDE(m.MS, Mtotal, std::get<1>(bc));
    }

} // namespace

TEST(QtGraphs, LinePlotWidgetBuilds)
{
    using namespace CFVTool;

    const unsigned int Nx = 20;
    auto m = createMesh1D(Nx, 50.0);
    auto c = solveDiffusion1D(Nx, 50.0);

    ::QWidget *plot = createScalarFieldPlotWidget(m.MS, c, "test 1D", QtPlotStyle::Line1D);
    ASSERT_NE(plot, nullptr);
    plot->show();
    QApplication::processEvents();
    EXPECT_GT(plot->width(), 0);
    EXPECT_GT(plot->height(), 0);
    delete plot;
}

TEST(QtGraphs, SurfacePlotWidgetBuilds)
{
    using namespace CFVTool;

    const unsigned int Nx = 10;
    const unsigned int Ny = 10;
    auto m = createMesh2D(Nx, Ny, 1.0, 1.0);
    auto c = solveDiffusion2D(Nx, Ny);

    ::QWidget *plot = createScalarFieldPlotWidget(m.MS, c, "test 2D", QtPlotStyle::Surface2D);
    ASSERT_NE(plot, nullptr);
    plot->show();
    QApplication::processEvents();
    EXPECT_GT(plot->width(), 0);
    EXPECT_GT(plot->height(), 0);
    delete plot;
}

TEST(QtGraphs, Diffusion1DSolutionMatchesDirichlet)
{
    using namespace CFVTool;

    const unsigned int Nx = 20;
    auto c = solveDiffusion1D(Nx, 50.0);

    EXPECT_NEAR(c.Value(1, 0), 1.0, 0.05);
    EXPECT_NEAR(c.Value(Nx, 0), 0.0, 0.05);
    EXPECT_NEAR(c.Value(Nx / 2, 0), 0.5, 0.1);
}
