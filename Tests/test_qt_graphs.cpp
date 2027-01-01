#include <gtest/gtest.h>

#include "cfvtool.h"
#include "visualization/qt/QtGraphsViewer.hpp"

#include <QApplication>
#include <QColor>
#include <QImage>
#include <QPixmap>
#include <QVariant>
#include <QWidget>

#include <algorithm>
#include <cmath>
#include <set>
#include <stdexcept>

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
        BC.Left.A.setZero();
        BC.Left.B.setOnes();
        BC.Left.C.setOnes();
        BC.Right.A.setZero();
        BC.Right.B.setOnes();

        auto Dface = harmonicMean(createCellVariable(m.MS, 1.0));
        auto bc = boundaryCondition(BC);
        SpMat Mtotal = diffusionTerm(Dface) + std::get<0>(bc);
        return solvePDE(m.MS, Mtotal, std::get<1>(bc));
    }

    // Show the plot and check that Qt Graphs loaded it and drew something. The "offscreen" platform,
    // which CTest uses, cannot draw 3D; set QT_QPA_PLATFORM=windows to check that as well.
    void expectDrawn(::QWidget *plot, bool is3D)
    {
        ASSERT_NE(plot, nullptr);
        plot->show();
        for (int i = 0; i < 20; ++i)
        {
            QApplication::processEvents(QEventLoop::AllEvents, 20);
        }
        QWidget *view = nullptr;
        for (QWidget *child : plot->findChildren<QWidget *>())
        {
            if (child->inherits("QQuickWidget"))
            {
                view = child;
            }
        }
        ASSERT_NE(view, nullptr);
        EXPECT_EQ(view->property("status").toInt(), 1) << "1 means ready";

        if (is3D && QApplication::platformName() == "offscreen")
        {
            return;
        }
        const QImage image = plot->grab().toImage();
        std::set<QRgb> colors;
        for (int y = 0; y < image.height(); y += 2)
        {
            for (int x = 0; x < image.width(); x += 2)
            {
                colors.insert(image.pixel(x, y));
            }
        }
        // An empty 3D graph already has gray walls and labels, so look for the colours of the surface.
        const auto colored = std::count_if(colors.begin(), colors.end(), [](QRgb c)
                                           { return QColor(c).saturation() > 100; });
        EXPECT_GT(colored, 0) << "the plot is empty";
    }

} // namespace

TEST(QtGraphs, LinePlotWidgetBuilds)
{
    using namespace CFVTool;

    const unsigned int Nx = 20;
    auto m = createMesh1D(Nx, 50.0);
    auto c = solveDiffusion1D(Nx, 50.0);

    ::QWidget *plot = createScalarFieldPlotWidget(m.MS, c, "test 1D", QtPlotStyle::Line1D);
    expectDrawn(plot, false);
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
    expectDrawn(plot, true);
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

TEST(QtGraphs, Diffusion2DSolutionMatchesDirichlet)
{
    const int N = 10;
    const auto c = solveDiffusion2D(N, N);
    for (int j = 1; j <= N; ++j)
    {
        EXPECT_NEAR(c.Value(1, j), 1.0 - 0.5 / N, 1e-9);
        EXPECT_NEAR(c.Value(N, j), 0.5 / N, 1e-9);
    }
}

TEST(QtGraphs, SurfaceOfOtherMeshes)
{
    using namespace CFVTool;

    // A 3D mesh shows its middle layer; an all-equal field must work too.
    for (const MeshStructure &mesh : {createMesh3D(4, 5, 6, 1.0, 1.0, 1.0).MS, createMeshRadial2D(4, 5, 1.0, 1.0).MS})
    {
        ::QWidget *plot = createScalarFieldPlotWidget(mesh, createCellVariable(mesh, 2.0));
        expectDrawn(plot, true);
        delete plot;
    }
}

TEST(QtGraphs, SurfaceNeedsTwoCells)
{
    using namespace CFVTool;
    const auto mesh = createMesh1D(5, 1.0).MS;
    EXPECT_THROW(createScalarFieldPlotWidget(mesh, createCellVariable(mesh, 1.0), "", QtPlotStyle::Surface2D), std::invalid_argument);
}
