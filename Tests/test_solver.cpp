#include <gtest/gtest.h>
#include "cfvtool.h"

using namespace CFVTool;

TEST(SolverTest, ReadmeDiffusion1D)
{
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

    auto D  = createCellVariable(m.MS, 1.0);
    auto Df = harmonicMean(D);
    auto Mdiff = diffusionTerm(Df);
    auto bc    = boundaryCondition(BC);
    auto Mbc   = std::get<0>(bc);
    auto RHSbc = std::get<1>(bc);

    SpMat M = Mdiff + Mbc;
  VectorXd RHS = RHSbc;
    auto     c   = solvePDE(m.MS, M, RHS);

    EXPECT_NEAR(c.Value(1, 0), 1.0, 0.05);
    EXPECT_NEAR(c.Value(Nx, 0), 0.0, 0.05);
}

TEST(SolverTest, ConvectionDiffusion1D)
{
    auto m  = createMesh1D(50, 1.0);
    auto BC = createBC(m.MS);
    BC.Left.B(0, 0)  = 1;
    BC.Left.C(0, 0)  = 1;
    BC.Right.B(0, 0) = 1;
    BC.Right.C(0, 0) = 0;
    auto Df  = harmonicMean(createCellVariable(m.MS, 0.01));
    auto u   = createFaceVariable(m.MS, 1.0);
    auto Mc  = convectionTerm(u);
    auto Md  = diffusionTerm(Df);
    auto bc  = boundaryCondition(BC);
    SpMat Mtotal = Md + Mc + std::get<0>(bc);
    auto c = solvePDE(m.MS, Mtotal, std::get<1>(bc));
    exportVtu(m.MS, c, "test_output.vtu");
    EXPECT_FALSE(std::isnan(c.Value(1, 0)));
}
