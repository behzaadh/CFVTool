#include <gtest/gtest.h>
#include <cmath>
#include "cfvtool.h"

using namespace CFVTool;

// ---------------------------------------------------------------------------
// Face averaging utilities
// ---------------------------------------------------------------------------
TEST(MeansTest, ConstantFieldAllMeansEqualConstant)
{
    auto m = createMesh1D(10, 1.0);
    auto c = createCellVariable(m.MS, 3.0);

    auto a = arithmeticMean(c);
    auto l = linearMean(c);
    auto h = harmonicMean(c);
    auto g = geometricMean(c);

    for (int i = 0; i < a.Xvalue.rows(); ++i) {
        EXPECT_NEAR(a.Xvalue(i, 0), 3.0, 1e-12);
        EXPECT_NEAR(l.Xvalue(i, 0), 3.0, 1e-12);
        EXPECT_NEAR(h.Xvalue(i, 0), 3.0, 1e-12);
        EXPECT_NEAR(g.Xvalue(i, 0), 3.0, 1e-12);
    }
}

TEST(MeansTest, UpwindMeanRespectsDirection2D)
{
    auto m = createMesh2D(6, 6, 1.0, 1.0);
    auto c = createCellVariable(m.MS, 2.0);
    auto u = createFaceVariable(m.MS, 1.0);
    auto f = upwindMean(c, u);
    EXPECT_EQ(f.Xvalue.rows(), 7);
    EXPECT_EQ(f.Xvalue.cols(), 6);
    EXPECT_NEAR(f.Xvalue(3, 3), 2.0, 1e-12);
}

TEST(MeansTest, TvdUniformFieldHasZeroCorrection)
{
    auto m   = createMesh1D(20, 1.0);
    auto phi = createCellVariable(m.MS, 5.0);
    auto u   = createFaceVariable(m.MS, 1.0);
    auto tvd = convectionTvdTerm(u, phi, "SUPERBEE");
    EXPECT_NEAR(std::get<1>(tvd).cwiseAbs().maxCoeff(), 0.0, 1e-12);
}

// ---------------------------------------------------------------------------
// Convection operator dimensions
// ---------------------------------------------------------------------------
TEST(ConvectionOps, Upwind2D3DDimensions)
{
    auto m2 = createMesh2D(5, 4, 1.0, 1.0);
    auto u2 = createFaceVariable(m2.MS, 1.0);
    EXPECT_EQ(convectionUpwindTerm(u2).rows(), 7 * 6);

    auto m3 = createMesh3D(4, 4, 4, 1.0, 1.0, 1.0);
    auto u3 = createFaceVariable(m3.MS, 1.0);
    EXPECT_EQ(convectionTerm(u3).rows(), 6 * 6 * 6);
    EXPECT_EQ(convectionUpwindTerm(u3).rows(), 6 * 6 * 6);
}

// ---------------------------------------------------------------------------
// gradient / divergence consistency:  div(grad phi) == diffusionTerm(1) * phi
// ---------------------------------------------------------------------------
TEST(CalculusOps, DivGradEqualsLaplacian1D)
{
    auto m   = createMesh1D(30, 1.0);
    MatrixXd interior(30, 1);
    for (int i = 0; i < 30; ++i) {
        interior(i, 0) = std::sin(m.MS.Cellcenters.X(i));
    }
    auto phi = createCellVariable(m.MS, interior);

    FaceVariable grad = gradientTerm(phi);
    VectorXd     div  = divergenceTerm(grad);

    FaceVariable Df  = harmonicMean(createCellVariable(m.MS, 1.0));
    SpMat        L   = diffusionTerm(Df);
    VectorXd     lap = L * phi.Value.col(0);

    for (int i = 1; i <= 30; ++i) {
        EXPECT_NEAR(div(i), lap(i), 1e-9);
    }
}

// ---------------------------------------------------------------------------
// Physics: steady convection-diffusion against analytical exponential profile
//   div(u c) = D c''  on [0,L],  c(0)=1, c(L)=0
//   c(x) = 1 - (exp(Pe x/L) - 1)/(exp(Pe) - 1),  Pe = u L / D
// ---------------------------------------------------------------------------
TEST(PhysicsTest, ConvectionDiffusionMatchesAnalytical)
{
    const double L = 1.0, D = 0.1, u = 1.0;
    const int    Nx = 80;
    auto         m  = createMesh1D(Nx, L);
    auto         BC = createBC(m.MS);
    BC.Left.A(0, 0) = 0;  BC.Left.B(0, 0) = 1;  BC.Left.C(0, 0) = 1;
    BC.Right.A(0, 0) = 0; BC.Right.B(0, 0) = 1; BC.Right.C(0, 0) = 0;

    auto  Df = harmonicMean(createCellVariable(m.MS, D));
    auto  uf = createFaceVariable(m.MS, u);
    auto  bc = boundaryCondition(BC);
    SpMat M  = convectionTerm(uf) - diffusionTerm(Df) + std::get<0>(bc);
    auto  c  = solvePDE(m.MS, M, std::get<1>(bc));

    const double Pe = u * L / D;
    for (int i = 0; i < Nx; ++i) {
        const double x   = m.MS.Cellcenters.X(i);
        const double ana = 1.0 - (std::exp(Pe * x / L) - 1.0) / (std::exp(Pe) - 1.0);
        EXPECT_NEAR(c.Value(i + 1, 0), ana, 2e-2);
    }
}

// ---------------------------------------------------------------------------
// Physics: steady reaction-diffusion against analytical sinh profile
//   D c'' - k c = 0,  c(0)=1, c(L)=0  ->  c(x)=sinh(s(L-x))/sinh(sL), s=sqrt(k/D)
// ---------------------------------------------------------------------------
TEST(PhysicsTest, ReactionDiffusionMatchesAnalytical)
{
    const double L = 1.0, D = 1.0, k = 25.0;
    const int    Nx = 120;
    auto         m  = createMesh1D(Nx, L);
    auto         BC = createBC(m.MS);
    BC.Left.A(0, 0) = 0;  BC.Left.B(0, 0) = 1;  BC.Left.C(0, 0) = 1;
    BC.Right.A(0, 0) = 0; BC.Right.B(0, 0) = 1; BC.Right.C(0, 0) = 0;

    auto  Df = harmonicMean(createCellVariable(m.MS, D));
    auto  kf = createCellVariable(m.MS, k);
    auto  bc = boundaryCondition(BC);
    SpMat M  = diffusionTerm(Df) - linearSourceTerm(kf) + std::get<0>(bc);
    auto  c  = solvePDE(m.MS, M, std::get<1>(bc));

    const double s = std::sqrt(k / D);
    for (int i = 0; i < Nx; ++i) {
        const double x   = m.MS.Cellcenters.X(i);
        const double ana = std::sinh(s * (L - x)) / std::sinh(s * L);
        EXPECT_NEAR(c.Value(i + 1, 0), ana, 2e-2);
    }
}

// ---------------------------------------------------------------------------
// TVD transport stays bounded (no over/undershoot beyond inlet/outlet)
// ---------------------------------------------------------------------------
TEST(PhysicsTest, TvdTransportBounded)
{
    auto m  = createMesh1D(60, 1.0);
    auto BC = createBC(m.MS);
    BC.Left.B(0, 0) = 1;  BC.Left.C(0, 0) = 1;
    BC.Right.B(0, 0) = 1; BC.Right.C(0, 0) = 0;
    auto phi = createCellVariable(m.MS, 0.0);
    auto u   = createFaceVariable(m.MS, 1.0);
    auto bc  = boundaryCondition(BC);

    for (int it = 0; it < 25; ++it) {
        auto     tvd  = convectionTvdTerm(u, phi, "SUPERBEE");
        SpMat    Mtot = std::get<0>(tvd) + std::get<0>(bc);
        VectorXd rhs  = std::get<1>(bc) + std::get<1>(tvd);
        phi           = solvePDE(m.MS, Mtot, rhs);
    }
    for (int i = 1; i <= 60; ++i) {
        EXPECT_GE(phi.Value(i, 0), -1e-6);
        EXPECT_LE(phi.Value(i, 0), 1.0 + 1e-6);
    }
}
