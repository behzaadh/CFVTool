#include <gtest/gtest.h>
#include "cfvtool.h"

using namespace CFVTool;

TEST(Boundary1DTest, NeumannDefault)
{
    auto m  = createMesh1D(10, 1.0);
    auto BC = createBC(m.MS);
    auto bc = boundaryCondition(BC);
    auto M  = std::get<0>(bc);
    auto R  = std::get<1>(bc);

    EXPECT_EQ(M.rows(), 12);
    EXPECT_TRUE(R.isApprox(VectorXd::Zero(12), 1e-12));
}

TEST(Boundary1DTest, DirichletRobinForm)
{
    auto m  = createMesh1D(10, 1.0);
    auto BC = createBC(m.MS);
    BC.Left.A(0, 0)  = 0;
    BC.Left.B(0, 0)  = 1;
    BC.Left.C(0, 0)  = 1;
    BC.Right.A(0, 0) = 0;
    BC.Right.B(0, 0) = 1;
    BC.Right.C(0, 0) = 0;

    auto bc = boundaryCondition(BC);
    auto M  = std::get<0>(bc);
    auto R  = std::get<1>(bc);

    // Robin BC discretization: a*dphi/dn + b*phi = c
    EXPECT_NEAR(M.coeff(0, 0), -0.5, 1e-12);
    EXPECT_NEAR(M.coeff(0, 1), -0.5, 1e-12);
    EXPECT_NEAR(R(0), -1.0, 1e-12);
    EXPECT_NEAR(M.coeff(11, 11), 0.5, 1e-12);
    EXPECT_NEAR(M.coeff(11, 10), 0.5, 1e-12);
    EXPECT_NEAR(R(11), 0.0, 1e-12);
}

TEST(Boundary1DTest, Periodic)
{
    auto m  = createMesh1D(10, 1.0);
    auto BC = createBC(m.MS);
    BC.Left.Periodic  = true;
    BC.Right.Periodic = true;

    auto bc = boundaryCondition(BC);
    auto M  = std::get<0>(bc);

    EXPECT_NEAR(M.coeff(0, 0), 1.0, 1e-12);
    EXPECT_NEAR(M.coeff(0, 10), -1.0, 1e-12);
    EXPECT_NEAR(M.coeff(11, 0), 1.0, 1e-12);
    EXPECT_NEAR(M.coeff(11, 10), -1.0, 1e-12);
}
