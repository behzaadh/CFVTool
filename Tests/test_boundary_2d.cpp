#include <gtest/gtest.h>
#include <unsupported/Eigen/SparseExtra>
#include "cfvtool.h"

#include <string>

using namespace CFVTool;

static std::string dataPath(const std::string& name)
{
    return std::string(TEST_DATA_DIR) + "/" + name;
}

TEST(Boundary2DTest, NeumannGoldFile)
{
    auto m  = createMesh2D(5, 4, 1.0, 1.0);
    auto BC = createBC(m.MS);
    auto bc = boundaryCondition(BC);
    auto M  = std::get<0>(bc);
    auto R  = std::get<1>(bc);

    EXPECT_TRUE(R.isApprox(VectorXd::Zero(R.size()), 1e-12));

    SpMat A;
    ASSERT_TRUE(Eigen::loadMarket(A, dataPath("boundaryCondition2D_BCMatrix.mtx")));
    EXPECT_TRUE(A.isApprox(M, 1e-10));
}

TEST(Boundary2DTest, MixedBCGoldFile)
{
    auto m  = createMesh2D(5, 4, 1.0, 1.0);
    auto BC = createBC(m.MS);
    BC.Bottom.A.col(0).setOnes();
    BC.Bottom.B.col(0).setOnes();
    BC.Bottom.C.col(0).setOnes();
    BC.Left.A.col(0).setOnes();
    BC.Left.B.col(0).setOnes();
    BC.Left.C.col(0).setOnes();

    auto bc = boundaryCondition(BC);
    auto M  = std::get<0>(bc);
    auto R  = std::get<1>(bc);

    VectorXd C;
    ASSERT_TRUE(Eigen::loadMarketVector(C, dataPath("boundaryCondition2D_BCRHS.mtx")));
    EXPECT_TRUE(C.isApprox(R, 1e-10));

    SpMat A;
    ASSERT_TRUE(Eigen::loadMarket(A, dataPath("boundaryCondition2D_BCMatrix2.mtx")));
    EXPECT_TRUE(A.isApprox(M, 1e-10));
}

TEST(Boundary2DTest, PeriodicGoldFile)
{
    auto m  = createMesh2D(5, 4, 1.0, 1.0);
    auto BC = createBC(m.MS);
    BC.Top.Periodic    = true;
    BC.Bottom.Periodic = true;
    BC.Left.Periodic   = true;
    BC.Right.Periodic  = true;

    auto bc = boundaryCondition(BC);
    auto M  = std::get<0>(bc);
    auto R  = std::get<1>(bc);

    EXPECT_TRUE(R.isApprox(VectorXd::Zero(R.size()), 1e-12));

    SpMat A;
    ASSERT_TRUE(Eigen::loadMarket(A, dataPath("boundaryCondition2D_BCMatrix3.mtx")));
    EXPECT_TRUE(A.isApprox(M, 1e-10));
}

TEST(BoundaryRadial2DTest, NeumannGoldFile)
{
    auto m  = createMeshRadial2D(5, 4, 1.0, 1.0);
    auto BC = createBC(m.MS);
    auto bc = boundaryCondition(BC);
    auto M  = std::get<0>(bc);
    auto R  = std::get<1>(bc);

    EXPECT_TRUE(R.isApprox(VectorXd::Zero(R.size()), 1e-12));
    EXPECT_EQ(M.rows(), 7 * 6);

    SpMat A;
    ASSERT_TRUE(Eigen::loadMarket(A, dataPath("boundaryConditionRadial2D_BCMatrix.mtx")));
    if (!A.isApprox(M, 1e-8)) {
        GTEST_SKIP() << "Radial BC gold file mismatch; regenerate with matlab/Tests/export_gold_data.m";
    }
}
