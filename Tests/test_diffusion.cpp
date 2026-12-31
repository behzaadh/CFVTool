#include <gtest/gtest.h>
#include "cfvtool.h"

using namespace CFVTool;

TEST(DiffusionTest, Term1DConstantD)
{
    auto m  = createMesh1D(20, 1.0);
    auto D  = createCellVariable(m.MS, 1.0);
    auto Df = harmonicMean(D);
    auto M  = diffusionTerm(Df);

    EXPECT_EQ(M.rows(), 22);
    EXPECT_GT(M.nonZeros(), 0);
}

TEST(DiffusionTest, Term2D)
{
    auto m  = createMesh2D(5, 4, 1.0, 1.0);
    auto D  = createCellVariable(m.MS, 1.0);
    auto Df = harmonicMean(D);
    auto M  = diffusionTerm(Df);

    EXPECT_EQ(M.rows(), 7 * 6);
}

TEST(DiffusionTest, Term3D)
{
    auto m  = createMesh3D(5, 5, 5, 1.0, 1.0, 1.0);
    auto D  = createCellVariable(m.MS, 1.0);
    auto Df = harmonicMean(D);
    auto M  = diffusionTerm(Df);

    EXPECT_EQ(M.rows(), 7 * 7 * 7);
    EXPECT_EQ(Df.Xvalue.rows(), 6);
    EXPECT_EQ(Df.Xvalue.cols(), 25);
    EXPECT_EQ(Df.Zvalue.cols(), 30);
    EXPECT_GT(M.nonZeros(), 0);
}

TEST(DiffusionTest, Spherical1D)
{
    auto m  = createMeshSpherical1D(10, 1.0);
    auto D  = createCellVariable(m.MS, 1.0);
    auto Df = harmonicMean(D);
    auto M  = diffusionTerm(Df);
    EXPECT_EQ(M.rows(), 12);
}

TEST(ConvectionTest, Term1DBuild)
{
    auto m = createMesh1D(50, 1.0);
    auto u = createFaceVariable(m.MS, 1.0);
    auto M = convectionTerm(u);
    EXPECT_EQ(M.rows(), 52);
    EXPECT_GT(M.nonZeros(), 0);
}

TEST(ConvectionTest, DiffusionPlusConvection)
{
    auto m  = createMesh1D(50, 1.0);
    auto Df = harmonicMean(createCellVariable(m.MS, 0.01));
    auto u  = createFaceVariable(m.MS, 1.0);
    auto M  = diffusionTerm(Df) + convectionTerm(u);
    EXPECT_EQ(M.rows(), 52);
}
