#include <gtest/gtest.h>
#include "cfvtool.h"

using namespace CFVTool;

static void runDiffusionPipeline(const MeshStructure& mesh)
{
    auto BC = createBC(mesh);
    if (mesh.Dims[1] <= 1) {
        BC.Left.B(0, 0)  = 1;
        BC.Left.C(0, 0)  = 1;
        BC.Right.B(0, 0) = 1;
        BC.Right.C(0, 0) = 0;
    }
    auto D  = createCellVariable(mesh, 1.0);
    auto Df = harmonicMean(D);
    auto Mdiff = diffusionTerm(Df);
    auto bc    = boundaryCondition(BC);
    auto M     = Mdiff + std::get<0>(bc);
    auto c     = solvePDE(mesh, M, std::get<1>(bc));
    EXPECT_GT(c.Value.size(), 0);
}

TEST(IntegrationTest, UniformMeshesDiffusionSolve)
{
    const double L = 1.0;
    const int    N = 5;

    {
        auto m = createMesh1D(N, L);
        EXPECT_DOUBLE_EQ(m.MS.Dimension, eCartesian_1D);
        runDiffusionPipeline(m.MS);
    }
    {
        auto m = createMesh2D(N, N, L, L);
        EXPECT_DOUBLE_EQ(m.MS.Dimension, eCartesian_2D);
        runDiffusionPipeline(m.MS);
    }
    {
        auto m = createMeshCylindrical1D(N, L);
        EXPECT_DOUBLE_EQ(m.MS.Dimension, eCylindrical_1D);
        runDiffusionPipeline(m.MS);
    }
    {
        auto m = createMeshSpherical1D(N, L);
        EXPECT_DOUBLE_EQ(m.MS.Dimension, eSpherical_1D);
        runDiffusionPipeline(m.MS);
    }
    {
        auto m = createMeshRadial2D(N, N, L, L);
        EXPECT_DOUBLE_EQ(m.MS.Dimension, eRadial_2D);
        runDiffusionPipeline(m.MS);
    }
}
