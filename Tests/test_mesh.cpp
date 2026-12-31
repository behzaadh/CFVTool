#include <gtest/gtest.h>
#include "cfvtool.h"

using namespace CFVTool;

TEST(MeshTest, CreateMesh1DUniform)
{
    const int    Nx = 10;
    const double Lx = 1.0;
    const double dx = Lx / Nx;
    auto         m  = createMesh1D(Nx, Lx);

    EXPECT_DOUBLE_EQ(m.MS.Dimension, eCartesian_1D);
    EXPECT_EQ(m.MS.Dims[0], Nx);

    for (int i = 0; i < m.MS.Cellsize.X.size(); ++i) {
        EXPECT_NEAR(m.MS.Cellsize.X[i], dx, 1e-12);
    }
    for (int i = 0; i < m.MS.Cellcenters.X.size(); ++i) {
        EXPECT_NEAR(m.MS.Cellcenters.X[i], (i + 1) * dx - dx / 2.0, 1e-12);
    }
}

TEST(MeshTest, Cylindrical1DDimension)
{
    auto m = createMeshCylindrical1D(10, 1.0);
    EXPECT_DOUBLE_EQ(m.MS.Dimension, eCylindrical_1D);
}

TEST(MeshTest, Spherical1DDimension)
{
    auto m = createMeshSpherical1D(10, 1.0);
    EXPECT_DOUBLE_EQ(m.MS.Dimension, eSpherical_1D);
}

TEST(MeshTest, CreateMesh2D)
{
    auto m = createMesh2D(5, 4, 1.0, 1.0);
    EXPECT_DOUBLE_EQ(m.MS.Dimension, eCartesian_2D);
    EXPECT_EQ(m.MS.Dims[0], 5u);
    EXPECT_EQ(m.MS.Dims[1], 4u);
}

TEST(MeshTest, CreateMesh3D)
{
    auto m = createMesh3D(3, 4, 5, 1.0, 1.0, 1.0);
    EXPECT_DOUBLE_EQ(m.MS.Dimension, eCartesian_3D);
}

TEST(MeshTest, Radial2D)
{
    auto m = createMeshRadial2D(5, 4, 1.0, 1.0);
    EXPECT_DOUBLE_EQ(m.MS.Dimension, eRadial_2D);
}
