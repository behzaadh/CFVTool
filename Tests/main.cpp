#include <iostream>

#include "cfvtool.h"
#include <unsupported/Eigen/SparseExtra>

// #define AreSame(X, Y) ((fabs((X)-(Y))) < DBL_EPSILON)

using namespace CFVTool;

int main(void)
{
    // Testing createMesh1D(Nx, Lx)
    {
        int Nx    = 10;
        double Lx = 1;
        auto   m  = createMesh1D(Nx, Lx);
        double dx = Lx / Nx;

        bool res = m.MS.Dimension == eCartesian_1D;

        if (!res) {
            std::cerr << __LINE__ << ":Failed to create createMesh1D function, mDimension."  << std::endl;
            exit(0);
        }

        res = m.MS.Dims[0] == Nx;

        if (!res) {
            std::cerr << __LINE__ << ":Failed to create createMesh1D function, mDims."  << std::endl;
            exit(0);
        }

        for (int i = 0; i < (int)m.MS.Cellsize.X.size(); ++i) {
            res = AreSame(m.MS.Cellsize.X[i], dx);

            if (!res) {
                std::cerr << __LINE__ << ":Failed to create createMesh1D function, mCellsize."  << std::endl;
                exit(0);
            }
        }

        for (int i = 0; i < (int)m.MS.Cellcenters.X.size(); ++i) {
            res = AreSame(m.MS.Cellcenters.X[i], (i + 1) * dx - dx / 2.0);

            if (!res) {
                std::cerr << __LINE__ << ":Failed to create createMesh1D function, mCellcenters."  << std::endl;
                exit(0);
            }
        }

        for (int i = 0; i < (int)m.MS.Facecenters.X.size(); ++i) {
            res = AreSame(m.MS.Facecenters.X[i], i * dx);

            if (!res) {
                std::cerr << __LINE__ << ":Failed to create createMesh1D function, mFacecenters."  << std::endl;
                exit(0);
            }
        }
    }

    // Testing createMeshCylindrical1D(Nx, Lx)
    {
        int Nr    = 10;
        double Lr = 1;
        auto   m  = createMeshCylindrical1D(Nr, Lr);

        bool res = m.MS.Dimension == eCylindrical_1D;

        if (!res) {
            std::cerr << __LINE__ << ":Failed to create createMeshCylindrical1D function, mDimension."  << std::endl;
            exit(0);
        }
    }

    // Testing createMeshSpherical1D(Nx, Lx)
    {
        int Nr    = 10;
        double Lr = 1;
        auto   m  = createMeshSpherical1D(Nr, Lr);

        bool res = m.MS.Dimension == eRadial_1D;

        if (!res) {
            std::cerr << __LINE__ << ":Failed to create createMeshSpherical1D function, mDimension."  << std::endl;
            exit(0);
        }
    }

    // Testing createMesh1D(faceCenter)
    {
        int Nx      = 10;
        double   Lx = 1;
        VectorXd faceCenter(11);
        faceCenter << 0, 0.1, 0.2, 0.3, 0.4, 0.5, 0.6, 0.7, 0.8, 0.9, 1.0;
        auto   m  = createMesh1D(faceCenter);
        double dx = Lx / Nx;

        bool res = m.MS.Dimension == eCartesian_1D;

        if (!res) {
            std::cerr << __LINE__ << ":Failed to create createMesh1D function, mDimension."  << std::endl;
            exit(0);
        }

        res = m.MS.Dims[0] == Nx;

        if (!res) {
            std::cerr << __LINE__ << ":Failed to create createMesh1D function, mDims."  << std::endl;
            exit(0);
        }

        for (int i = 0; i < (int)m.MS.Cellsize.X.size(); ++i) {
            res = AreSame(m.MS.Cellsize.X[i], dx);

            if (!res) {
                std::cerr << __LINE__ << ":Failed to create createMesh1D function, mCellsize."  << std::endl;
                exit(0);
            }
        }

        for (int i = 0; i < (int)m.MS.Cellcenters.X.size(); ++i) {
            res = AreSame(m.MS.Cellcenters.X[i], (i + 1) * dx - dx / 2.0);

            if (!res) {
                std::cerr << __LINE__ << ":Failed to create createMesh1D function, mCellcenters."  << std::endl;
                exit(0);
            }
        }

        for (int i = 0; i < (int)m.MS.Facecenters.X.size(); ++i) {
            res = AreSame(m.MS.Facecenters.X[i], i * dx);

            if (!res) {
                std::cerr << __LINE__ << ":Failed to create createMesh1D function, mFacecenters."  << std::endl;
                exit(0);
            }
        }
    }

    // Testing createMeshCylindrical1D(faceCenter)
    {
        int Nr      = 10;
        double   Lr = 1;
        VectorXd faceCenter(11);
        faceCenter << 0, 0.1, 0.2, 0.3, 0.4, 0.5, 0.6, 0.7, 0.8, 0.9, 1.0;
        auto m = createMeshCylindrical1D(faceCenter);

        bool res = m.MS.Dimension == eCylindrical_1D;

        if (!res) {
            std::cerr << __LINE__ << ":Failed to create createMeshCylindrical1D function, mDimension."  << std::endl;
            exit(0);
        }
    }

    // Testing createMeshCylindrical1D(faceCenter)
    {
        int Nr      = 10;
        double   Lr = 1;
        VectorXd faceCenter(11);
        faceCenter << 0, 0.1, 0.2, 0.3, 0.4, 0.5, 0.6, 0.7, 0.8, 0.9, 1.0;
        auto m = createMeshSpherical1D(faceCenter);

        bool res = m.MS.Dimension == eRadial_1D;

        if (!res) {
            std::cerr << __LINE__ << ":Failed to create createMeshCylindrical1D function, mDimension."  << std::endl;
            exit(0);
        }
    }

    // Testing createMesh2D(Nx,Ny,Lx,Ly)
    {
        int Nx    = 10;
        int Ny    = 5;
        double Lx = 1;
        double Ly = 1;
        auto   m  = createMesh2D(Nx, Ny, Lx, Ly);
        double dx = Lx / Nx;
        double dy = Ly / Ny;

        bool res = m.MS.Dimension == eCartesian_2D;

        if (!res) {
            std::cerr << __LINE__ << ":Failed to create createMesh2D function, mDimension."  << std::endl;
            exit(0);
        }

        res = m.MS.Dims[0] == Nx;

        if (!res) {
            std::cerr << __LINE__ << ":Failed to create createMesh2D function, mDims, Nx."  << std::endl;
            exit(0);
        }

        res = m.MS.Dims[1] == Ny;

        if (!res) {
            std::cerr << __LINE__ << ":Failed to create createMesh2D function, mDims, Ny."  << std::endl;
            exit(0);
        }

        for (int i = 0; i < (int)m.MS.Cellsize.X.size(); ++i) {
            res = AreSame(m.MS.Cellsize.X[i], dx);

            if (!res) {
                std::cerr << __LINE__ << ":Failed to create createMesh2D function, mCellsize, dx."  << std::endl;
                exit(0);
            }
        }

        for (int i = 0; i < (int)m.MS.Cellsize.Y.size(); ++i) {
            res = AreSame(m.MS.Cellsize.Y[i], dy);

            if (!res) {
                std::cerr << __LINE__ << ":Failed to create createMesh2D function, mCellsize, dy."  << std::endl;
                exit(0);
            }
        }

        for (int i = 0; i < (int)m.MS.Cellcenters.X.size(); ++i) {
            res = AreSame(m.MS.Cellcenters.X[i], (i + 1) * dx - dx / 2.0);

            if (!res) {
                std::cerr << __LINE__ << ":Failed to create createMesh2D function, mCellcenters, dy."  << std::endl;
                exit(0);
            }
        }

        for (int i = 0; i < (int)m.MS.Cellcenters.Y.size(); ++i) {
            res = AreSame(m.MS.Cellcenters.Y[i], (i + 1) * dy - dy / 2.0);

            if (!res) {
                std::cerr << __LINE__ << ":Failed to create createMesh2D function, mCellcenters, dy."  << std::endl;
                exit(0);
            }
        }

        for (int i = 0; i < (int)m.MS.Facecenters.X.size(); ++i) {
            res = AreSame(m.MS.Facecenters.X[i], i * dx);

            if (!res) {
                std::cerr << __LINE__ << ":Failed to create createMesh2D function, mFacecenters, dx."  << std::endl;
                exit(0);
            }
        }

        for (int i = 0; i < (int)m.MS.Facecenters.Y.size(); ++i) {
            res = AreSame(m.MS.Facecenters.Y[i], i * dy);

            if (!res) {
                std::cerr << __LINE__ << ":Failed to create createMesh2D function, mFacecenters, dy."  << std::endl;
                exit(0);
            }
        }
    }

    // Testing createMesh2D(xFaceCenter,yFaceCenter)
    {
        int Nx      = 10;
        int Ny      = 5;
        double   Lx = 1;
        double   Ly = 1;
        VectorXd xFaceCenter(Nx + 1);
        xFaceCenter << 0, 0.1, 0.2, 0.3, 0.4, 0.5, 0.6, 0.7, 0.8, 0.9, 1.0;
        VectorXd yFaceCenter(Ny + 1);
        yFaceCenter << 0, 0.2, 0.4, 0.6, 0.8,  1.0;
        auto   m  = createMesh2D(xFaceCenter, yFaceCenter);
        double dx = Lx / Nx;
        double dy = Ly / Ny;

        bool res = m.MS.Dimension == eCartesian_2D;

        if (!res) {
            std::cerr << __LINE__ << ":Failed to create createMesh2D function, mDimension."  << std::endl;
            exit(0);
        }

        res = m.MS.Dims[0] == Nx;

        if (!res) {
            std::cerr << __LINE__ << ":Failed to create createMesh2D function, mDims, Nx."  << std::endl;
            exit(0);
        }

        res = m.MS.Dims[1] == Ny;

        if (!res) {
            std::cerr << __LINE__ << ":Failed to create createMesh2D function, mDims, Ny."  << std::endl;
            exit(0);
        }

        for (int i = 0; i < (int)m.MS.Cellsize.X.size(); ++i) {
            res = AreSame(m.MS.Cellsize.X[i], dx);

            if (!res) {
                std::cerr << __LINE__ << ":Failed to create createMesh2D function, mCellsize, dx."  << std::endl;
                exit(0);
            }
        }

        for (int i = 0; i < (int)m.MS.Cellsize.Y.size(); ++i) {
            res = AreSame(m.MS.Cellsize.Y[i], dy);

            if (!res) {
                std::cerr << __LINE__ << ":Failed to create createMesh2D function, mCellsize, dy."  << std::endl;
                exit(0);
            }
        }

        for (int i = 0; i < (int)m.MS.Cellcenters.X.size(); ++i) {
            res = AreSame(m.MS.Cellcenters.X[i], (i + 1) * dx - dx / 2.0);

            if (!res) {
                std::cerr << __LINE__ << ":Failed to create createMesh2D function, mCellcenters, dy."  << std::endl;
                exit(0);
            }
        }

        for (int i = 0; i < (int)m.MS.Cellcenters.Y.size(); ++i) {
            res = AreSame(m.MS.Cellcenters.Y[i], (i + 1) * dy - dy / 2.0);

            if (!res) {
                std::cerr << __LINE__ << ":Failed to create createMesh2D function, mCellcenters, dy."  << std::endl;
                exit(0);
            }
        }

        for (int i = 0; i < (int)m.MS.Facecenters.X.size(); ++i) {
            res = AreSame(m.MS.Facecenters.X[i], i * dx);

            if (!res) {
                std::cerr << __LINE__ << ":Failed to create createMesh2D function, mFacecenters, dx."  << std::endl;
                exit(0);
            }
        }

        for (int i = 0; i < (int)m.MS.Facecenters.Y.size(); ++i) {
            res = AreSame(m.MS.Facecenters.Y[i], i * dy);

            if (!res) {
                std::cerr << __LINE__ << ":Failed to create createMesh2D function, mFacecenters, dy."  << std::endl;
                exit(0);
            }
        }
    }


    // Testing createMesh3D(Nx,Ny,Nz,Lx,Ly,Lz)
    {
        int Nx    = 10;
        int Ny    = 5;
        int Nz    = 8;
        double Lx = 1;
        double Ly = 1;
        double Lz = 1;
        auto   m  = createMesh3D(Nx, Ny, Nz, Lx, Ly, Lz);
        double dx = Lx / Nx;
        double dy = Ly / Ny;
        double dz = Lz / Nz;

        bool res = m.MS.Dimension == eCartesian_3D;

        if (!res) {
            std::cerr << __LINE__ << ":Failed to create createMesh3D function, mDimension."  << std::endl;
            exit(0);
        }

        res = m.MS.Dims[0] == Nx;

        if (!res) {
            std::cerr << __LINE__ << ":Failed to create createMesh3D function, mDims, Nx."  << std::endl;
            exit(0);
        }

        res = m.MS.Dims[1] == Ny;

        if (!res) {
            std::cerr << __LINE__ << ":Failed to create createMesh3D function, mDims, Ny."  << std::endl;
            exit(0);
        }

        res = m.MS.Dims[2] == Nz;

        if (!res) {
            std::cerr << __LINE__ << ":Failed to create createMesh3D function, mDims, Nz."  << std::endl;
            exit(0);
        }

        for (int i = 0; i < (int)m.MS.Cellsize.X.size(); ++i) {
            res = AreSame(m.MS.Cellsize.X[i], dx);

            if (!res) {
                std::cerr << __LINE__ << ":Failed to create createMesh3D function, mCellsize, dx."  << std::endl;
                exit(0);
            }
        }

        for (int i = 0; i < (int)m.MS.Cellsize.Y.size(); ++i) {
            res = AreSame(m.MS.Cellsize.Y[i], dy);

            if (!res) {
                std::cerr << __LINE__ << ":Failed to create createMesh3D function, mCellsize, dy."  << std::endl;
                exit(0);
            }
        }

        for (int i = 0; i < (int)m.MS.Cellsize.Z.size(); ++i) {
            res = AreSame(m.MS.Cellsize.Z[i], dz);

            if (!res) {
                std::cerr << __LINE__ << ":Failed to create createMesh3D function, mCellsize, dz."  << std::endl;
                exit(0);
            }
        }

        for (int i = 0; i < (int)m.MS.Cellcenters.X.size(); ++i) {
            res = AreSame(m.MS.Cellcenters.X[i], (i + 1) * dx - dx / 2.0);

            if (!res) {
                std::cerr << __LINE__ << ":Failed to create createMesh3D function, mCellcenters, dy."  << std::endl;
                exit(0);
            }
        }

        for (int i = 0; i < (int)m.MS.Cellcenters.Y.size(); ++i) {
            res = AreSame(m.MS.Cellcenters.Y[i], (i + 1) * dy - dy / 2.0);

            if (!res) {
                std::cerr << __LINE__ << ":Failed to create createMesh3D function, mCellcenters, dy."  << std::endl;
                exit(0);
            }
        }

        for (int i = 0; i < (int)m.MS.Cellcenters.Z.size(); ++i) {
            res = AreSame(m.MS.Cellcenters.Z[i], (i + 1) * dz - dz / 2.0);

            if (!res) {
                std::cerr << __LINE__ << ":Failed to create createMesh3D function, mCellcenters, dz."  << std::endl;
                exit(0);
            }
        }

        for (int i = 0; i < (int)m.MS.Facecenters.X.size(); ++i) {
            res = AreSame(m.MS.Facecenters.X[i], i * dx);

            if (!res) {
                std::cerr << __LINE__ << ":Failed to create createMesh3D function, mFacecenters, dx."  << std::endl;
                exit(0);
            }
        }

        for (int i = 0; i < (int)m.MS.Facecenters.Y.size(); ++i) {
            res = AreSame(m.MS.Facecenters.Y[i], i * dy);

            if (!res) {
                std::cerr << __LINE__ << ":Failed to create createMesh3D function, mFacecenters, dy."  << std::endl;
                exit(0);
            }
        }

        for (int i = 0; i < (int)m.MS.Facecenters.Z.size(); ++i) {
            res = AreSame(m.MS.Facecenters.Z[i], i * dz);

            if (!res) {
                std::cerr << __LINE__ << ":Failed to create createMesh3D function, mFacecenters, dz."  << std::endl;
                exit(0);
            }
        }
    }

    // Testing createMesh3D(xFaceCenter,yFaceCenter,zFaceCenter)
    {
        int Nx      = 10;
        int Ny      = 5;
        int Nz      = 8;
        double   Lx = 1;
        double   Ly = 1;
        double   Lz = 1;
        VectorXd xFaceCenter(Nx + 1);
        xFaceCenter << 0, 0.1, 0.2, 0.3, 0.4, 0.5, 0.6, 0.7, 0.8, 0.9, 1.0;
        VectorXd yFaceCenter(Ny + 1);
        yFaceCenter << 0, 0.2, 0.4, 0.6, 0.8,  1.0;
        VectorXd zFaceCenter(Nz + 1);
        zFaceCenter << 0, 0.125, 0.25, 0.375, 0.5, 0.625, 0.75, 0.875, 1.0;
        auto   m  = createMesh3D(xFaceCenter, yFaceCenter, zFaceCenter);
        double dx = Lx / Nx;
        double dy = Ly / Ny;
        double dz = Lz / Nz;

        bool res = m.MS.Dimension == eCartesian_3D;

        if (!res) {
            std::cerr << __LINE__ << ":Failed to create createMesh3D function, mDimension."  << std::endl;
            exit(0);
        }

        res = m.MS.Dims[0] == Nx;

        if (!res) {
            std::cerr << __LINE__ << ":Failed to create createMesh3D function, mDims, Nx."  << std::endl;
            exit(0);
        }

        res = m.MS.Dims[1] == Ny;

        if (!res) {
            std::cerr << __LINE__ << ":Failed to create createMesh3D function, mDims, Ny."  << std::endl;
            exit(0);
        }

        res = m.MS.Dims[2] == Nz;

        if (!res) {
            std::cerr << __LINE__ << ":Failed to create createMesh3D function, mDims, Nz."  << std::endl;
            exit(0);
        }

        for (int i = 0; i < (int)m.MS.Cellsize.X.size(); ++i) {
            res = AreSame(m.MS.Cellsize.X[i], dx);

            if (!res) {
                std::cerr << __LINE__ << ":Failed to create createMesh3D function, mCellsize, dx."  << std::endl;
                exit(0);
            }
        }

        for (int i = 0; i < (int)m.MS.Cellsize.Y.size(); ++i) {
            res = AreSame(m.MS.Cellsize.Y[i], dy);

            if (!res) {
                std::cerr << __LINE__ << ":Failed to create createMesh3D function, mCellsize, dy."  << std::endl;
                exit(0);
            }
        }

        for (int i = 0; i < (int)m.MS.Cellsize.Z.size(); ++i) {
            res = AreSame(m.MS.Cellsize.Z[i], dz);

            if (!res) {
                std::cerr << __LINE__ << ":Failed to create createMesh3D function, mCellsize, dz."  << std::endl;
                exit(0);
            }
        }

        for (int i = 0; i < (int)m.MS.Cellcenters.X.size(); ++i) {
            res = AreSame(m.MS.Cellcenters.X[i], (i + 1) * dx - dx / 2.0);

            if (!res) {
                std::cerr << __LINE__ << ":Failed to create createMesh3D function, mCellcenters, dy."  << std::endl;
                exit(0);
            }
        }

        for (int i = 0; i < (int)m.MS.Cellcenters.Y.size(); ++i) {
            res = AreSame(m.MS.Cellcenters.Y[i], (i + 1) * dy - dy / 2.0);

            if (!res) {
                std::cerr << __LINE__ << ":Failed to create createMesh3D function, mCellcenters, dy."  << std::endl;
                exit(0);
            }
        }

        for (int i = 0; i < (int)m.MS.Cellcenters.Z.size(); ++i) {
            res = AreSame(m.MS.Cellcenters.Z[i], (i + 1) * dz - dz / 2.0);

            if (!res) {
                std::cerr << __LINE__ << ":Failed to create createMesh3D function, mCellcenters, dz."  << std::endl;
                exit(0);
            }
        }

        for (int i = 0; i < (int)m.MS.Facecenters.X.size(); ++i) {
            res = AreSame(m.MS.Facecenters.X[i], i * dx);

            if (!res) {
                std::cerr << __LINE__ << ":Failed to create createMesh3D function, mFacecenters, dx."  << std::endl;
                exit(0);
            }
        }

        for (int i = 0; i < (int)m.MS.Facecenters.Y.size(); ++i) {
            res = AreSame(m.MS.Facecenters.Y[i], i * dy);

            if (!res) {
                std::cerr << __LINE__ << ":Failed to create createMesh3D function, mFacecenters, dy."  << std::endl;
                exit(0);
            }
        }

        for (int i = 0; i < (int)m.MS.Facecenters.Z.size(); ++i) {
            res = AreSame(m.MS.Facecenters.Z[i], i * dz);

            if (!res) {
                std::cerr << __LINE__ << ":Failed to create createMesh3D function, mFacecenters, dz."  << std::endl;
                exit(0);
            }
        }
    }

    // Testing boundary condition boundaryCondition1D, non periodic boundary
    // condition
    {
        auto L  = 1.0;            // length of a 1D domain
        auto Nx = 5;              // Number of grids in x direction
        auto m  = createMesh1D(Nx, L);
        auto BC = createBC(m.MS); // all Neumann boundaries

        for (unsigned i = 0; i < BC.Left.A.size(); ++i) {
            if (!AreSame(BC.Left.A(i, 0), 1)) {
                std::cerr << __LINE__ << ":Failed to create createBC condition, left BC."  << std::endl;
                exit(0);
            }

            if (!AreSame(BC.Right.A(i, 0), 1)) {
                std::cerr << __LINE__ << ":Failed to create createBC condition, right BC."  << std::endl;
                exit(0);
            }
        }
        auto  bc       = boundaryCondition(BC);
        SpMat BCMatrix = std::get<0>(bc);
        VectorXd BCRHS = std::get<1>(bc);

        if (!BCRHS.isApprox(VectorXd::Zero(BCRHS.size()), 4)) {
            std::cerr << __LINE__ << ":Failed to create non periodic boundaryCondition condition 1D, BCRHS."  <<
                std::endl;
            exit(0);
        }

        if ((BCMatrix.rows() != 7) || (BCMatrix.cols() != 7)) {
            std::cerr << __LINE__ <<
                ":Failed to create non periodic boundaryCondition condition 1D, BCMatrix's dimention error."  <<
                std::endl;
            exit(0);
        }

        if (!AreSame(BCMatrix.coeff(0, 0), 5) || !AreSame(BCMatrix.coeff(0, 1), -5) ||
            !AreSame(BCMatrix.coeff(Nx + 1, Nx), -5) || !AreSame(BCMatrix.coeff(Nx + 1, Nx + 1), 5)) {
            std::cerr << __LINE__ <<
                ":Failed to create non periodic boundaryCondition condition 1D, BCMatrix V direction."  <<
                std::endl;
            exit(0);
        }

        // set all BC parameters to one
        BC.Left.B(0, 0)  = 1;
        BC.Right.B(0, 0) = 1;
        BC.Left.C(0, 0)  = 1;
        BC.Right.C(0, 0) = 1;
        bc               = boundaryCondition(BC);
        BCMatrix         = std::get<0>(bc);
        BCRHS            = std::get<1>(bc);

        if (!AreSame(BCRHS[0], -1) || !AreSame(BCRHS[Nx + 1], 1)) {
            std::cerr << __LINE__ << ":Failed to create non periodic boundaryCondition condition 1D, BCRHS."  <<
                std::endl;
            exit(0);
        }

        if (!AreSame(BCMatrix.coeff(0, 0), 4.5) || !AreSame(BCMatrix.coeff(0, 1), -5.5) ||
            !AreSame(BCMatrix.coeff(Nx + 1, Nx), -4.5) || !AreSame(BCMatrix.coeff(Nx + 1, Nx + 1), 5.5)) {
            std::cerr << __LINE__ <<
                ":Failed to create non periodic boundaryCondition condition 1D, BCMatrix V direction."  <<
                std::endl;
            exit(0);
        }
    }

    // Testing boundary condition boundaryCondition1D, periodic boundary
    // condition
    {
        auto L  = 1.0;            // length of a 1D domain
        auto Nx = 10;             // Number of grids in x direction
        auto m  = createMesh1D(Nx, L);
        auto BC = createBC(m.MS); // all Neumann boundaries
        // change to periodic boundary condition
        BC.Left.Periodic  = true;
        BC.Right.Periodic = true;

        for (unsigned i = 0; i < BC.Left.A.size(); ++i) {
            if (!AreSame(BC.Left.A(i, 0), 1)) {
                std::cerr << __LINE__ << ":Failed to create createBC condition, left BC."  <<
                    std::endl;
                exit(0);
            }

            if (!AreSame(BC.Right.A(i, 0), 1)) {
                std::cerr << __LINE__ << ":Failed to create createBC condition, right BC."
                          << std::endl;
                exit(0);
            }
        }
        auto  bc       = boundaryCondition(BC);
        SpMat BCMatrix = std::get<0>(bc);
        VectorXd BCRHS = std::get<1>(bc);

        if (!BCRHS.isApprox(VectorXd::Zero(BCRHS.size()), 4)) {
            std::cerr << __LINE__ << ":Failed to create periodic boundaryCondition condition 1D, BCRHS."  <<
                std::endl;
            exit(0);
        }

        if ((BCMatrix.rows() != 12) || (BCMatrix.cols() != 12)) {
            std::cerr << __LINE__ <<
                ":Failed to create periodic boundaryCondition condition 1D, BCMatrix's dimention error."  <<
                std::endl;
            exit(0);
        }

        if (!AreSame(BCMatrix.coeff(0, 0), 1.0) || !AreSame(BCMatrix.coeff(0, 10), -1.0) ||
            !AreSame(BCMatrix.coeff(11, 0), 1.0) || !AreSame(BCMatrix.coeff(11, 10), -1.0) ||
            !AreSame(BCMatrix.coeff(0, 1), 1.0) || !AreSame(BCMatrix.coeff(0, 11), -1.0) ||
            !AreSame(BCMatrix.coeff(11, 1), -1.0) || !AreSame(BCMatrix.coeff(11, 11), 1.0)) {
            std::cerr << __LINE__ <<
                ":Failed to create periodic boundaryCondition condition 1D, BCMatrix V direction."  <<
                std::endl;
            exit(0);
        }
    }

    // Testing boundary condition boundaryCondition2D, non periodic boundary
    // condition
    {
        auto  L        = 1.0;            // length of a 2D domain
        auto  W        = 1.0;            // width of a 2D domain
        auto  Nx       = 5;              // Number of grids in x direction
        auto  Ny       = 4;              // Number of grids in y direction
        auto  m        = createMesh2D(Nx, Ny, L, W);
        auto  BC       = createBC(m.MS); // all Neumann boundaries
        auto  bc       = boundaryCondition(BC);
        SpMat BCMatrix = std::get<0>(bc);
        VectorXd BCRHS = std::get<1>(bc);

        if (!BCRHS.isApprox(VectorXd::Zero(BCRHS.size()), 4)) {
            std::cerr << __LINE__ << ":Failed to create BCRHS matrix"  <<
                std::endl;
            exit(0);
        }

        SpMat A;
        loadMarket(A, "boundaryCondition2D_BCMatrix.mtx");

        if (!A.isApprox(BCMatrix, 4)) {
            std::cerr << __LINE__ << ":Failed to create BCMatrix matrix"  <<
                std::endl;
            exit(0);
        }

        // change the boundary condition
        BC.Bottom.A.col(0) = VectorXd::Ones(BC.Bottom.A.rows(), BC.Bottom.A.cols());
        BC.Bottom.B.col(0) = VectorXd::Ones(BC.Bottom.B.rows(), BC.Bottom.B.cols());
        BC.Bottom.C.col(0) = VectorXd::Ones(BC.Bottom.C.rows(), BC.Bottom.C.cols());

        BC.Left.A.col(0) = VectorXd::Ones(BC.Left.A.rows(), BC.Left.A.cols());
        BC.Left.B.col(0) = VectorXd::Ones(BC.Left.B.rows(), BC.Left.B.cols());
        BC.Left.C.col(0) = VectorXd::Ones(BC.Left.C.rows(), BC.Left.C.cols());

        bc       = boundaryCondition(BC);
        BCMatrix = std::get<0>(bc);
        BCRHS    = std::get<1>(bc);

        VectorXd C;
        loadMarketVector(C, "boundaryCondition2D_BCRHS.mtx");

        if (!C.isApprox(BCRHS)) {
            std::cerr << __LINE__ << ":Failed to create BCRHS matrix with different BC "  <<
                std::endl;
            exit(0);
        }

        loadMarket(A, "boundaryCondition2D_BCMatrix2.mtx");

        if (!A.isApprox(BCMatrix, 4)) {
            std::cerr << __LINE__ << ":Failed to create BCMatrix matrix with different BC "  <<
                std::endl;
            exit(0);
        }

        // Testing the periodic boundary condition
        BC.Top.Periodic    = true;
        BC.Bottom.Periodic = true;
        BC.Left.Periodic   = true;
        BC.Right.Periodic  = true;

        bc       = boundaryCondition(BC);
        BCMatrix = std::get<0>(bc);
        BCRHS    = std::get<1>(bc);

        if (!BCRHS.isApprox(VectorXd::Zero(BCRHS.size()), 4)) {
            std::cerr << __LINE__ << ":Failed to create BCRHS matrix for periodic condition"  <<
                std::endl;
            exit(0);
        }

        loadMarket(A, "boundaryCondition2D_BCMatrix3.mtx");

        if (!A.isApprox(BCMatrix, 4)) {
            std::cerr << __LINE__ << ":Failed to create BCMatrix matrix with different BC "  <<
                std::endl;
            exit(0);
        }
    }

    // Testing boundary condition boundaryConditionRadial2D, non periodic
    // boundary
    // condition
    {
        auto  L        = 1.0;            // length of a 2D domain
        auto  W        = 1.0;            // width of a 2D domain
        auto  Nx       = 5;              // Number of grids in x direction
        auto  Ntetta   = 4;              // Number of grids in y direction
        auto  m        = createMeshRadial2D(Nx, Ntetta, L, W);
        auto  BC       = createBC(m.MS); // all Neumann boundaries
        auto  bc       = boundaryCondition(BC);
        SpMat BCMatrix = std::get<0>(bc);
        VectorXd BCRHS = std::get<1>(bc);

        if (!BCRHS.isApprox(VectorXd::Zero(BCRHS.size()), 4)) {
            std::cerr << __LINE__ << ":Failed to create BCRHS matrix"  <<
                std::endl;
            exit(0);
        }

        SpMat A;
        loadMarket(A, "boundaryConditionRadial2D_BCMatrix.mtx");

        if (!A.isApprox(BCMatrix, 4)) {
            std::cerr << __LINE__ << ":Failed to create BCMatrix matrix"  <<
                std::endl;
            exit(0);
        }

        // change the boundary condition
        BC.Bottom.A.col(0) = VectorXd::Ones(BC.Bottom.A.rows(), BC.Bottom.A.cols());
        BC.Bottom.B.col(0) = VectorXd::Ones(BC.Bottom.B.rows(), BC.Bottom.B.cols());
        BC.Bottom.C.col(0) = VectorXd::Ones(BC.Bottom.C.rows(), BC.Bottom.C.cols());

        BC.Left.A.col(0) = VectorXd::Ones(BC.Left.A.rows(), BC.Left.A.cols());
        BC.Left.B.col(0) = VectorXd::Ones(BC.Left.B.rows(), BC.Left.B.cols());
        BC.Left.C.col(0) = VectorXd::Ones(BC.Left.C.rows(), BC.Left.C.cols());

        bc       = boundaryCondition(BC);
        BCMatrix = std::get<0>(bc);
        BCRHS    = std::get<1>(bc);

        VectorXd C;
        loadMarketVector(C, "boundaryConditionRadial2D_BCRHS.mtx");

        if (!C.isApprox(BCRHS, 4)) {
            std::cerr << __LINE__ << ":Failed to create BCRHS matrix with different BC "  <<
                std::endl;
            exit(0);
        }

        loadMarket(A, "boundaryConditionRadial2D_BCMatrix2.mtx");

        if (!A.isApprox(BCMatrix, 4)) {
            std::cerr << __LINE__ << ":Failed to create BCMatrix matrix with different BC "  <<
                std::endl;
            exit(0);
        }

        // Testing the periodic boundary condition
        BC.Top.Periodic    = true;
        BC.Bottom.Periodic = true;
        BC.Left.Periodic   = true;
        BC.Right.Periodic  = true;

        bc       = boundaryCondition(BC);
        BCMatrix = std::get<0>(bc);
        BCRHS    = std::get<1>(bc);


        if (!BCRHS.isApprox(VectorXd::Zero(BCRHS.size()), 4)) {
            std::cerr << __LINE__ << ":Failed to create BCRHS matrix for periodic condition "  <<
                std::endl;
            exit(0);
        }

        loadMarket(A, "boundaryConditionRadial2D_BCMatrix3.mtx");

        if (!A.isApprox(BCMatrix, 4)) {
            std::cerr << __LINE__ << ":Failed to create BCMatrix matrix with different BC "  <<
                std::endl;
            exit(0);
        }
    }
    std::cerr << __LINE__ << ": ****** Test was successful ******" << std::endl;

    return 0;
}
