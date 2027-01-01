/**
 * @file cfvtool.cpp
 * @brief Structured mesh generation for Cartesian and curvilinear geometries.
 *
 * @details
 * Each `createMesh*` constructor fills `MeshStructure` with:
 * - uniform or user-specified face coordinates;
 * - cell sizes as differences between adjacent faces;
 * - cell centers at face midpoints;
 * - `Dimension` tag from @ref cfvtool_core.
 *
 * Implementation reference: `matlab/MeshGeneration/`.
 * Theory: @ref mesh_and_indexing.
 */

#include "cfvtool.h"
#include "CFVTool_global.h"
#include <cmath>

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

namespace CFVTool
{
    using Eigen::Index;

    CellSize::CellSize(unsigned int xCell, unsigned int yCell, unsigned int zCell)
    {
        X.resize(xCell);
        Y.resize(yCell);
        Z.resize(zCell);
    }

    CellCenters::CellCenters(unsigned int xCell, unsigned int yCell, unsigned int zCell)
    {
        X.resize(xCell);
        Y.resize(yCell);
        Z.resize(zCell);
    }

    FaceCenters::FaceCenters(unsigned int xCell, unsigned int yCell, unsigned int zCell)
    {
        X.resize(xCell);
        Y.resize(yCell);
        Z.resize(zCell);
    }

    MeshStructure::MeshStructure(double dimension,
                                 Vector3i &dims,
                                 CellSize &cellsize,
                                 CellCenters &cellcenters,
                                 FaceCenters &facecenters,
                                 VectorXi &corners,
                                 VectorXi &edges)
    {
        Dimension = dimension;
        Dims = dims;
        Cellsize = cellsize;
        Cellcenters = cellcenters;
        Facecenters = facecenters;
        Corners = corners;
        Edges = edges;
    }

    MeshStructure::~MeshStructure()
    {
    }

    createMesh1D::createMesh1D(unsigned int Nx, double Lx)
    {
        // uniform 1D mesh
        // cell size is dx
        double dx = Lx / Nx;

        // CellSize
        CellSize cellsize(Nx + 2, 1, 1);

        for (Index i = 0; i < cellsize.X.size(); ++i)
            cellsize.X[i] = dx;

        cellsize.Y[0] = 0;
        cellsize.Z[0] = 0;

        // CellCenters
        CellCenters CellLocation(Nx, 1, 1);

        for (Index i = 0; i < CellLocation.X.size(); ++i)
            CellLocation.X[i] = (i + 1) * dx - dx / 2.0;

        CellLocation.Y[0] = 0;
        CellLocation.Z[0] = 0;

        // FaceCenters
        FaceCenters FaceLocation(Nx + 1, 1, 1);

        for (Index i = 0; i < FaceLocation.X.size(); ++i)
            FaceLocation.X[i] = i * dx;

        FaceLocation.Y[0] = 0;
        FaceLocation.Z[0] = 0;

        // prepare input data
        Vector3i dims(Nx, 1, 1);
        VectorXi edges(1);
        edges << 1;
        VectorXi corners(1);
        corners << 1;

        MS = MeshStructure(1.0, dims, cellsize, CellLocation, FaceLocation, corners, edges);
    }

    createMesh1D::createMesh1D(VectorXd &xFaceCenters)
    {
        unsigned int Nx = (int)xFaceCenters.size() - 1;

        // CellSize
        CellSize cellsize(Nx + 2, 1, 1);

        cellsize.X[0] = xFaceCenters[1] - xFaceCenters[0];
        cellsize.X[Nx + 1] = xFaceCenters[Nx] - xFaceCenters[Nx - 1];

        for (Index i = 1; i < cellsize.X.size() - 1; ++i)
            cellsize.X[i] = xFaceCenters[i] -
                            xFaceCenters[i - 1];

        cellsize.Y[0] = 0;
        cellsize.Z[0] = 0;

        // CellCenters
        CellCenters CellLocation(Nx, 1, 1);

        for (Index i = 0; i < CellLocation.X.size(); ++i)
            CellLocation.X[i] = 0.5 * (xFaceCenters[i + 1] + xFaceCenters[i]);

        CellLocation.Y[0] = 0;
        CellLocation.Z[0] = 0;

        // FaceCenters
        FaceCenters FaceLocation(Nx + 1, 1, 1);
        FaceLocation.X = xFaceCenters;
        FaceLocation.Y[0] = 0;
        FaceLocation.Z[0] = 0;

        // prepare input data
        Vector3i dims(Nx, 1, 1);
        VectorXi edges(1);
        edges << 1;
        VectorXi corners(1);
        corners << 1;

        MS = MeshStructure(1.0, dims, cellsize, CellLocation, FaceLocation, corners, edges);
    }

    createMesh2D::createMesh2D(unsigned int Nx, unsigned int Ny, double Lx, double Ly)
    {
        // uniform 1D mesh
        // cell size is dx
        double dx = Lx / Nx;
        double dy = Ly / Ny;

        // CellSize
        CellSize cellsize(Nx + 2, Ny + 2, 1);

        for (Index i = 0; i < cellsize.X.size(); ++i)
            cellsize.X[i] = dx;

        for (Index i = 0; i < cellsize.Y.size(); ++i)
            cellsize.Y[i] = dy;

        cellsize.Z[0] = 0;

        // CellCenters
        CellCenters CellLocation(Nx, Ny, 1);

        for (Index i = 0; i < CellLocation.X.size(); ++i)
            CellLocation.X[i] = (i + 1) * dx - dx / 2.0;

        for (Index i = 0; i < CellLocation.Y.size(); ++i)
            CellLocation.Y[i] = (i + 1) * dy - dy / 2.0;

        CellLocation.Z[0] = 0;

        // FaceCenters
        FaceCenters FaceLocation(Nx + 1, Ny + 1, 1);

        for (Index i = 0; i < FaceLocation.X.size(); ++i)
            FaceLocation.X[i] = i * dx;

        for (Index i = 0; i < FaceLocation.Y.size(); ++i)
            FaceLocation.Y[i] = i * dy;

        FaceLocation.Z[0] = 0;

        // prepare input data
        Vector3i dims(Nx, Ny, 1);
        VectorXi edges(1);
        edges << 1;
        VectorXi corners(4);
        corners << 1, Nx + 2, (Nx + 2) * (Ny + 1) + 1, (Nx + 2) * (Ny + 2);

        MS = MeshStructure(2.0, dims, cellsize, CellLocation, FaceLocation, corners, edges);
    }

    createMesh2D::createMesh2D(VectorXd &xFaceCenters, VectorXd &yFaceCenters)
    {
        unsigned int Nx = (int)xFaceCenters.size() - 1;
        unsigned int Ny = (int)yFaceCenters.size() - 1;

        // CellSize
        CellSize cellsize(Nx + 2, Ny + 2, 1);

        cellsize.X[0] = xFaceCenters[1] - xFaceCenters[0];
        cellsize.X[Nx + 1] = xFaceCenters[Nx] - xFaceCenters[Nx - 1];

        for (Index i = 1; i < cellsize.X.size() - 1; ++i)
            cellsize.X[i] = xFaceCenters[i] -
                            xFaceCenters[i - 1];

        cellsize.Y[0] = yFaceCenters[1] - yFaceCenters[0];
        cellsize.Y[Ny + 1] = yFaceCenters[Ny] - yFaceCenters[Ny - 1];

        for (Index i = 1; i < cellsize.Y.size() - 1; ++i)
            cellsize.Y[i] = yFaceCenters[i] -
                            yFaceCenters[i - 1];

        cellsize.Z[0] = 0;

        // CellCenters
        CellCenters CellLocation(Nx, Ny, 1);

        for (Index i = 0; i < CellLocation.X.size(); ++i)
            CellLocation.X[i] = 0.5 * (xFaceCenters[i + 1] + xFaceCenters[i]);

        for (Index i = 0; i < CellLocation.Y.size(); ++i)
            CellLocation.Y[i] = 0.5 * (yFaceCenters[i + 1] + yFaceCenters[i]);

        CellLocation.Z[0] = 0;

        // FaceCenters
        FaceCenters FaceLocation(Nx + 1, Ny + 1, 1);
        FaceLocation.X = xFaceCenters;
        FaceLocation.Y = yFaceCenters;
        FaceLocation.Z[0] = 0;

        // prepare input data
        Vector3i dims(Nx, Ny, 1);
        VectorXi edges(1);
        edges << 1;
        VectorXi corners(4);
        corners << 1, Nx + 2, (Nx + 2) * (Ny + 1) + 1, (Nx + 2) * (Ny + 2);

        MS = MeshStructure(2.0, dims, cellsize, CellLocation, FaceLocation,
                           corners, edges);
    }

    createMesh3D::createMesh3D(unsigned int Nx, unsigned int Ny, unsigned int Nz, double Lx, double Ly, double Lz)
    {
        // uniform 1D mesh
        // cell size is dx
        double dx = Lx / Nx;
        double dy = Ly / Ny;
        double dz = Lz / Nz;

        // CellSize
        CellSize cellsize(Nx + 2, Ny + 2, Nz + 2);

        for (Index i = 0; i < cellsize.X.size(); ++i)
            cellsize.X[i] = dx;

        for (Index i = 0; i < cellsize.Y.size(); ++i)
            cellsize.Y[i] = dy;

        for (Index i = 0; i < cellsize.Z.size(); ++i)
            cellsize.Z[i] = dz;

        // CellCenters
        CellCenters CellLocation(Nx, Ny, Nz);

        for (Index i = 0; i < CellLocation.X.size(); ++i)
            CellLocation.X[i] = (i + 1) * dx - dx / 2.0;

        for (Index i = 0; i < CellLocation.Y.size(); ++i)
            CellLocation.Y[i] = (i + 1) * dy - dy / 2.0;

        for (Index i = 0; i < CellLocation.Z.size(); ++i)
            CellLocation.Z[i] = (i + 1) * dz - dz / 2.0;

        // FaceCenters
        FaceCenters FaceLocation(Nx + 1, Ny + 1, Nz + 1);

        for (Index i = 0; i < FaceLocation.X.size(); ++i)
            FaceLocation.X[i] = i * dx;

        for (Index i = 0; i < FaceLocation.Y.size(); ++i)
            FaceLocation.Y[i] = i * dy;

        for (Index i = 0; i < FaceLocation.Z.size(); ++i)
            FaceLocation.Z[i] = i * dz;

        // prepare input data
        Vector3i dims(Nx, Ny, Nz);
        VectorXi edges(4 * (Nx + Ny + Nz));

        for (unsigned int i = 0, j = 0; i < Nz; i++, j += 4)
        {
            edges[j] = (Nx + 2) * (Ny + 2) * (i + 1) + 1;
            edges[j + 1] = (Nx + 2) * (Ny + 2) * (i + 1) + (Nx + 2);
            edges[j + 2] = (Nx + 2) * (Ny + 2) * (i + 2) - (Nx + 1);
            edges[j + 3] = (Nx + 2) * (Ny + 2) * (i + 2);
        }

        for (unsigned int i = 0, j = 4 * Nz; i < Ny; i++, j += 2)
        {
            edges[j] = (Nx + 2) * (i + 1) + 1;
            edges[j + 1] = (Nx + 2) * (i + 1) + (Nx + 2);
            edges[j + 2 * Ny] = (Nx + 2) * (Ny + 2) * (Nz + 1) + (Nx + 2) * (i + 1) + 1;
            edges[j + 2 * Ny + 1] = (Nx + 2) * (Ny + 2) * (Nz + 1) + (Nx + 2) * (i + 1) + (Nx + 2);
        }

        for (unsigned int i = 0, j = 4 * (Nz + Ny); i < Nx; i++, j += 1)
        {
            edges[j] = (i + 1) + 1;
            edges[j + 1 * Nx] = (i + 2) + (Nx + 2) * (Ny + 1);
            edges[j + 2 * Nx] = (Nx + 2) * (Ny + 2) * (Nz + 1) + (Nx + 2) - (Nx - i);
            edges[j + 3 * Nx] = (Nx + 2) * (Ny + 2) * (Nz + 2) - (Nx - i);
        }

        VectorXi corners(8);
        corners << 1, Nx + 2,
            (Nx + 2) * (Ny + 1) + 1, (Nx + 2) * (Ny + 2),
            (Nx + 2) * (Ny + 2) * (Nz + 1) + 1, (Nx + 2) * (Ny + 2) * (Nz + 1) + (Nx + 2),
            (Nx + 2) * (Ny + 2) * (Nz + 2) - (Nx + 1), (Nx + 2) * (Ny + 2) * (Nz + 2);

        MS = MeshStructure(3.0, dims, cellsize, CellLocation, FaceLocation, corners, edges);
    }

    createMesh3D::createMesh3D(VectorXd &xFaceCenters, VectorXd &yFaceCenters, VectorXd &zFaceCenters)
    {
        unsigned int Nx = (int)xFaceCenters.size() - 1;
        unsigned int Ny = (int)yFaceCenters.size() - 1;
        unsigned int Nz = (int)zFaceCenters.size() - 1;

        // CellSize
        CellSize cellsize(Nx + 2, Ny + 2, Nz + 2);

        cellsize.X[0] = xFaceCenters[1] - xFaceCenters[0];
        cellsize.X[Nx + 1] = xFaceCenters[Nx] - xFaceCenters[Nx - 1];

        for (unsigned int i = 1; i < cellsize.X.size() - 1; ++i)
            cellsize.X[i] = xFaceCenters[i] -
                            xFaceCenters[i - 1];

        cellsize.Y[0] = yFaceCenters[1] - yFaceCenters[0];
        cellsize.Y[Ny + 1] = yFaceCenters[Ny] - yFaceCenters[Ny - 1];

        for (unsigned int i = 1; i < cellsize.Y.size() - 1; ++i)
            cellsize.Y[i] = yFaceCenters[i] -
                            yFaceCenters[i - 1];

        cellsize.Z[0] = zFaceCenters[1] - zFaceCenters[0];
        cellsize.Z[Nz + 1] = zFaceCenters[Nz] - zFaceCenters[Nz - 1];

        for (unsigned int i = 1; i < cellsize.Z.size() - 1; ++i)
            cellsize.Z[i] = zFaceCenters[i] -
                            zFaceCenters[i - 1];

        // CellCenters
        CellCenters CellLocation(Nx, Ny, Nz);

        for (unsigned int i = 0; i < CellLocation.X.size(); ++i)
            CellLocation.X[i] = 0.5 * (xFaceCenters[i + 1] + xFaceCenters[i]);

        for (unsigned int i = 0; i < CellLocation.Y.size(); ++i)
            CellLocation.Y[i] = 0.5 * (yFaceCenters[i + 1] + yFaceCenters[i]);

        for (unsigned int i = 0; i < CellLocation.Z.size(); ++i)
            CellLocation.Z[i] = 0.5 * (zFaceCenters[i + 1] + zFaceCenters[i]);

        // FaceCenters
        FaceCenters FaceLocation(Nx + 1, Ny + 1, Nz + 1);
        FaceLocation.X = xFaceCenters;
        FaceLocation.Y = yFaceCenters;
        FaceLocation.Z = zFaceCenters;

        // prepare input data
        Vector3i dims(Nx, Ny, Nz);
        VectorXi edges(4 * (Nx + Ny + Nz));

        for (unsigned int i = 0, j = 0; i < Nz; i++, j += 4)
        {
            edges[j] = (Nx + 2) * (Ny + 2) * (i + 1) + 1;
            edges[j + 1] = (Nx + 2) * (Ny + 2) * (i + 1) + (Nx + 2);
            edges[j + 2] = (Nx + 2) * (Ny + 2) * (i + 2) - (Nx + 1);
            edges[j + 3] = (Nx + 2) * (Ny + 2) * (i + 2);
        }

        for (unsigned int i = 0, j = 4 * Nz; i < Ny; i++, j += 2)
        {
            edges[j] = (Nx + 2) * (i + 1) + 1;
            edges[j + 1] = (Nx + 2) * (i + 1) + (Nx + 2);
            edges[j + 2 * Ny] = (Nx + 2) * (Ny + 2) * (Nz + 1) + (Nx + 2) * (i + 1) + 1;
            edges[j + 2 * Ny + 1] = (Nx + 2) * (Ny + 2) * (Nz + 1) + (Nx + 2) * (i + 1) + (Nx + 2);
        }

        for (unsigned int i = 0, j = 4 * (Nz + Ny); i < Nx; i++, j += 1)
        {
            edges[j] = (i + 1) + 1;
            edges[j + 1 * Nx] = (i + 2) + (Nx + 2) * (Ny + 1);
            edges[j + 2 * Nx] = (Nx + 2) * (Ny + 2) * (Nz + 1) + (Nx + 2) - (Nx - i);
            edges[j + 3 * Nx] = (Nx + 2) * (Ny + 2) * (Nz + 2) - (Nx - i);
        }

        VectorXi corners(8);
        corners << 1, Nx + 2,
            (Nx + 2) * (Ny + 1) + 1, (Nx + 2) * (Ny + 2),
            (Nx + 2) * (Ny + 2) * (Nz + 1) + 1, (Nx + 2) * (Ny + 2) * (Nz + 1) + (Nx + 2),
            (Nx + 2) * (Ny + 2) * (Nz + 2) - (Nx + 1), (Nx + 2) * (Ny + 2) * (Nz + 2);

        MS = MeshStructure(3.0, dims, cellsize, CellLocation, FaceLocation, corners, edges);
    }

    createMeshCylindrical1D::createMeshCylindrical1D(unsigned int Nr, double Lr)
    {
        MS = createMesh1D(Nr, Lr).MS;
        MS.Dimension = eCylindrical_1D;
    }

    createMeshCylindrical1D::createMeshCylindrical1D(VectorXd &rFacelocation)
    {
        MS = createMesh1D(rFacelocation).MS;
        MS.Dimension = eCylindrical_1D;
    }

    createMeshCylindrical2D::createMeshCylindrical2D(unsigned int Nr, unsigned int Ny, double Lr, double Ly)
    {
        MS = createMesh2D(Nr, Ny, Lr, Ly).MS;
        MS.Dimension = 2.5;
    }

    createMeshCylindrical2D::createMeshCylindrical2D(VectorXd &rFacelocation, VectorXd &yFacelocation)
    {
        MS = createMesh2D(rFacelocation, yFacelocation).MS;
        MS.Dimension = 2.5;
    }

    createMeshCylindrical3D::createMeshCylindrical3D(unsigned int Nr,
                                                     unsigned int Ntetta,
                                                     unsigned int Nz,
                                                     double Lr,
                                                     double Ltetta,
                                                     double Lz)
    {
        if (Ltetta > 2 * M_PI)
        {
            std::cout << "Tetta is higher than 2*pi. It is scaled to 2*pi" << std::endl;
            Ltetta = 2 * M_PI;
        }
        MS = createMesh3D(Nr, Ntetta, Nz, Lr, Ltetta, Lz).MS;
        MS.Dimension = 3.2;
    }

    createMeshCylindrical3D::createMeshCylindrical3D(VectorXd &rFacelocation,
                                                     VectorXd &tettaFacelocation,
                                                     VectorXd &zFacelocation)
    {
        double endElement = tettaFacelocation[tettaFacelocation.size() - 1];

        if (endElement > 2 * M_PI)
        {
            std::cout << "Tetta is higher than 2*pi. It is scaled to 2*pi" << std::endl;

            for (Index i = 0; i < tettaFacelocation.size(); ++i)
            {
                tettaFacelocation[i] = tettaFacelocation[i] * 2 * M_PI / endElement;
            }
        }
        MS = createMesh3D(rFacelocation, tettaFacelocation, zFacelocation).MS;
        MS.Dimension = 3.2;
    }

    createMeshSpherical1D::createMeshSpherical1D(unsigned int Nr, double Lr)
    {
        MS = createMesh1D(Nr, Lr).MS;
        MS.Dimension = eSpherical_1D;
    }

    createMeshSpherical1D::createMeshSpherical1D(VectorXd &rFacelocation)
    {
        MS = createMesh1D(rFacelocation).MS;
        MS.Dimension = eSpherical_1D;
    }

    createMeshRadial2D::createMeshRadial2D(unsigned int Nr, unsigned int Ntetta, double Lr, double Ltetta)
    {
        if (Ltetta > 2 * M_PI)
        {
            std::cout << "Tetta is higher than 2*pi. It is scaled to 2*pi" << std::endl;
            Ltetta = 2 * M_PI;
        }
        MS = createMesh2D(Nr, Ntetta, Lr, Ltetta).MS;
        MS.Dimension = 2.8;
    }

    createMeshRadial2D::createMeshRadial2D(VectorXd &rFacelocation, VectorXd &tettaFacelocation)
    {
        double endElement = tettaFacelocation[tettaFacelocation.size() - 1];

        if (endElement > 2 * M_PI)
        {
            std::cout << "Tetta is higher than 2*pi. It is scaled to 2*pi" << std::endl;

            for (Index i = 0; i < tettaFacelocation.size(); ++i)
            {
                tettaFacelocation[i] = tettaFacelocation[i] * 2 * M_PI / endElement;
            }
        }
        MS = createMesh2D(rFacelocation, tettaFacelocation).MS;
        MS.Dimension = 2.8;
    }

    createMeshSpherical3D::createMeshSpherical3D(unsigned int Nr,
                                                 unsigned int Ntetta,
                                                 unsigned int Nphy,
                                                 double Lr,
                                                 double Ltetta,
                                                 double Lphy)
    {
        if (Ltetta > 2 * M_PI)
        {
            std::cout << "Tetta is higher than 2*pi. It is scaled to 2*pi" << std::endl;
            Ltetta = 2 * M_PI;
        }

        if (Lphy > 2 * M_PI)
        {
            std::cout << "Phy is higher than 2*pi. It is scaled to 2*pi" << std::endl;
            Lphy = 2 * M_PI;
        }
        MS = createMesh3D(Nr, Ntetta, Nphy, Lr, Ltetta, Lphy).MS;
        MS.Dimension = 3.5;
    }

    createMeshSpherical3D::createMeshSpherical3D(VectorXd &rFacelocation,
                                                 VectorXd &tettaFacelocation,
                                                 VectorXd &phyFacelocation)
    {
        double endElement = tettaFacelocation[tettaFacelocation.size() - 1];

        if (endElement > 2 * M_PI)
        {
            std::cout << "Tetta is higher than 2*pi. It is scaled to 2*pi" << std::endl;

            for (int i = 0; i < (int)tettaFacelocation.size(); ++i)
            {
                tettaFacelocation[i] = tettaFacelocation[i] * 2 * M_PI / endElement;
            }
        }
        endElement = phyFacelocation[phyFacelocation.size() - 1];

        if (endElement > 2 * M_PI)
        {
            std::cout << "Phy is higher than 2*pi. It is scaled to 2*pi" << std::endl;

            for (Index i = 0; i < phyFacelocation.size(); ++i)
            {
                phyFacelocation[i] = phyFacelocation[i] * 2 * M_PI / endElement;
            }
        }
        MS = createMesh3D(rFacelocation, tettaFacelocation, phyFacelocation).MS;
        MS.Dimension = 3.5;
    }

}
