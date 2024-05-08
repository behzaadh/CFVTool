#include "cfvtool.h"
#include <math.h>

namespace  CFVTool {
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

MeshStructure::MeshStructure(double       dimension,
                             Vector3i   & dims,
                             CellSize   & cellsize,
                             CellCenters& cellcenters,
                             FaceCenters& facecenters,
                             VectorXi   & corners,
                             VectorXi   & edges)
{
    Dimension   = dimension;
    Dims        = dims;
    Cellsize    = cellsize;
    Cellcenters = cellcenters;
    Facecenters = facecenters;
    Corners     = corners;
    Edges       = edges;
}

MeshStructure::~MeshStructure()
{}

createMesh1D::createMesh1D(unsigned int Nx, double Lx)
{
    // uniform 1D mesh
    // cell size is dx
    double dx = Lx / Nx;

    // CellSize
    CellSize cellsize(Nx + 2, 1, 1);

    for (Index i = 0; i < cellsize.X.size(); ++i) cellsize.X[i] = dx;

    cellsize.Y[0] = 0;
    cellsize.Z[0] = 0;

    // CellCenters
    CellCenters CellLocation(Nx, 1, 1);

    for (Index i = 0; i < CellLocation.X.size(); ++i) CellLocation.X[i] = (i + 1) * dx - dx / 2.0;

    CellLocation.Y[0] = 0;
    CellLocation.Z[0] = 0;

    // FaceCenters
    FaceCenters FaceLocation(Nx + 1, 1, 1);

    for (Index i = 0; i < FaceLocation.X.size(); ++i) FaceLocation.X[i] = i * dx;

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

createMesh1D::createMesh1D(VectorXd& xFaceCenters)
{
    unsigned int Nx = (int)xFaceCenters.size() - 1;

    // CellSize
    CellSize cellsize(Nx + 2, 1, 1);

    cellsize.X[0]      = xFaceCenters[1] - xFaceCenters[0];
    cellsize.X[Nx + 1] = xFaceCenters[Nx] - xFaceCenters[Nx - 1];

    for (Index i = 1; i < cellsize.X.size() - 1; ++i) cellsize.X[i] = xFaceCenters[i] -
                                                                      xFaceCenters[i - 1];

    cellsize.Y[0] = 0;
    cellsize.Z[0] = 0;

    // CellCenters
    CellCenters CellLocation(Nx, 1, 1);

    for (Index i = 0; i < CellLocation.X.size(); ++i) CellLocation.X[i] = 0.5 * (xFaceCenters[i + 1]
                                                                                 + xFaceCenters[i]);

    CellLocation.Y[0] = 0;
    CellLocation.Z[0] = 0;

    // FaceCenters
    FaceCenters FaceLocation(Nx + 1, 1, 1);
    FaceLocation.X    = xFaceCenters;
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

    for (Index i = 0; i < cellsize.X.size(); ++i) cellsize.X[i] = dx;

    for (Index i = 0; i < cellsize.Y.size(); ++i) cellsize.Y[i] = dy;

    cellsize.Z[0] = 0;

    // CellCenters
    CellCenters CellLocation(Nx, Ny, 1);

    for (Index i = 0; i < CellLocation.X.size(); ++i) CellLocation.X[i] = (i + 1) * dx - dx / 2.0;

    for (Index i = 0; i < CellLocation.Y.size(); ++i) CellLocation.Y[i] = (i + 1) * dy - dy / 2.0;

    CellLocation.Z[0] = 0;

    // FaceCenters
    FaceCenters FaceLocation(Nx + 1, Ny + 1, 1);

    for (Index i = 0; i < FaceLocation.X.size(); ++i) FaceLocation.X[i] = i * dx;

    for (Index i = 0; i < FaceLocation.Y.size(); ++i) FaceLocation.Y[i] = i * dy;

    FaceLocation.Z[0] = 0;

    // prepare input data
    Vector3i dims(Nx, Ny, 1);
    VectorXi edges(1);
    edges << 1;
    VectorXi corners(4);
    corners << 1, Nx + 2, (Nx + 2) * (Ny + 1) + 1, (Nx + 2) * (Ny + 2);

    MS = MeshStructure(2.0, dims, cellsize, CellLocation, FaceLocation, corners, edges);
}

createMesh2D::createMesh2D(VectorXd& xFaceCenters, VectorXd& yFaceCenters)
{
    unsigned int Nx = (int)xFaceCenters.size() - 1;
    unsigned int Ny = (int)yFaceCenters.size() - 1;

    // CellSize
    CellSize cellsize(Nx + 2, Ny + 2, 1);

    cellsize.X[0]      = xFaceCenters[1] - xFaceCenters[0];
    cellsize.X[Nx + 1] = xFaceCenters[Nx] - xFaceCenters[Nx - 1];

    for (Index i = 1; i < cellsize.X.size() - 1; ++i) cellsize.X[i] = xFaceCenters[i] -
                                                                      xFaceCenters[i - 1];

    cellsize.Y[0]      = yFaceCenters[1] - yFaceCenters[0];
    cellsize.Y[Ny + 1] = yFaceCenters[Ny] - yFaceCenters[Ny - 1];

    for (Index i = 1; i < cellsize.Y.size() - 1; ++i) cellsize.Y[i] = yFaceCenters[i] -
                                                                      yFaceCenters[i - 1];

    cellsize.Z[0] = 0;

    // CellCenters
    CellCenters CellLocation(Nx, Ny, 1);

    for (Index i = 0; i < CellLocation.X.size(); ++i) CellLocation.X[i] = 0.5 * (xFaceCenters[i + 1]
                                                                                 + xFaceCenters[i]);

    for (Index i = 0; i < CellLocation.Y.size(); ++i) CellLocation.Y[i] = 0.5 * (yFaceCenters[i + 1]
                                                                                 + yFaceCenters[i]);

    CellLocation.Z[0] = 0;

    // FaceCenters
    FaceCenters FaceLocation(Nx + 1, Ny + 1, 1);
    FaceLocation.X    = xFaceCenters;
    FaceLocation.Y    = yFaceCenters;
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

    for (Index i = 0; i < cellsize.X.size(); ++i) cellsize.X[i] = dx;

    for (Index i = 0; i < cellsize.Y.size(); ++i) cellsize.Y[i] = dy;

    for (Index i = 0; i < cellsize.Z.size(); ++i) cellsize.Z[i] = dz;

    // CellCenters
    CellCenters CellLocation(Nx, Ny, Nz);

    for (Index i = 0; i < CellLocation.X.size(); ++i) CellLocation.X[i] = (i + 1) * dx - dx / 2.0;

    for (Index i = 0; i < CellLocation.Y.size(); ++i) CellLocation.Y[i] = (i + 1) * dy - dy / 2.0;

    for (Index i = 0; i < CellLocation.Z.size(); ++i) CellLocation.Z[i] = (i + 1) * dz - dz / 2.0;

    // FaceCenters
    FaceCenters FaceLocation(Nx + 1, Ny + 1, Nz + 1);

    for (Index i = 0; i < FaceLocation.X.size(); ++i) FaceLocation.X[i] = i * dx;

    for (Index i = 0; i < FaceLocation.Y.size(); ++i) FaceLocation.Y[i] = i * dy;

    for (Index i = 0; i < FaceLocation.Z.size(); ++i) FaceLocation.Z[i] = i * dz;

    // prepare input data
    Vector3i dims(Nx, Ny, Nz);
    VectorXi edges(4 * (Nx + Ny + Nz));

    for (unsigned int i = 0, j = 0; i < Nz; i++, j += 4) {
        edges[j]     = (Nx + 2) * (Ny + 2) * (i + 1) + 1;
        edges[j + 1] = (Nx + 2) * (Ny + 2) * (i + 1) + (Nx + 2);
        edges[j + 2] = (Nx + 2) * (Ny + 2) * (i + 2) - (Nx + 1);
        edges[j + 3] = (Nx + 2) * (Ny + 2) * (i + 2);
    }

    for (unsigned int i = 0, j = 4 * Nz; i < Ny; i++, j += 2) {
        edges[j]              = (Nx + 2) * (i + 1) + 1;
        edges[j + 1]          = (Nx + 2) * (i + 1) + (Nx + 2);
        edges[j + 2 * Ny]     = (Nx + 2) * (Ny + 2) * (Nz + 1) + (Nx + 2) * (i + 1) + 1;
        edges[j + 2 * Ny + 1] = (Nx + 2) * (Ny + 2) * (Nz + 1) + (Nx + 2) * (i + 1) + (Nx + 2);
    }

    for (unsigned int i = 0, j = 4 * (Nz + Ny); i < Nx; i++, j += 1) {
        edges[j]          = (i + 1) + 1;
        edges[j + 1 * Nx] = (i + 2) + (Nx + 2) * (Ny + 1);
        edges[j + 2 * Nx] = (Nx + 2) * (Ny + 2) * (Nz + 1) + (Nx + 2) - (Nx - i);
        edges[j + 3 * Nx] = (Nx + 2) * (Ny + 2) * (Nz + 2) - (Nx - i);
    }

    VectorXi corners(8);
    corners << 1,                                         Nx + 2,
        (Nx + 2) * (Ny + 1) + 1,                   (Nx + 2) * (Ny + 2),
        (Nx + 2) * (Ny + 2) * (Nz + 1) + 1,        (Nx + 2) * (Ny + 2) * (Nz + 1) + (Nx + 2),
        (Nx + 2) * (Ny + 2) * (Nz + 2) - (Nx + 1), (Nx + 2) * (Ny + 2) * (Nz + 2);

    MS = MeshStructure(3.0, dims, cellsize, CellLocation, FaceLocation, corners, edges);
}

createMesh3D::createMesh3D(VectorXd& xFaceCenters, VectorXd& yFaceCenters, VectorXd& zFaceCenters)
{
    unsigned int Nx = (int)xFaceCenters.size() - 1;
    unsigned int Ny = (int)yFaceCenters.size() - 1;
    unsigned int Nz = (int)zFaceCenters.size() - 1;

    // CellSize
    CellSize cellsize(Nx + 2, Ny + 2, Nz + 2);

    cellsize.X[0]      = xFaceCenters[1] - xFaceCenters[0];
    cellsize.X[Nx + 1] = xFaceCenters[Nx] - xFaceCenters[Nx - 1];

    for (unsigned int i = 1; i < cellsize.X.size() - 1; ++i) cellsize.X[i] = xFaceCenters[i] -
                                                                             xFaceCenters[i - 1];

    cellsize.Y[0]      = yFaceCenters[1] - yFaceCenters[0];
    cellsize.Y[Ny + 1] = yFaceCenters[Ny] - yFaceCenters[Ny - 1];

    for (unsigned int i = 1; i < cellsize.Y.size() - 1; ++i) cellsize.Y[i] = yFaceCenters[i] -
                                                                             yFaceCenters[i - 1];

    cellsize.Z[0]      = zFaceCenters[1] - zFaceCenters[0];
    cellsize.Z[Nz + 1] = zFaceCenters[Nz] - zFaceCenters[Nz - 1];

    for (unsigned int i = 1; i < cellsize.Z.size() - 1; ++i) cellsize.Z[i] = zFaceCenters[i] -
                                                                             zFaceCenters[i - 1];

    // CellCenters
    CellCenters CellLocation(Nx, Ny, Nz);

    for (unsigned int i = 0; i < CellLocation.X.size(); ++i) CellLocation.X[i] = 0.5 * (xFaceCenters[i + 1]
                                                                                        + xFaceCenters[i]);

    for (unsigned int i = 0; i < CellLocation.Y.size(); ++i) CellLocation.Y[i] = 0.5 * (yFaceCenters[i + 1]
                                                                                        + yFaceCenters[i]);

    for (unsigned int i = 0; i < CellLocation.Z.size(); ++i) CellLocation.Z[i] = 0.5 * (zFaceCenters[i + 1]
                                                                                        + zFaceCenters[i]);

    // FaceCenters
    FaceCenters FaceLocation(Nx + 1, Ny + 1, Nz + 1);
    FaceLocation.X = xFaceCenters;
    FaceLocation.Y = yFaceCenters;
    FaceLocation.Z = zFaceCenters;

    // prepare input data
    Vector3i dims(Nx, Ny, Nz);
    VectorXi edges(4 * (Nx + Ny + Nz));

    for (unsigned int i = 0, j = 0; i < Nz; i++, j += 4) {
        edges[j]     = (Nx + 2) * (Ny + 2) * (i + 1) + 1;
        edges[j + 1] = (Nx + 2) * (Ny + 2) * (i + 1) + (Nx + 2);
        edges[j + 2] = (Nx + 2) * (Ny + 2) * (i + 2) - (Nx + 1);
        edges[j + 3] = (Nx + 2) * (Ny + 2) * (i + 2);
    }

    for (unsigned int i = 0, j = 4 * Nz; i < Ny; i++, j += 2) {
        edges[j]              = (Nx + 2) * (i + 1) + 1;
        edges[j + 1]          = (Nx + 2) * (i + 1) + (Nx + 2);
        edges[j + 2 * Ny]     = (Nx + 2) * (Ny + 2) * (Nz + 1) + (Nx + 2) * (i + 1) + 1;
        edges[j + 2 * Ny + 1] = (Nx + 2) * (Ny + 2) * (Nz + 1) + (Nx + 2) * (i + 1) + (Nx + 2);
    }

    for (unsigned int i = 0, j = 4 * (Nz + Ny); i < Nx; i++, j += 1) {
        edges[j]          = (i + 1) + 1;
        edges[j + 1 * Nx] = (i + 2) + (Nx + 2) * (Ny + 1);
        edges[j + 2 * Nx] = (Nx + 2) * (Ny + 2) * (Nz + 1) + (Nx + 2) - (Nx - i);
        edges[j + 3 * Nx] = (Nx + 2) * (Ny + 2) * (Nz + 2) - (Nx - i);
    }

    VectorXi corners(8);
    corners << 1,                                         Nx + 2,
        (Nx + 2) * (Ny + 1) + 1,                   (Nx + 2) * (Ny + 2),
        (Nx + 2) * (Ny + 2) * (Nz + 1) + 1,        (Nx + 2) * (Ny + 2) * (Nz + 1) + (Nx + 2),
        (Nx + 2) * (Ny + 2) * (Nz + 2) - (Nx + 1), (Nx + 2) * (Ny + 2) * (Nz + 2);

    MS = MeshStructure(3.0, dims, cellsize, CellLocation, FaceLocation, corners, edges);
}

createMeshCylindrical1D::createMeshCylindrical1D(unsigned int Nr, double Lr)
{
    MS           = createMesh1D(Nr, Lr).MS;
    MS.Dimension = 1.8;
}

createMeshCylindrical1D::createMeshCylindrical1D(VectorXd& rFacelocation)
{
    MS           = createMesh1D(rFacelocation).MS;
    MS.Dimension = 1.8;
}

createMeshCylindrical2D::createMeshCylindrical2D(unsigned int Nr, unsigned int Ny, double Lr, double Ly)
{
    MS           = createMesh2D(Nr, Ny, Lr, Ly).MS;
    MS.Dimension = 2.5;
}

createMeshCylindrical2D::createMeshCylindrical2D(VectorXd& rFacelocation, VectorXd& yFacelocation)
{
    MS           = createMesh2D(rFacelocation, yFacelocation).MS;
    MS.Dimension = 2.5;
}

createMeshCylindrical3D::createMeshCylindrical3D(unsigned int Nr,
                                                 unsigned int Ny,
                                                 unsigned int Nz,
                                                 double       Lr,
                                                 double       Ly,
                                                 double       Lz)
{
    if (Lz > 2 * M_PI) {
        std::cout << "Tetta is higher than 2*pi. It is scaled to 2*pi" << std::endl;
        Lz = 2 * M_PI;
    }
    MS           = createMesh3D(Nr, Ny, Nz, Lr, Ly, Lz).MS;
    MS.Dimension = 3.2;
}

createMeshCylindrical3D::createMeshCylindrical3D(VectorXd& rFacelocation,
                                                 VectorXd& yFacelocation,
                                                 VectorXd& zFacelocation)
{
    double endElement = zFacelocation[zFacelocation.size() - 1];

    if (endElement > 2 * M_PI) {
        std::cout << "Tetta is higher than 2*pi. It is scaled to 2*pi" << std::endl;

        for (Index i = 0; i < zFacelocation.size(); ++i) zFacelocation[i] = zFacelocation[i] * 2 * M_PI / endElement;
    }
    MS           = createMesh3D(rFacelocation, yFacelocation, zFacelocation).MS;
    MS.Dimension = 3.2;
}

createMeshSpherical1D::createMeshSpherical1D(unsigned int Nr, double Lr)
{
    MS           = createMesh1D(Nr, Lr).MS;
    MS.Dimension = 1.8;
}

createMeshSpherical1D::createMeshSpherical1D(VectorXd& rFacelocation)
{
    MS           = createMesh1D(rFacelocation).MS;
    MS.Dimension = 1.8;
}

createMeshRadial2D::createMeshRadial2D(unsigned int Nr, unsigned int Ntetta, double Lr, double Ltetta)
{
    if (Ltetta > 2 * M_PI) {
        std::cout << "Tetta is higher than 2*pi. It is scaled to 2*pi" << std::endl;
        Ltetta = 2 * M_PI;
    }
    MS           = createMesh2D(Nr, Ntetta, Lr, Ltetta).MS;
    MS.Dimension = 2.8;
}

createMeshRadial2D::createMeshRadial2D(VectorXd& rFacelocation, VectorXd& tettaFacelocation)
{
    double endElement = tettaFacelocation[tettaFacelocation.size() - 1];

    if (endElement > 2 * M_PI) {
        std::cout << "Tetta is higher than 2*pi. It is scaled to 2*pi" << std::endl;

        for (Index i = 0; i < tettaFacelocation.size(); ++i) {
            tettaFacelocation[i] = tettaFacelocation[i] * 2 * M_PI / endElement;
        }
    }
    MS           = createMesh2D(rFacelocation, tettaFacelocation).MS;
    MS.Dimension = 2.8;
}

createMeshSpherical3D::createMeshSpherical3D(unsigned int Nr,
                                             unsigned int Ntetta,
                                             unsigned int Nphy,
                                             double       Lr,
                                             double       Ltetta,
                                             double       Lphy)
{
    if (Ltetta > 2 * M_PI) {
        std::cout << "Tetta is higher than 2*pi. It is scaled to 2*pi" << std::endl;
        Ltetta = 2 * M_PI;
    }

    if (Lphy > 2 * M_PI) {
        std::cout << "Phy is higher than 2*pi. It is scaled to 2*pi" << std::endl;
        Lphy = 2 * M_PI;
    }
    MS           = createMesh3D(Nr, Ntetta, Nphy, Lr, Ltetta, Lphy).MS;
    MS.Dimension = 3.5;
}

createMeshSpherical3D::createMeshSpherical3D(VectorXd& rFacelocation,
                                             VectorXd& tettaFacelocation,
                                             VectorXd& phyFacelocation)
{
    double endElement = tettaFacelocation[tettaFacelocation.size() - 1];

    if (endElement > 2 * M_PI) {
        std::cout << "Tetta is higher than 2*pi. It is scaled to 2*pi" << std::endl;


        for (int i = 0; i < (int)tettaFacelocation.size(); ++i) {
            tettaFacelocation[i] = tettaFacelocation[i] * 2 * M_PI / endElement;
        }
    }
    endElement = phyFacelocation[phyFacelocation.size() - 1];

    if (endElement > 2 * M_PI) {
        std::cout << "Phy is higher than 2*pi. It is scaled to 2*pi" << std::endl;


        for (Index i = 0; i < phyFacelocation.size(); ++i) {
            phyFacelocation[i] = phyFacelocation[i] * 2 * M_PI / endElement;
        }
    }
    MS           = createMesh3D(rFacelocation, tettaFacelocation, phyFacelocation).MS;
    MS.Dimension = 3.5;
}

sBC::sBC(MatrixXd& a, MatrixXd& b, MatrixXd& c, bool& periodic)
{
    A        = a;
    B        = b;
    C        = c;
    Periodic = periodic;
}

BoundaryCondition::BoundaryCondition(MeshStructure& domain,
                                     sBC          & left,
                                     sBC          & right,
                                     sBC          & bottom,
                                     sBC          & top,
                                     sBC          & back,
                                     sBC          & front)
{
    Domain = domain;
    Left   = left;
    Right  = right;
    Bottom = bottom;
    Top    = top;
    Back   = back;
    Front  = front;
}

BoundaryCondition createBC(const MeshStructure& m)
{
    auto d = m.Dimension;

    if (AreSame(d, 1) || AreSame(d, 1.5) || AreSame(d, 1.8)) return createBC1D(m);
    else if (AreSame(d, 2) || AreSame(d, 2.5) || AreSame(d, 2.8)) return createBC2D(m);
    else if (AreSame(d, 3) || AreSame(d, 3.2)) return createBC3D(m);
    else return BoundaryCondition();
}

BoundaryCondition createBC1D(const MeshStructure& m)
{
    BoundaryCondition BC;

    BC.Domain = m;
    BC.Right.A.resize(1,1); BC.Right.A << 1;
    BC.Right.B.resize(1, 1); BC.Right.B << 0;
    BC.Right.C.resize(1, 1); BC.Right.C << 0;
    BC.Right.Periodic = false;
    BC.Left.A.resize(1, 1); BC.Left.A << 1;
    BC.Left.B.resize(1, 1); BC.Left.B << 0;
    BC.Left.C.resize(1, 1); BC.Left.C << 0;
    BC.Left.Periodic = false;

    return BC;
}

BoundaryCondition createBC2D(const MeshStructure& m)
{
    BoundaryCondition BC;

    auto Nx = m.Dims[0];
    auto Ny = m.Dims[1];

    BC.Domain = m;

    // Define the top, bottom, right, and left boundary conditions
    // (default = Neumann, i.e., a = 1, b = 0, c = 0)
    BC.Top.A        = MatrixXd::Ones(Nx, 1);
    BC.Top.B        = MatrixXd::Zero(Nx, 1);
    BC.Top.C        = MatrixXd::Zero(Nx, 1);
    BC.Top.Periodic = false;

    BC.Bottom.A        = MatrixXd::Ones(Nx, 1);
    BC.Bottom.B        = MatrixXd::Zero(Nx, 1);
    BC.Bottom.C        = MatrixXd::Zero(Nx, 1);
    BC.Bottom.Periodic = false;

    BC.Right.A        = MatrixXd::Ones(Ny, 1);
    BC.Right.B        = MatrixXd::Zero(Ny, 1);
    BC.Right.C        = MatrixXd::Zero(Ny, 1);
    BC.Right.Periodic = false;

    BC.Left.A        = MatrixXd::Ones(Ny, 1);
    BC.Left.B        = MatrixXd::Zero(Ny, 1);
    BC.Left.C        = MatrixXd::Zero(Ny, 1);
    BC.Left.Periodic = false;

    return BC;
}

BoundaryCondition createBC3D(const MeshStructure& m)
{
    BoundaryCondition BC;

    auto Nx = m.Dims[0];
    auto Ny = m.Dims[1];
    auto Nz = m.Dims[2];

    BC.Domain = m;

    // Define the top, bottom, right, and left boundary conditions
    // (default = Neumann, i.e., a = 1, b = 0, c = 0)
    BC.Top.A        = MatrixXd::Ones(Nx, Nz);
    BC.Top.B        = MatrixXd::Zero(Nx, Nz);
    BC.Top.C        = MatrixXd::Zero(Nx, Nz);
    BC.Top.Periodic = false;

    BC.Bottom.A        = MatrixXd::Ones(Nx, Nz);
    BC.Bottom.B        = MatrixXd::Zero(Nx, Nz);
    BC.Bottom.C        = MatrixXd::Zero(Nx, Nz);
    BC.Bottom.Periodic = false;

    BC.Right.A        = MatrixXd::Ones(Ny, Nz);
    BC.Right.B        = MatrixXd::Zero(Ny, Nz);
    BC.Right.C        = MatrixXd::Zero(Ny, Nz);
    BC.Right.Periodic = false;

    BC.Left.A        = MatrixXd::Ones(Ny, Nz);
    BC.Left.B        = MatrixXd::Zero(Ny, Nz);
    BC.Left.C        = MatrixXd::Zero(Ny, Nz);
    BC.Left.Periodic = false;

    BC.Front.A        = MatrixXd::Ones(Nx, Ny);
    BC.Front.B        = MatrixXd::Zero(Nx, Ny);
    BC.Front.C        = MatrixXd::Zero(Nx, Ny);
    BC.Front.Periodic = false;

    BC.Back.A        = MatrixXd::Ones(Nx, Ny);
    BC.Back.B        = MatrixXd::Zero(Nx, Ny);
    BC.Back.C        = MatrixXd::Zero(Nx, Ny);
    BC.Back.Periodic = false;

    return BC;
}

std::tuple<SpMat, VectorXd>boundaryCondition(const BoundaryCondition& BC)
{
    double d = BC.Domain.Dimension;

    if (AreSame(d, 1) || AreSame(d, 1.5) || AreSame(d, 1.8)) return boundaryCondition1D(BC);
    else if (AreSame(d, 2) || AreSame(d, 2.5)) return boundaryCondition2D(BC);
    else if (AreSame(d, 2.8)) return boundaryConditionRadial2D(BC);
    else if (AreSame(d, 3)) return boundaryCondition3D(BC);
    else if (AreSame(d, 3.2)) return boundaryConditionCylindrical3D(BC);
    else return std::make_tuple(SpMat(), VectorXd());
}

std::tuple<SpMat, VectorXd>boundaryCondition1D(const BoundaryCondition& BC)
{
    // check BC validity
    if ((BC.Left.A.size() < 1) || (BC.Left.B.size() < 1) || (BC.Left.C.size() < 1) ||
        (BC.Right.A.size() < 1) || (BC.Right.B.size() < 1) || (BC.Right.C.size() < 1)) {
        std::cerr << "boundary condition is not set properly" << std::endl;
        return std::make_tuple(SpMat(), VectorXd());
    }

    // extract data from the mesh structure
    auto     Nx     = BC.Domain.Dims[0];
    double   dx_1   = BC.Domain.Cellsize.X[0];
    double   dx_end = BC.Domain.Cellsize.X.tail(1)[0];
    VectorXi G      = VectorXi::LinSpaced(Nx + 2, 0, Nx + 1);

    // number of boundary nodes:
    int nb = 8;

    // define the vectors to be used for the creation of the sparse matrix
    VectorXi ii = VectorXi::Zero(nb);
    VectorXi jj= VectorXi::Zero(nb);
    VectorXd s= VectorXd::Zero(nb);

    // define the RHS column vector
    VectorXd BCRHS= VectorXd::Zero(Nx + 2);
    int q = 0;

    // Assign values to the boundary condition matrix and the RHS vector based
    // on the BC structure
    if ((!BC.Right.Periodic) || (!BC.Left.Periodic)) {
        // non-periodic  boundary condition
        // Right boundary
        size_t i = (Nx + 2) - 1;

        // skip first counting, because in c++ we start counting index from 0
//        q           = q + 1;
        ii[q]       = G[i];  jj[q] = G[i];
        s[q]        = BC.Right.B(0, 0) / 2 + BC.Right.A(0, 0) / dx_end;
        q           = q + 1;
        ii[q]       = G[i];  jj[q] = G[i - 1];
        s[q]        = BC.Right.B(0, 0) / 2 - BC.Right.A(0, 0) / dx_end;
        BCRHS[G[i]] = BC.Right.C(0, 0);

        // Left boundary
        i           = 0;
        q           = q + 1;
        ii[q]       = G[i];  jj[q] = G[i + 1];
        s[q]        = -(BC.Left.B(0, 0) / 2 + BC.Left.A(0, 0) / dx_1);
        q           = q + 1;
        ii[q]       = G[i];  jj[q] = G[i];
        s[q]        = -(BC.Left.B(0, 0) / 2 - BC.Left.A(0, 0) / dx_1);
        BCRHS[G[i]] = -(BC.Left.C(0, 0));
    }
    else if ((BC.Right.Periodic) || (BC.Left.Periodic)) {
        // periodic boundary  condition
        // Right boundary
        size_t i = (Nx + 2) - 1;

//        q           = q;
        ii[q]       = G[i];  jj[q] = G[i];  s[q] = 1;
        q           = q + 1;
        ii[q]       = G[i];  jj[q] = G[i - 1];  s[q] = -1;
        q           = q + 1;
        ii[q]       = G[i];  jj[q] = G[0]; s[q] = dx_end / dx_1;
        q           = q + 1;
        ii[q]       = G[i];  jj[q] = G[1]; s[q] = -dx_end / dx_1;
        BCRHS[G[i]] = 0;

        // Left boundary
        i           = 0;
        q           = q + 1;
        ii[q]       = G[i];  jj[q] = G[i];  s[q] = 1;
        q           = q + 1;
        ii[q]       = G[i];  jj[q] = G[1];  s[q] = 1;
        q           = q + 1;
        ii[q]       = G[i];  jj[q] = G[Nx]; s[q] = -1;
        q           = q + 1;
        ii[q]       = G[i];  jj[q] = G[Nx + 1]; s[q] = -1;
        BCRHS[G[i]] = 0;
    }
    q = q + 1;

    // Build the sparse matrix of the boundary conditions
    SpMat BCMatrix(Nx + 2, Nx + 2);
    BCMatrix.reserve(VectorXi::Constant(Nx + 2, 2));

    for (int i = 0; i < q; i++) BCMatrix.coeffRef(ii[i], jj[i]) = s[i];

    // remove those zero inserted value
    BCMatrix.makeCompressed();
    return std::make_tuple(BCMatrix, BCRHS);
}

std::tuple<SpMat, VectorXd>boundaryCondition2D(const BoundaryCondition& BC)
{
    // extract data from the mesh structure
    unsigned int Nx     = BC.Domain.Dims[0];
    unsigned int Ny     = BC.Domain.Dims[1];
    VectorXd G_temp = VectorXd::LinSpaced((Nx + 2) * (Ny + 2),0,(Nx + 2) * (Ny + 2)-1);
    MatrixXd G = Eigen::Map<MatrixXd>(G_temp.data(),Nx+2, Ny+2);

    auto dx_1   = BC.Domain.Cellsize.X[0];
    auto dx_end = BC.Domain.Cellsize.X.tail(1)[0];
    auto dy_1   = BC.Domain.Cellsize.Y[0];
    auto dy_end = BC.Domain.Cellsize.Y.tail(1)[0];

    // number of boundary nodes:
    unsigned int nb = 8 * (Nx + Ny + 2);

    // define the vectors to be used for the creation of the sparse matrix
    VectorXi ii =VectorXi::Zero(nb);
    VectorXi jj=VectorXi::Zero(nb);
    VectorXd s=VectorXd::Zero(nb);

    // define the RHS column vector
    VectorXd BCRHS = VectorXd::Zero((Nx + 2) * (Ny + 2));

    // assign value to the corner nodes (useless cells)
//    q = 1:4;
    ii.head(4) = BC.Domain.Corners.array() - 1;
    jj.head(4) = BC.Domain.Corners.array() - 1;
    s.head(4) = VectorXd::Constant(4,(BC.Top.B/2 + BC.Top.A/dy_end).maxCoeff());
//    BCRHS(BC.Domain.Corners) = 0;

    // Assign values to the boundary condition matrix and the RHS vector based
    // on the BC structure

    if ((!BC.Top.Periodic ) && (!BC.Bottom.Periodic)) {
        // top boundary
        unsigned int j=Ny+1;
        VectorXi i = VectorXi::LinSpaced(Nx,1,Nx);
        VectorXi q = 3+VectorXi::LinSpaced(Nx,1,Nx).array();
        for (unsigned int idx = 0; idx < q.size(); ++idx) {
            ii(q[idx]) = G(i[idx],j);
            jj(q[idx]) = G(i[idx],j);
            s(q[idx]) = BC.Top.B(idx,0)/2 + BC.Top.A(idx,0)/dy_end;
        }
        q.array() += q.tail(1)[0] - 3;

        for (unsigned int idx = 0; idx < q.size(); ++idx) {
            ii(q[idx]) = G(i[idx],j);
            jj(q[idx]) = G(i[idx],j-1);
            s(q[idx]) = BC.Top.B(idx,0)/2 + BC.Top.A(idx,0)/dy_end;
        }
        BCRHS.segment(G(1,j),Nx) = BC.Top.C.col(0).segment(0,Nx);

        // Bottom boundary
        j=1;
//        i=2:Nx+1;
        q = 3+VectorXi::LinSpaced(Nx,1,Nx).array();
//        ii(q) = G(i,j);  jj(q) = G(i,j+1);  s(q) = -(BC.bottom.B/2 + BC.bottom.A/dy_1);
//        q = q(end)+(1:Nx);
//        ii(q) = G(i,j);  jj(q) = G(i,j); s(q) = -(BC.bottom.B/2 - BC.bottom.A/dy_1);
//        BCRHS(G(i,j)) = -(BC.bottom.C);
        for (unsigned int idx = 0; idx < q.size(); ++idx) {
            ii(q[idx]) = G(i[idx],j);
            jj(q[idx]) = G(i[idx],j+1);
            s(q[idx]) = -1*(BC.Top.B(idx,0)/2 + BC.Top.A(idx,0)/dy_end);
        }
        q.array() += q.tail(1)[0] - 3;

        for (unsigned int idx = 0; idx < q.size(); ++idx) {
            ii(q[idx]) = G(i[idx],j);
            jj(q[idx]) = G(i[idx],j);
            s(q[idx]) = -1*(BC.Top.B(idx,0)/2 - BC.Top.A(idx,0)/dy_end);
        }
        BCRHS.segment(G(1,j),Nx) = -1*BC.Top.C.col(0).segment(0,Nx);
    }
    else if ((BC.Top.Periodic) || (BC.Bottom.Periodic)) {// periodic  boundary
//        // top boundary
//        j=Ny+2;
//        i=2:Nx+1;
//        q = q(end)+(1:Nx);
//        ii(q) = G(i,j);  jj(q) = G(i,j);  s(q) = 1;
//        q = q(end)+(1:Nx);
//        ii(q) = G(i,j);  jj(q) = G(i,j-1);  s(q) = -1;
//        q = q(end)+(1:Nx);
//        ii(q) = G(i,j);  jj(q) = G(i,1); s(q) = dy_end/dy_1;
//        q = q(end)+(1:Nx);
//        ii(q) = G(i,j);  jj(q) = G(i,2); s(q) = -dy_end/dy_1;
//        BCRHS(G(i,j)) = 0;

//        // Bottom boundary
//        j=1;
//        i=2:Nx+1;
//        q = q(end)+(1:Nx);
//        ii(q) = G(i,j);  jj(q) = G(i,j);  s(q) = 1;
//        q = q(end)+(1:Nx);
//        ii(q) = G(i,j);  jj(q) = G(i,j+1);  s(q) = 1;
//        q = q(end)+(1:Nx);
//        ii(q) = G(i,j);  jj(q) = G(i,Ny+1); s(q) = -1;
//        q = q(end)+(1:Nx);
//        ii(q) = G(i,j);  jj(q) = G(i,Ny+2); s(q) = -1;
//        BCRHS(G(i,j)) = 0;
    }


//    if (BC.right.periodic == 0) && (BC.left.periodic == 0)
//        // Right boundary
//        i=Nx+2;
//        j=2:Ny+1;
//        q = q(end)+(1:Ny);
//        ii(q) = G(i,j);  jj(q) = G(i,j);  s(q) = BC.right.b/2 +
// BC.right.a/dx_end;
//        q = q(end)+(1:Ny);
//        ii(q) = G(i,j);  jj(q) = G(i-1,j); s(q) = BC.right.b/2 -
// BC.right.a/dx_end;
//        BCRHS(G(i,j)) = BC.right.c;

//        // Left boundary
//        i = 1;
//        j=2:Ny+1;
//        q = q(end)+(1:Ny);
//        ii(q) = G(i,j);  jj(q) = G(i+1,j);  s(q) = -(BC.left.b/2 +
// BC.left.a/dx_1);
//        q = q(end)+(1:Ny);
//        ii(q) = G(i,j);  jj(q) = G(i,j); s(q) = -(BC.left.b/2 -
// BC.left.a/dx_1);
//        BCRHS(G(i,j)) = -(BC.left.c);
//    elseif (BC.right.periodic == 1) || (BC.left.periodic == 1) // periodic
// boundary
//        // Right boundary
//        i=Nx+2;
//        j=2:Ny+1;
//        q = q(end)+(1:Ny);
//        ii(q) = G(i,j);  jj(q) = G(i,j);  s(q) = 1;
//        q = q(end)+(1:Ny);
//        ii(q) = G(i,j);  jj(q) = G(i-1,j);  s(q) = -1;
//        q = q(end)+(1:Ny);
//        ii(q) = G(i,j);  jj(q) = G(1,j); s(q) = dx_end/dx_1;
//        q = q(end)+(1:Ny);
//        ii(q) = G(i,j);  jj(q) = G(2,j); s(q) = -dx_end/dx_1;
//        BCRHS(G(i,j)) = 0;

//        // Left boundary
//        i = 1;
//        j=2:Ny+1;
//        q = q(end)+(1:Ny);
//        ii(q) = G(i,j);  jj(q) = G(i,j);  s(q) = 1;
//        q = q(end)+(1:Ny);
//        ii(q) = G(i,j);  jj(q) = G(i+1,j);  s(q) = 1;
//        q = q(end)+(1:Ny);
//        ii(q) = G(i,j);  jj(q) = G(Nx+1,j); s(q) = -1;
//        q = q(end)+(1:Ny);
//        ii(q) = G(i,j);  jj(q) = G(Nx+2,j); s(q) = -1;
//        BCRHS(G(i,j)) = 0;
//    end
//    // Build the sparse matrix of the boundary conditions
//    BCMatrix = sparse(ii(1:q(end)), jj(1:q(end)), s(1:q(end)), ...
//        (Nx+2)*(Ny+2), (Nx+2)*(Ny+2));

    SpMat BCMatrix;

    return std::make_tuple(BCMatrix, BCRHS);
}

std::tuple<SpMat, VectorXd>boundaryConditionRadial2D(const BoundaryCondition& BC)
{
    SpMat BCMatrix;
    VectorXd BCRHS;

    return std::make_tuple(BCMatrix, BCRHS);
}

std::tuple<SpMat, VectorXd>boundaryCondition3D(const BoundaryCondition& BC)
{
    SpMat BCMatrix;
    VectorXd BCRHS;

    return std::make_tuple(BCMatrix, BCRHS);
}

std::tuple<SpMat, VectorXd>boundaryConditionCylindrical3D(const BoundaryCondition& BC)
{
    SpMat BCMatrix;
    VectorXd BCRHS;

    return std::make_tuple(BCMatrix, BCRHS);
}

}
