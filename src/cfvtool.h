#ifndef CFVTOOL_H
#define CFVTOOL_H

#include <iostream>

#define _USE_MATH_DEFINES

#define AreSame(X, Y) ((fabs((X)-(Y))) < std::numeric_limits<double>::epsilon())

#include <Eigen/Dense>
#include <Eigen/Core>
#include <Eigen/Sparse>

namespace  CFVTool {
// Eigen initialization
using Eigen::VectorXd;
using Eigen::VectorXi;
using Eigen::MatrixXd;
using Eigen::Vector3i;

typedef Eigen::SparseMatrix<double> SpMat;

struct CellSize
{
    CellSize() {}

    CellSize(unsigned int xCell,
             unsigned int yCell,
             unsigned int zCell);

    VectorXd X;
    VectorXd Y;
    VectorXd Z;
};


struct CellCenters
{
    CellCenters() {}

    CellCenters(unsigned int xCell,
                unsigned int yCell,
                unsigned int zCell);

    VectorXd X;
    VectorXd Y;
    VectorXd Z;
};

struct FaceCenters
{
    FaceCenters() {}

    FaceCenters(unsigned int xCell,
                unsigned int yCell,
                unsigned int zCell);

    VectorXd X;
    VectorXd Y;
    VectorXd Z;
};

/*!
 * \brief The MeshStructure struct creates mesh over defined domain
 */
struct MeshStructure
{
    MeshStructure() {}

    MeshStructure(double       dimension,
                  Vector3i   & dims,
                  CellSize   & cellsize,
                  CellCenters& cellcenters,
                  FaceCenters& facecenters,
                  VectorXi   & corners,
                  VectorXi   & edges);

    ~MeshStructure();

    double      Dimension;
    Vector3i    Dims;
    CellSize    Cellsize;
    CellCenters Cellcenters;
    FaceCenters Facecenters;
    VectorXi    Corners;
    VectorXi    Edges;
};

/*!
 * \brief The createMesh struct is a parent class for all createMesh structures
 */
struct createMesh
{
    MeshStructure MS;
};

/*!
 * \brief The createMesh1D struct builds a uniform 1D mesh
 *
 * \see \ref(createMesh2D) and \ref(createMesh3D)
 */
struct createMesh1D : createMesh
{
    /*!
     * \brief createMesh1D builds a uniform 1D mesh
     * \param Nx is the number of cells in x (horizontal) direction
     * \param Lx is the domain length in x direction
     */
    createMesh1D(unsigned int Nx,
                 double       Lx);
    createMesh1D(VectorXd& xFaceCenters);
};


/*!
 * \brief The createMesh2D struct builds a uniform 2D mesh
 *
 * \see \ref(createMesh1D) and \ref(createMesh3D)
 */
struct createMesh2D : createMesh
{
    /*!
     * \brief createMesh2D builds a uniform 2D mesh
     * \param Nx is the number of cells in x (horizontal) direction
     * \param Ny is the number of cells in y (vertical) direction
     * \param Lx is the domain length in x direction
     * \param Ly is the domain length in y direction
     */
    createMesh2D(unsigned int Nx,
                 unsigned int Ny,
                 double       Lx,
                 double       Ly);
    createMesh2D(VectorXd& xFaceCenters,
                 VectorXd& yFaceCenters);
};


/*!
 * \brief The createMesh3D struct builds a uniform 2D mesh
 *
 * \see \ref(createMesh1D) and \ref(createMesh2D)
 */
struct createMesh3D : createMesh
{
    /*!
     * \brief createMesh3D builds a uniform 3D mesh
     * \param Nx is the number of cells in x (horizontal) direction
     * \param Ny is the number of cells in y (vertical) direction
     * \param Nz is the number of cells in z (perpendicular) direction
     * \param Lx is the domain length in x direction
     * \param Ly is the domain length in y direction
     * \param Lz is the domain length in y direction
     */
    createMesh3D(unsigned int Nx,
                 unsigned int Ny,
                 unsigned int Nz,
                 double       Lx,
                 double       Ly,
                 double       Lz);
    createMesh3D(VectorXd& xFaceCenters,
                 VectorXd& yFaceCenters,
                 VectorXd& zFaceCenters);
};

/*!
 * \brief The CreateMeshCylindrical1D struct builds a uniform 1D mesh (1D axial
 * symmetry)
 * \see CreateMeshCylindrical2D and CreateMeshCylindrical3D
 */
struct createMeshCylindrical1D : createMesh
{
    /*!
     * \brief CreateMeshCylindrical1D
     * \param Nr is the number of cells in r (radial) direction
     * \param Lr is the domain radius in r direction
     */
    createMeshCylindrical1D(unsigned int Nr,
                            double       Lr);
    createMeshCylindrical1D(VectorXd& rFacelocation);
};

/*!
 * \brief The CreateMeshCylindrical1D struct bbuilds a uniform 2D mesh on a
 * cylindrical coordinate
 * \see CreateMeshCylindrical1D and CreateMeshCylindrical3D
 */
struct createMeshCylindrical2D : createMesh
{
    /*!
     * \brief createMeshCylindrical2D
     * \param Nr is the number of cells in r (radial) direction
     * \param Ny is the number of cells in y (vertical) direction
     * \param Lr is the domain radius in r direction
     * \param Ly is the domain radius in y direction
     */
    createMeshCylindrical2D(unsigned int Nr,
                            unsigned int Ny,
                            double       Lr,
                            double       Ly);
    createMeshCylindrical2D(VectorXd& rFacelocation,
                            VectorXd& yFacelocation);
};

/*!
 * \brief The CreateMeshCylindrical3D struct builds a uniform 3D mesh (1D axial
 * symmetry)
 * \see CreateMeshCylindrical1D and CreateMeshCylindrical2D
 */
struct createMeshCylindrical3D : createMesh
{
    /*!
     * \brief createMeshCylindrical3D
     * \param Nr is the number of cells in r (radial) direction
     * \param Ny is the number of cells in y (vertical) direction
     * \param Ny is the number of cells in z (perpendicular) direction
     * \param Lr is the domain radius in r direction
     * \param Ly is the domain radius in y direction
     * \param Ly is the domain radius in z direction
     */
    createMeshCylindrical3D(unsigned int Nr,
                            unsigned int Ny,
                            unsigned int Nz,
                            double       Lr,
                            double       Ly,
                            double       Lz);
    createMeshCylindrical3D(VectorXd& rFacelocation,
                            VectorXd& yFacelocation,
                            VectorXd& zFacelocation);
};

/*!
 * \brief The createMeshSpherical1D struct builds a uniform 1D mesh (1D axial
 * symmetry)
 * \see createMeshRadial2D and createMeshSpherical3D
 */
struct createMeshSpherical1D : createMesh
{
    /*!
     * \brief createMeshSpherical1D
     * \param Nr is the number of cells in r (radial) direction
     * \param Lr is the domain radius in r direction
     */
    createMeshSpherical1D(unsigned int Nr,
                          double       Lr);
    createMeshSpherical1D(VectorXd& rFacelocation);
};

/*!
 * \brief The createMeshRadial2D struct builds a uniform 2D mesh on a
 * cylindrical coordinate
 * \see createMeshSpherical1D and createMeshSpherical3D
 */
struct createMeshRadial2D : createMesh
{
    /*!
     * \brief createMeshCylindrical2D
     * \param Nr is the number of cells in r (radial) direction
     * \param Ntetta is the number of cells in tetta direction
     * \param Lr is the domain radius in r direction
     * \param Ltetta is the domain radius in tetta direction
     */
    createMeshRadial2D(unsigned int Nr,
                       unsigned int Ntetta,
                       double       Lr,
                       double       Ltetta);
    createMeshRadial2D(VectorXd& rFacelocation,
                       VectorXd& tettaFacelocation);
};

/*!
 * \brief The createMeshSpherical3D struct builds a uniform 3D mesh
 * \see createMeshSpherical1D and createMeshRadial2D
 */
struct createMeshSpherical3D : createMesh
{
    /*!
     * \brief createMeshSpherical3D
     * \param Nr is the number of cells in r (radial) direction
     * \param Ntetta is the number of cells in y (vertical) direction
     * \param Nphy is the number of cells in z (perpendicular) direction
     * \param Lr is the domain radius in r direction
     * \param Ltetta is the domain radius in y direction
     * \param Lphy is the domain radius in z direction
     */
    createMeshSpherical3D(unsigned int Nr,
                          unsigned int Ntetta,
                          unsigned int Nphy,
                          double       Lr,
                          double       Ltetta,
                          double       Lphy);
    createMeshSpherical3D(VectorXd& rFacelocation,
                          VectorXd& tettaFacelocation,
                          VectorXd& phyFacelocation);
};

/*!
 * \brief The sBC struct contains the following equation
 * \latexonly a.\grad(\phi)+b.\phi=c
 */
struct sBC
{
    sBC() {}

    sBC(MatrixXd& a,
        MatrixXd& b,
        MatrixXd& c,
        bool    & periodic);

    MatrixXd A;
    MatrixXd B;
    MatrixXd C;
    bool     Periodic;
};

/*!
 * \brief The BoundaryCondition struct creates mesh over defined domain
 */
struct BoundaryCondition
{
    BoundaryCondition() {}

    BoundaryCondition(MeshStructure& domain,
                      sBC          & left,
                      sBC          & right,
                      sBC          & bottom,
                      sBC          & top,
                      sBC          & back,
                      sBC          & front);

    ~BoundaryCondition() {}

    MeshStructure Domain;
    sBC           Left;
    sBC           Right;
    sBC           Bottom;
    sBC           Top;
    sBC           Back;
    sBC           Front;
};

/*!
 * \brief The createBC function creates a boundary condition structure from a
 * mesh structure. The default boundary conditions on all boundaries are
 * Neumann. The index of each boundary condition is defined as:
 *      1:	Dirichlet
 *      2:	Neumann
 *      3:	Mixed
 */
BoundaryCondition createBC(const MeshStructure& m);


/*!
 * \brief The createBC function creates a boundary condition structure from a
 * mesh structure. The default boundary conditions on all boundaries are
 * Neumann. The index of each boundary condition is defined as:
 *      1:	Dirichlet
 *      2:	Neumann
 *      3:	Mixed
 */
BoundaryCondition                createBC1D(const MeshStructure& m);

/*!
 * \brief The createBC function creates a boundary condition structure from a
 * mesh structure. The default boundary conditions on all boundaries are
 * Neumann. The index of each boundary condition is defined as:
 *      1:	Dirichlet
 *      2:	Neumann
 *      3:	Mixed
 */
BoundaryCondition                createBC2D(const MeshStructure& m);

/*!
 * \brief The createBC function creates a boundary condition structure from a
 * mesh structure. The default boundary conditions on all boundaries are
 * Neumann. The index of each boundary condition is defined as:
 *      1:	Dirichlet
 *      2:	Neumann
 *      3:	Mixed
 */
BoundaryCondition                createBC3D(const MeshStructure& m);

/*!
 * \brief boundaryCondition creates the matrix of coefficient and RHS vector
 * \param BC is a struct of BoundaryCondition
 * \return BCMatrix:an square sparse matrix and BCRHS: a column vector of values
 */
std::tuple<SpMat, VectorXd> boundaryCondition(const BoundaryCondition& BC);

/*!
 * \brief boundaryCondition1D It creates the matrix of coefficient based on the
 * BC structure provided by the user. It also generates the right hand side
 * vector of the linear system of equations
 * \param BC is a struct of BoundaryCondition
 * \return BCMatrix:an square sparse matrix and BCRHS: a column vector of values
 */
std::tuple<SpMat, VectorXd>boundaryCondition1D(const BoundaryCondition& BC);

/*!
 * \brief boundaryCondition2D It creates the matrix of coefficient based on the
 * BC structure provided by the user. It also generates the right hand side
 * vector of the linear system of equations
 * \param BC is a struct of BoundaryCondition
 * \return BCMatrix:an square sparse matrix and BCRHS: a column vector of values
 */
std::tuple<SpMat, VectorXd>boundaryCondition2D(const BoundaryCondition& BC);

/*!
 * \brief boundaryConditionRadial2D It creates the matrix of coefficient based
 * on the
 * BC structure provided by the user. It also generates the right hand side
 * vector of the linear system of equations
 * \param BC is a struct of BoundaryCondition
 * \return BCMatrix:an square sparse matrix and BCRHS: a column vector of values
 */
std::tuple<SpMat, VectorXd>boundaryConditionRadial2D(const BoundaryCondition& BC);

/*!
 * \brief boundaryCondition3D It creates the matrix of coefficient based on the
 * BC structure provided by the user. It also generates the right hand side
 * vector of the linear system of equations
 * \param BC is a struct of BoundaryCondition
 * \return BCMatrix:an square sparse matrix and BCRHS: a column vector of values
 */
std::tuple<SpMat, VectorXd>boundaryCondition3D(const BoundaryCondition& BC);

/*!
 * \brief boundaryConditionCylindrical3D It creates the matrix of coefficient
 * based on the
 * BC structure provided by the user. It also generates the right hand side
 * vector of the linear system of equations
 * \param BC is a struct of BoundaryCondition
 * \return BCMatrix:an square sparse matrix and BCRHS: a column vector of values
 */
std::tuple<SpMat, VectorXd>boundaryConditionCylindrical3D(const BoundaryCondition& BC);
}
#endif // CFVTOOL_H
