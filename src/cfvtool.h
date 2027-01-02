/**
 * @file cfvtool.h
 * @brief Umbrella header: mesh generation, boundary conditions, and module includes.
 *
 * @details
 * CFVTool solves structured-grid finite-volume discretizations of
 * \f[
 * \alpha \frac{\partial\phi}{\partial t}
 * + \nabla\cdot(\mathbf{u}\phi)
 * + \nabla\cdot(-\mathcal{D}\nabla\phi)
 * + \beta\phi + \gamma = 0
 * \f]
 *
 * **Book chapters:** @ref fv_fundamentals, @ref mesh_and_indexing,
 * @ref boundary_conditions, @ref discretization_operators, @ref solvers_and_pipeline.
 *
 * Additional modules (included at the bottom of this file):
 * - @ref cfvtool_fields — `CellVariable`, `FaceVariable`
 * - @ref cfvtool_discretization — `diffusionTerm`, `convectionTerm`, …
 * - @ref cfvtool_solvers — `solvePDE`
 * - @ref cfvtool_visualization — `exportVtu`
 */

#ifndef CFVTOOL_H
#define CFVTOOL_H

#include "CFVTool_global.h"

#include <iostream>
#include <tuple>

#include <Eigen/Dense>
#include <Eigen/Core>
#include <Eigen/Sparse>

namespace CFVTool
{

    using Eigen::MatrixXd;
    using Eigen::Vector3i;
    using Eigen::VectorXd;
    using Eigen::VectorXi;

    /** @brief Eigen sparse matrix type used for all FV operators. */
    typedef Eigen::SparseMatrix<double> SpMat;

    /**
     * @defgroup cfvtool_mesh Mesh generation
     * @brief Structured mesh metrics: cell sizes, centers, face locations.
     *
     * A mesh stores \f$N_x\times N_y\times N_z\f$ **interior** cells plus one ghost
     * layer on each side. See @ref mesh_and_indexing.
     * @{
     */

    /**
     * @brief Cell widths along each coordinate direction (includes ghost cells).
     *
     * For 1D, `X` has length \f$N_x+2\f$; `Y` and `Z` are placeholders.
     */
    struct CellSize
    {
        CellSize() {}

        CellSize(unsigned int xCell, unsigned int yCell, unsigned int zCell);

        VectorXd X; ///< \f$\Delta x\f$ per column index
        VectorXd Y; ///< \f$\Delta y\f$ per row index
        VectorXd Z; ///< \f$\Delta z\f$ per layer index
    };

    /** @brief Physical coordinates of cell centers \f$x_P, y_P, z_P\f$. */
    struct CellCenters
    {
        CellCenters() {}

        CellCenters(unsigned int xCell, unsigned int yCell, unsigned int zCell);

        VectorXd X;
        VectorXd Y;
        VectorXd Z;
    };

    /** @brief Physical coordinates of face centers (flux evaluation points). */
    struct FaceCenters
    {
        FaceCenters() {}

        FaceCenters(unsigned int xCell, unsigned int yCell, unsigned int zCell);

        VectorXd X;
        VectorXd Y;
        VectorXd Z;
    };

    /**
     * @brief Complete description of a structured control-volume grid.
     *
     * | Member | Role |
     * |--------|------|
     * | `Dimension` | Geometry tag — @ref mesh_types |
     * | `Dims` | `(Nx, Ny, Nz)` interior counts |
     * | `Cellsize` | Metric spacing |
     * | `Cellcenters`, `Facecenters` | Physical coordinates |
     * | `Corners`, `Edges` | BC topology metadata |
     */
    struct MeshStructure
    {
        MeshStructure() {}

        MeshStructure(double dimension,
                      Vector3i &dims,
                      CellSize &cellsize,
                      CellCenters &cellcenters,
                      FaceCenters &facecenters,
                      VectorXi &corners,
                      VectorXi &edges);

        ~MeshStructure();

        double Dimension;
        Vector3i Dims;
        CellSize Cellsize;
        CellCenters Cellcenters;
        FaceCenters Facecenters;
        VectorXi Corners;
        VectorXi Edges;
    };

    /** @brief Base wrapper returning `MS` for all `createMesh*` factories. */
    struct createMesh
    {
        MeshStructure MS;
    };

    /**
     * @brief Uniform or face-list 1D Cartesian mesh on \f$[0,L_x]\f$.
     * @param Nx Number of interior cells.
     * @param Lx Domain length.
     */
    struct createMesh1D : createMesh
    {
        createMesh1D(unsigned int Nx, double Lx);
        createMesh1D(VectorXd &xFaceCenters);
    };

    /**
     * @brief 2D Cartesian mesh on \f$[0,L_x]\times[0,L_y]\f$.
     */
    struct createMesh2D : createMesh
    {
        createMesh2D(unsigned int Nx, unsigned int Ny, double Lx, double Ly);
        createMesh2D(VectorXd &xFaceCenters, VectorXd &yFaceCenters);
    };

    /** @brief 3D Cartesian mesh. */
    struct createMesh3D : createMesh
    {
        createMesh3D(unsigned int Nx, unsigned int Ny, unsigned int Nz,
                     double Lx, double Ly, double Lz);
        createMesh3D(VectorXd &xFaceCenters, VectorXd &yFaceCenters, VectorXd &zFaceCenters);
    };

    /** @brief 1D mesh in cylindrical radius \f$r\f$ (`eCylindrical_1D`). */
    struct createMeshCylindrical1D : createMesh
    {
        createMeshCylindrical1D(unsigned int Nr, double Lr);
        createMeshCylindrical1D(VectorXd &rFacelocation);
    };

    /** @brief 2D axisymmetric \f$(r,z)\f$ mesh (`eCylindrical_2D`). */
    struct createMeshCylindrical2D : createMesh
    {
        createMeshCylindrical2D(unsigned int Nr, unsigned int Ny, double Lr, double Ly);
        createMeshCylindrical2D(VectorXd &rFacelocation, VectorXd &yFacelocation);
    };

    /** @brief 3D cylindrical \f$(r,\theta,z)\f$ mesh (`eCylindrical_3D`). */
    struct createMeshCylindrical3D : createMesh
    {
        createMeshCylindrical3D(unsigned int Nr, unsigned int Ntetta, unsigned int Nz,
                                double Lr, double Ltetta, double Lz);
        createMeshCylindrical3D(VectorXd &rFacelocation, VectorXd &tettaFacelocation,
                                VectorXd &zFacelocation);
    };

    /** @brief 1D spherical radial mesh (`eSpherical_1D`). */
    struct createMeshSpherical1D : createMesh
    {
        createMeshSpherical1D(unsigned int Nr, double Lr);
        createMeshSpherical1D(VectorXd &rFacelocation);
    };

    /** @brief 2D polar \f$(r,\theta)\f$ mesh (`eRadial_2D`). */
    struct createMeshRadial2D : createMesh
    {
        createMeshRadial2D(unsigned int Nr, unsigned int Ntetta, double Lr, double Ltetta);
        createMeshRadial2D(VectorXd &rFacelocation, VectorXd &tettaFacelocation);
    };

    /** @brief 3D spherical mesh (`eSpherical_3D`). */
    struct createMeshSpherical3D : createMesh
    {
        createMeshSpherical3D(unsigned int Nr, unsigned int Ntetta, unsigned int Nphy,
                              double Lr, double Ltetta, double Lphy);
        createMeshSpherical3D(VectorXd &rFacelocation, VectorXd &tettaFacelocation,
                              VectorXd &phyFacelocation);
    };

    /** @} */ // cfvtool_mesh

    /**
     * @defgroup cfvtool_boundary Boundary conditions
     * @brief Robin BC specification and sparse matrix assembly.
     *
     * General face condition: \f$A\,\partial\phi/\partial x + B\,\phi = C\f$. The derivative follows the axis
     * of the side (x, y or z), not the outward normal: on `Left`, `Bottom` and `Back` it points into the domain.
     * See @ref boundary_conditions.
     * @{
     */

    /**
     * @brief Coefficients for one boundary face (or edge in 2D/3D).
     *
     * `A`, `B`, `C` have one row per tangential index. `Periodic` enables
     * periodic coupling instead of Robin data.
     */
    struct sBC
    {
        sBC() {}

        sBC(MatrixXd &a, MatrixXd &b, MatrixXd &c, bool &periodic);

        MatrixXd A;
        MatrixXd B;
        MatrixXd C;
        bool Periodic = false;
    };

    /**
     * @brief Full boundary description for a mesh.
     *
     * 1D uses `Left`/`Right`; 2D adds `Top`/`Bottom`; 3D adds `Back`/`Front`.
     */
    struct BoundaryCondition
    {
        BoundaryCondition() {}

        BoundaryCondition(MeshStructure &domain,
                          sBC &left,
                          sBC &right,
                          sBC &bottom,
                          sBC &top,
                          sBC &back,
                          sBC &front);

        ~BoundaryCondition() {}

        MeshStructure Domain;
        sBC Left;
        sBC Right;
        sBC Bottom;
        sBC Top;
        sBC Back;
        sBC Front;
    };

    /** @brief Boundary conditions of the right size for a mesh, with zero gradient (`A = 1`, `B = C = 0`). */
    BoundaryCondition createBC(const MeshStructure &m);
    BoundaryCondition createBC1D(const MeshStructure &m);
    BoundaryCondition createBC2D(const MeshStructure &m);
    BoundaryCondition createBC3D(const MeshStructure &m);

    /**
     * @brief Assemble boundary operator \f$\mathbf{M}_{bc}\f$ and RHS \f$\mathbf{b}_{bc}\f$.
     * @param BC Boundary data. Throws `std::invalid_argument` if `A`, `B` or `C` of a side does not
     *           have one value per boundary face.
     * @return Tuple `(SpMat, VectorXd)` added to total system.
     * @see boundaryCondition1D, boundaryCondition2D, boundaryCondition3D
     */
    std::tuple<SpMat, VectorXd> boundaryCondition(const BoundaryCondition &BC);
    std::tuple<SpMat, VectorXd> boundaryCondition1D(const BoundaryCondition &BC);
    std::tuple<SpMat, VectorXd> boundaryCondition2D(const BoundaryCondition &BC);
    std::tuple<SpMat, VectorXd> boundaryConditionRadial2D(const BoundaryCondition &BC);
    std::tuple<SpMat, VectorXd> boundaryCondition3D(const BoundaryCondition &BC);
    std::tuple<SpMat, VectorXd> boundaryConditionCylindrical3D(const BoundaryCondition &BC);

    /** @} */ // cfvtool_boundary

} // namespace CFVTool

#include "fields/FieldVariables.hpp"
#include "fields/FieldOperations.hpp"
#include "discretization/Discretization.hpp"
#include "discretization/RhieChow.hpp"
#include "solvers/SolvePDE.hpp"
#include "solvers/BlockSystem.hpp"
#include "physics/TwoPhaseFlow.hpp"
#include "physics/RandomField.hpp"
#include "visualization/VtuWriter.hpp"

#endif // CFVTOOL_H
