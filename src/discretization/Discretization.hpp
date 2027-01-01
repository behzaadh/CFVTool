/**
 * @file Discretization.hpp
 * @brief Finite-volume discretization of diffusion, convection, transient, and source terms.
 *
 * @details
 * Each function returns a sparse matrix \f$\mathbf{M}\f$ such that \f$\mathbf{M}\boldsymbol{\phi}\f$
 * approximates the spatial operator applied to the field (sources may return RHS vectors).
 *
 * Stencil derivations: @ref discretization_operators.
 * Assembly implementation: `Discretization.cpp` using @ref sparse_assembly.
 *
 * @see diffusionTerm, convectionTerm, transientTerm
 */

#ifndef CFVTOOL_DISCRETIZATION_H
#define CFVTOOL_DISCRETIZATION_H

#include "cfvtool.h"
#include <string>

namespace CFVTool
{

    struct FaceVariable;
    struct CellVariable;
    struct CellVector;

    /**
     * @defgroup cfvtool_discretization Discretization operators
     * @brief Sparse-matrix assembly for PDE terms.
     * @{
     */

    /**
     * @brief Diffusion \f$\nabla\cdot(D\nabla\phi)\f$ on any mesh geometry.
     * @param D Face diffusivity, e.g. from `harmonicMean`.
     */
    SpMat diffusionTerm(const FaceVariable &D);

    /**
     * @brief Central-difference convection \f$\nabla\cdot(\mathbf{u}\phi)\f$ on any mesh geometry.
     * @param u Face velocity components (`Xvalue`, `Yvalue`, `Zvalue`).
     */
    SpMat convectionTerm(const FaceVariable &u);

    /** @brief First-order upwind convection (monotone, for advection-dominated flow). */
    SpMat convectionUpwindTerm(const FaceVariable &u);

    /**
     * @brief TVD limited convection: upwind matrix \f$M\f$ plus explicit correction RHS.
     * @param u Face velocity.
     * @param phi Current field (for limiter ratios).
     * @param limiter Limiter name (`"SUPERBEE"`, `"MinMod"`, `"VanLeer"`, …).
     * @return `(M, RHS)` where the higher-order correction lives in `RHS`. When \p phi has
     *         converged, `M*phi - RHS` equals the divergence of `u * tvdMean(phi, u, limiter)`.
     */
    std::tuple<SpMat, VectorXd>
    convectionTvdTerm(const FaceVariable &u, const CellVariable &phi, const std::string &limiter = "SUPERBEE");

    /** @brief Explicit TVD higher-order correction RHS only (for IMEX iterations). */
    VectorXd convectionTvdRHS(const FaceVariable &u, const CellVariable &phi, const std::string &limiter = "SUPERBEE");

    /** @name Per-geometry names
     * Kept for source compatibility. The geometry is always taken from the mesh.
     * @{ */
    inline SpMat diffusionTerm1D(const FaceVariable &D) { return diffusionTerm(D); }
    inline SpMat diffusionTerm2D(const FaceVariable &D) { return diffusionTerm(D); }
    inline SpMat diffusionTerm3D(const FaceVariable &D) { return diffusionTerm(D); }
    inline SpMat diffusionTermCylindrical1D(const FaceVariable &D) { return diffusionTerm(D); }
    inline SpMat diffusionTermSpherical1D(const FaceVariable &D) { return diffusionTerm(D); }
    inline SpMat convectionTerm1D(const FaceVariable &u) { return convectionTerm(u); }
    inline SpMat convectionTerm2D(const FaceVariable &u) { return convectionTerm(u); }
    inline SpMat convectionTerm3D(const FaceVariable &u) { return convectionTerm(u); }
    inline SpMat convectionUpwindTerm1D(const FaceVariable &u) { return convectionUpwindTerm(u); }
    inline SpMat convectionUpwindTerm2D(const FaceVariable &u) { return convectionUpwindTerm(u); }
    inline SpMat convectionUpwindTerm3D(const FaceVariable &u) { return convectionUpwindTerm(u); }
    inline std::tuple<SpMat, VectorXd>
    convectionTvdTerm1D(const FaceVariable &u, const CellVariable &phi, const std::string &limiter)
    {
        return convectionTvdTerm(u, phi, limiter);
    }
    inline std::tuple<SpMat, VectorXd>
    convectionTvdTerm2D(const FaceVariable &u, const CellVariable &phi, const std::string &limiter)
    {
        return convectionTvdTerm(u, phi, limiter);
    }
    /** @} */

    /**
     * @brief Implicit Euler transient term \f$\alpha(\phi^{n+1}-\phi^n)/\Delta t\f$.
     * @param phi_old Previous time level.
     * @param dt Time step \f$\Delta t\f$.
     * @param alfa Transient coefficient \f$\alpha\f$ (default 1).
     * @return `(M_trans, b_trans)` — add to system matrix and RHS.
     */
    std::tuple<SpMat, VectorXd> transientTerm(const CellVariable &phi_old, double dt, double alfa = 1.0);
    /** @overload Coefficient that varies from cell to cell, such as porosity. */
    std::tuple<SpMat, VectorXd> transientTerm(const CellVariable &phi_old, double dt, const CellVariable &alfa);

    /**
     * @brief Linear source \f$k\phi\f$ — diagonal matrix from coefficient field \p k.
     * Works for 1D/2D/3D using interior cell values of \p k.
     */
    SpMat linearSourceTerm(const CellVariable &k);

    /** @brief Linear source \f$\beta\phi\f$ — constant coefficient over the mesh. */
    SpMat linearSourceTerm(const MeshStructure &mesh, double beta);

    /**
     * @brief Constant source \f$\gamma\f$ — uniform dense RHS vector over the mesh.
     */
    VectorXd constantSourceTerm(const MeshStructure &mesh, double gamma);

    /** @brief Constant (explicit) source RHS from a cell field \p phi. */
    VectorXd constantSourceTerm(const CellVariable &phi);

    /** @brief Face gradient \f$\nabla\phi\f$ using ghost values (calculus). */
    FaceVariable gradientTerm(const CellVariable &phi);

    /**
     * @brief Gradient at cell centres, from linearly interpolated face values.
     *
     * Needs ghost values that satisfy the boundary conditions. On non-uniform meshes the
     * result is exact for linear fields.
     */
    CellVector gradientCellTerm(const CellVariable &phi);

    /** @brief Divergence of a face flux \f$\nabla\cdot\mathbf{F}\f$ as an RHS vector (calculus). */
    VectorXd divergenceTerm(const FaceVariable &F);

    /**
     * @brief Time derivative term as a cell field \f$(\phi-\phi_{old})/\Delta t\f$.
     */
    CellVariable ddtTerm(const CellVariable &phi, const CellVariable &phi_old, double dt,
                         const BoundaryCondition &BC);

    /** @} */ // cfvtool_discretization

} // namespace CFVTool

#endif // CFVTOOL_DISCRETIZATION_H
