/**
 * @file SolvePDE.hpp
 * @brief Linear solvers for the assembled finite-volume system.
 *
 * @details
 * After discretization the discrete problem is \f$\mathbf{M}\boldsymbol{\phi}=\mathbf{b}\f$.
 * `solvePDE` factorizes \f$\mathbf{M}\f$ and returns the solution as a `CellVariable`.
 *
 * Workflow: @ref solvers_and_pipeline.
 */

#ifndef CFVTOOL_SOLVERS_H
#define CFVTOOL_SOLVERS_H

#include "fields/FieldVariables.hpp"

namespace CFVTool
{

    /**
     * @defgroup cfvtool_solvers Solvers
     * @brief Solve \f$\mathbf{M}\boldsymbol{\phi}=\mathbf{b}\f$ and explicit time stepping.
     * @{
     */

    /**
     * @brief Solve \f$\mathbf{M}\mathbf{x}=\mathbf{b}\f$ for any square sparse system.
     *
     * Rows and columns are scaled first, so equations with very different units (pressure and
     * saturation, or permeabilities near \f$10^{-15}\f$) can be solved together.
     * Throws `std::runtime_error` if the matrix has NaN entries or an empty row, if the sparse
     * factorization finds it singular, or if the solution is not finite.
     *
     * **Algorithm:** `Eigen::SparseLU`. A singular system with fewer than 500 rows is solved with
     * dense orthogonal decomposition instead, which gives a least-squares solution.
     */
    VectorXd solveLinearSystem(const SpMat &M, const VectorXd &RHS);

    /**
     * @brief Solve the sparse (or small dense) linear FV system.
     *
     * @param mesh Grid used to reshape the solution vector.
     * @param M Total system matrix (diffusion + convection + BC + transient + …).
     * @param RHS Right-hand side \f$\mathbf{b}\f$.
     * @return `CellVariable` with ghost cells included in `Value`.
     *
     * Uses `solveLinearSystem`. For coupled equations use `solveBlockPDE`.
     */
    CellVariable solvePDE(const MeshStructure &mesh, const SpMat &M, const VectorXd &RHS);

    /**
     * @brief Explicit Euler update \f$\boldsymbol{\phi}^{n+1} = \boldsymbol{\phi}^{n} + \Delta t\,\mathbf{RHS}\f$.
     *
     * Re-applies `cellBoundary` via `createCellVariable` so ghosts match BC before the next flux evaluation.
     *
     * @param phi_old Solution at time \f$n\f$.
     * @param dt Time step.
     * @param RHS Rate vector (typically \f$-\mathbf{M}\boldsymbol{\phi}/\alpha\f$ assembled externally).
     * @param BC Boundary condition for ghost refresh.
     */
    CellVariable solveExplicitPDE(const CellVariable &phi_old, double dt,
                                  const VectorXd &RHS, const BoundaryCondition &BC);
    /** @overload Update \f$\phi^{n+1} = \phi^n + \Delta t\,\mathbf{RHS}/\alpha\f$ with a coefficient per cell. */
    CellVariable solveExplicitPDE(const CellVariable &phi_old, double dt, const VectorXd &RHS,
                                  const BoundaryCondition &BC, const CellVariable &alfa);

    /** @} */ // cfvtool_solvers

} // namespace CFVTool

#endif // CFVTOOL_SOLVERS_H
