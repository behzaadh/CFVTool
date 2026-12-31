/**
 * @file SolvePDE.hpp
 * @brief Linear solvers for the assembled finite-volume system.
 *
 * @details
 * After discretization the discrete problem is \(\mathbf{M}\boldsymbol{\phi}=\mathbf{b}\).
 * `solvePDE` factorizes \(\mathbf{M}\) and returns the solution as a `CellVariable`.
 *
 * Workflow: @ref solvers_and_pipeline.
 */

#ifndef CFVTOOL_SOLVERS_H
#define CFVTOOL_SOLVERS_H

#include "fields/FieldVariables.hpp"

namespace CFVTool {

/**
 * @defgroup cfvtool_solvers Solvers
 * @brief Solve \(\mathbf{M}\boldsymbol{\phi}=\mathbf{b}\) and explicit time stepping.
 * @{
 */

/**
 * @brief Solve the sparse (or small dense) linear FV system.
 *
 * @param mesh Grid used to reshape the solution vector.
 * @param M Total system matrix (diffusion + convection + BC + transient + …).
 * @param RHS Right-hand side \(\mathbf{b}\).
 * @return `CellVariable` with ghost cells included in `Value`.
 *
 * **Algorithm:** `M.rows() < 500` → dense QR; else `Eigen::SparseLU`.
 */
CellVariable solvePDE(const MeshStructure& mesh, const SpMat& M, const VectorXd& RHS);

/**
 * @brief Explicit Euler update \(\boldsymbol{\phi}^{n+1} = \boldsymbol{\phi}^{n} + \Delta t\,\mathbf{RHS}\).
 *
 * Re-applies `cellBoundary` via `createCellVariable` so ghosts match BC before the next flux evaluation.
 *
 * @param phi_old Solution at time \(n\).
 * @param dt Time step.
 * @param RHS Rate vector (typically \(-\mathbf{M}\boldsymbol{\phi}/\alpha\) assembled externally).
 * @param BC Boundary condition for ghost refresh.
 */
CellVariable solveExplicitPDE(const CellVariable& phi_old, double dt,
                              const VectorXd& RHS, const BoundaryCondition& BC);

/** @} */ // cfvtool_solvers

} // namespace CFVTool

#endif // CFVTOOL_SOLVERS_H
