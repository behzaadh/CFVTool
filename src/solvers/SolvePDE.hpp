/**
 * @file SolvePDE.hpp
 * @brief Linear solvers for the assembled finite-volume system.
 *
 * @details
 * After discretization the discrete problem is \f$\mathbf{M}\boldsymbol{\phi}=\mathbf{b}\f$.
 * `solvePDE` solves it and returns the solution as a `CellVariable`. `SolverOptions` chooses
 * between a direct and an iterative method.
 *
 * Workflow: @ref solvers_and_pipeline.
 */

#ifndef CFVTOOL_SOLVERS_H
#define CFVTOOL_SOLVERS_H

#include "fields/FieldVariables.hpp"
#include "solvers/SolverOptions.hpp"

#include <memory>
#include <vector>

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
     * system is singular and has no solution, if the iterative solver does not reach the tolerance, or if
     * the solution is not finite.
     *
     * **Direct:** `Eigen::SparseLU`, or the multi-threaded MKL PARDISO if the library is built with
     * `CFVTOOL_ENABLE_MKL`. A singular system with fewer than 500 rows is solved with dense
     * orthogonal decomposition instead, which gives a least-squares solution.
     *
     * **Iterative:** `Eigen::BiCGSTAB`. Its matrix products use several threads if the library is
     * built with `CFVTOOL_ENABLE_OPENMP`. With `SolverLibrary::MKL`, the multi-threaded FGMRES of MKL.
     */
    VectorXd solveLinearSystem(const SpMat &M, const VectorXd &RHS, const SolverOptions &options = {});

    /**
     * @brief Solve the sparse linear FV system.
     *
     * @param mesh Grid used to reshape the solution vector.
     * @param M Total system matrix (diffusion + convection + BC + transient + …).
     * @param RHS Right-hand side \f$\mathbf{b}\f$.
     * @param options Direct (default) or iterative solver.
     * @return `CellVariable` with ghost cells included in `Value`.
     *
     * Uses `solveLinearSystem`. For coupled equations use `solveBlockPDE`, and for many time steps
     * use `PDESolver`.
     */
    CellVariable solvePDE(const MeshStructure &mesh, const SpMat &M, const VectorXd &RHS,
                          const SolverOptions &options = {});

    /**
     * @brief Solver to keep during a simulation. It repeats only the work that a new matrix needs.
     *
     * @code
     * PDESolver solver(options);
     * for (...) // time steps
     *     phi = solver.solvePDE(mesh, M, RHS);
     * @endcode
     *
     * The results are those of the functions with the same names, up to rounding.
     * - **Same matrix, new right-hand side:** both direct solvers use the factorization again.
     * - **New values at the same positions:** the direct solver of MKL (PARDISO) uses its analysis of
     *   the positions again. It repeats the analysis if the solution becomes less accurate.
     * - **Iterative solvers** gain nothing.
     *
     * Use one object for each equation. It holds the last factorization, so it needs memory until it
     * is destroyed. Do not use the same object in two threads at the same time.
     */
    class PDESolver
    {
    public:
        explicit PDESolver(const SolverOptions &options = {});
        ~PDESolver();
        PDESolver(PDESolver &&) noexcept;
        PDESolver &operator=(PDESolver &&) noexcept;

        /** @brief See the function `solveLinearSystem`. */
        VectorXd solveLinearSystem(const SpMat &M, const VectorXd &RHS);
        /** @brief See the function `solvePDE`. */
        CellVariable solvePDE(const MeshStructure &mesh, const SpMat &M, const VectorXd &RHS);
        /** @brief See the function `solveBlockPDE`. */
        std::vector<CellVariable> solveBlockPDE(const MeshStructure &mesh, const SpMat &M, const VectorXd &RHS);

        /** @brief How often PARDISO has analysed a matrix; 0 for the other solvers. */
        int analysisCount() const;
        /** @brief How often a direct solver has factorized a matrix; 0 for the iterative solvers. */
        int factorizationCount() const;

    private:
        struct State;
        std::unique_ptr<State> state_;
    };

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
