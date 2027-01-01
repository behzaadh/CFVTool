/**
 * @file SolverOptions.hpp
 * @brief Choice between the direct and the iterative linear solver.
 *
 * Workflow: @ref solvers_and_pipeline.
 */

#ifndef CFVTOOL_SOLVER_OPTIONS_H
#define CFVTOOL_SOLVER_OPTIONS_H

namespace CFVTool
{

    /**
     * @addtogroup cfvtool_solvers
     * @{
     */

    /** @brief How to solve a linear system. */
    enum class LinearSolver
    {
        Direct,   ///< LU factorization. Robust, but slow and memory-hungry on large 3D meshes.
        Iterative ///< BiCGSTAB. Much faster on large meshes, but may fail on difficult systems.
    };

    /** @brief Approximate inverse that speeds up the iterative solver. */
    enum class Preconditioner
    {
        ILUT,    ///< Incomplete LU. Few iterations; runs on one thread.
        Diagonal ///< Many cheap iterations; runs on several threads with OpenMP.
    };

    /**
     * @brief Choice of the linear solver. The default is the direct solver.
     *
     * @code
     * SolverOptions options;
     * options.solver = LinearSolver::Iterative;
     * auto phi = solvePDE(mesh, M, RHS, options);
     * @endcode
     */
    struct SolverOptions
    {
        LinearSolver solver = LinearSolver::Direct;

        /** @name Iterative solver only
         * @{ */
        Preconditioner preconditioner = Preconditioner::ILUT;
        double tolerance = 1e-10; ///< largest \f$|\mathbf{b}-\mathbf{M}\mathbf{x}|/|\mathbf{b}|\f$ of the scaled system
        int maxIterations = 10000;
        double dropTolerance = 1e-3; ///< ILUT leaves out entries below this fraction of their row
        int fillFactor = 5;          ///< ILUT keeps at most this many times the entries of the matrix
        /** @} */
    };

    /** @} */ // cfvtool_solvers

} // namespace CFVTool

#endif // CFVTOOL_SOLVER_OPTIONS_H
