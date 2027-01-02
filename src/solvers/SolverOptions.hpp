/**
 * @file SolverOptions.hpp
 * @brief Choice between the direct and the iterative linear solver.
 *
 * Workflow: @ref solvers_and_pipeline.
 */

#ifndef CFVTOOL_SOLVER_OPTIONS_H
#define CFVTOOL_SOLVER_OPTIONS_H

#include <string>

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
        Iterative ///< BiCGSTAB or FGMRES. Much faster on large 3D meshes, but may fail on difficult systems.
    };

    /** @brief Library that solves the linear system. */
    enum class SolverLibrary
    {
        Automatic, ///< Direct: MKL if the library is built with it, otherwise Eigen. Iterative: Eigen.
        Eigen,     ///< Direct: `SparseLU`. Iterative: BiCGSTAB.
        MKL        ///< Direct: PARDISO. Iterative: FGMRES. Both use several threads. Needs Intel oneMKL, see `hasMKL`.
    };

    /** @brief Approximate inverse that speeds up the iterative solver. */
    enum class Preconditioner
    {
        ILUT,    ///< Incomplete LU. Few iterations; the factorization runs on one thread.
        Diagonal ///< Many cheap iterations, which run on several threads with OpenMP or MKL.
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
        SolverLibrary library = SolverLibrary::Automatic;

        /** @name Iterative solver only
         * @{ */
        Preconditioner preconditioner = Preconditioner::ILUT;
        /** @brief Largest \f$|\mathbf{b}-\mathbf{M}\mathbf{x}|/|\mathbf{b}|\f$ of the scaled system.
         *
         * The error of the solution can be much larger, above all with FGMRES and coefficients that vary
         * strongly, such as permeability. Use 1e-12 there and compare with the direct solver. */
        double tolerance = 1e-10;
        int maxIterations = 10000;
        double dropTolerance = 1e-3; ///< ILUT leaves out entries below this fraction of their row
        int fillFactor = 5;          ///< ILUT keeps at most this many times the entries of the matrix
        int restart = 200;           ///< FGMRES restarts after this many iterations; it stores two vectors for each
        /** @} */
    };

    /**
     * @brief True if Intel oneMKL was found on this computer.
     *
     * CFVTool is built without oneMKL and searches it when a solver or this function needs it for the
     * first time, in this order:
     * 1. the folder in the environment variable `CFVTOOL_MKL` (the value `off` switches oneMKL off),
     * 2. the folder of `setMKLFolder`,
     * 3. `MKLROOT`, and then `PATH` (Windows) or `LD_LIBRARY_PATH` (Linux),
     * 4. the standard folder of the installer of Intel.
     *
     * Always false on macOS, and if the library is built with `CFVTOOL_ENABLE_MKL=OFF`.
     */
    bool hasMKL();
    /**
     * @brief Folder with the library `mkl_rt` of Intel oneMKL, if it is not in one of the usual places.
     *
     * Call this before the first solver. It has no effect if oneMKL is already in use.
     * @param folder Path in UTF-8.
     */
    void setMKLFolder(const std::string &folder);
    /** @brief True if the library is built with `CFVTOOL_ENABLE_OPENMP`. */
    bool hasOpenMP();

    /**
     * @brief Number of threads for the linear solvers, in Eigen (with OpenMP) and in MKL.
     *
     * Use at most the number of physical cores. Without this call, the environment variables
     * `OMP_NUM_THREADS` and `MKL_NUM_THREADS` decide. Throws `std::invalid_argument` if it is below 1.
     */
    void setSolverThreads(int threads);

    /** @} */ // cfvtool_solvers

} // namespace CFVTool

#endif // CFVTOOL_SOLVER_OPTIONS_H
