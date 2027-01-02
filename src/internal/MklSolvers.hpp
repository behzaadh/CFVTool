/**
 * @file MklSolvers.hpp
 * @brief Linear solvers of Intel oneMKL. Used only if `CFVTOOL_ENABLE_MKL` is on.
 */

#ifndef CFVTOOL_INTERNAL_MKL_SOLVERS_H
#define CFVTOOL_INTERNAL_MKL_SOLVERS_H

#include "cfvtool.h"
#include "solvers/SolverOptions.hpp"

namespace CFVTool
{
    namespace internal
    {

        /** @brief PARDISO. The result is empty if the factorization fails; the caller checks the residual. */
        VectorXd solvePardiso(const SpMat &A, const VectorXd &b);

        /**
         * @brief FGMRES with an incomplete LU or a diagonal preconditioner.
         *
         * The products with the matrix and the triangular solves of the preconditioner run on several
         * threads. The caller checks the residual.
         * @param[out] iterations Number of iterations used.
         */
        VectorXd solveFgmres(const SpMat &A, const VectorXd &b, const SolverOptions &options, int &iterations);

        void setMklThreads(int threads);

    } // namespace internal
} // namespace CFVTool

#endif // CFVTOOL_INTERNAL_MKL_SOLVERS_H
