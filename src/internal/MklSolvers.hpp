/**
 * @file MklSolvers.hpp
 * @brief Linear solvers of Intel oneMKL. Call them only if `hasMKL()` is true.
 */

#ifndef CFVTOOL_INTERNAL_MKL_SOLVERS_H
#define CFVTOOL_INTERNAL_MKL_SOLVERS_H

#include "cfvtool.h"
#include "solvers/SolverOptions.hpp"

#include <memory>

namespace CFVTool
{
    namespace internal
    {

        /**
         * @brief PARDISO. Keeps its analysis (ordering and symbolic factorization) and its factors.
         *
         * The factors are used again for the same matrix, and the analysis for a matrix with entries at
         * the same positions. Both are repeated if the number of threads changes or if the kept ones
         * give a less accurate solution.
         */
        class PardisoSolver
        {
        public:
            PardisoSolver();
            ~PardisoSolver();

            /**
             * @brief Solve A x = b. The result is empty if the factorization fails; the caller checks the residual.
             * @param A Compressed matrix, scaled to a largest entry of 1.
             */
            VectorXd solve(const SpMat &A, const VectorXd &b);

            /** @brief Number of analyses so far. */
            int analysisCount() const;
            /** @brief Number of factorizations so far. */
            int factorizationCount() const;

        private:
            struct Data;
            std::unique_ptr<Data> data_;
        };

        /**
         * @brief FGMRES with an incomplete LU or a diagonal preconditioner.
         *
         * The products with the matrix and the triangular solves of the preconditioner run on several
         * threads. The caller checks the residual.
         * @param[out] iterations Number of iterations used.
         */
        VectorXd solveFgmres(const SpMat &A, const VectorXd &b, const SolverOptions &options, int &iterations);

        /** @brief Does nothing without oneMKL. */
        void setMklThreads(int threads);

    } // namespace internal
} // namespace CFVTool

#endif // CFVTOOL_INTERNAL_MKL_SOLVERS_H
