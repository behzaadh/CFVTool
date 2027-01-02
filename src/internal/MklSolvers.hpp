/**
 * @file MklSolvers.hpp
 * @brief Linear solvers of Intel oneMKL. Used only if `CFVTOOL_ENABLE_MKL` is on.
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
         * @brief PARDISO. Keeps its analysis (ordering and symbolic factorization) for the next matrix.
         *
         * The analysis is repeated if the positions of the entries or the number of threads change, or
         * if the kept one gives a less accurate solution.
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

        void setMklThreads(int threads);

    } // namespace internal
} // namespace CFVTool

#endif // CFVTOOL_INTERNAL_MKL_SOLVERS_H
