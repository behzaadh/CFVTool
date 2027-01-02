/**
 * @file MklSolvers.cpp
 * @brief PARDISO and FGMRES of Intel oneMKL.
 *
 * FGMRES works by "reverse communication": `dfgmres` returns whenever it needs a product with the
 * matrix or with the preconditioner, and the loop below computes it.
 */

#include "internal/MklSolvers.hpp"
#include "internal/MklLibrary.hpp"
#include "internal/SparseAssembly.hpp"

#include <algorithm>
#include <array>
#include <memory>
#include <stdexcept>
#include <string>
#include <vector>

namespace CFVTool
{
    namespace internal
    {
        namespace
        {

            using Int = Mkl::Int;

            /** @brief oneMKL for code that runs only if it is available. */
            const Mkl &library()
            {
                const Mkl *functions = mkl();
                if (!functions)
                {
                    throw std::runtime_error("solveLinearSystem: Intel oneMKL was not found");
                }
                return *functions;
            }

            void expectSuccess(int status, const char *name)
            {
                if (status != Mkl::success)
                {
                    throw std::runtime_error(std::string("solveLinearSystem: MKL ") + name + " failed with status " +
                                             std::to_string(status));
                }
            }

            /** @brief Sparse matrix in the format of MKL. The arrays belong to the caller. */
            class MklMatrix
            {
            public:
                MklMatrix(const Mkl &m, Int size, Int *rowStart, Int *columns, double *values) : mkl_(m)
                {
                    // ILUT in MKL counts from one, so all matrices here do.
                    expectSuccess(mkl_.createCsr(&handle_, Mkl::indexBaseOne, size, size, rowStart, rowStart + 1, columns, values),
                                  "create_csr");
                }
                ~MklMatrix() { mkl_.destroy(handle_); }
                MklMatrix(const MklMatrix &) = delete;
                MklMatrix &operator=(const MklMatrix &) = delete;

                Mkl::Sparse get() const { return handle_; }

            private:
                const Mkl &mkl_;
                Mkl::Sparse handle_ = nullptr;
            };

            constexpr Int expectedCalls = 100; ///< tells MKL how much preparation pays off

            /** @brief Factorization of PARDISO for a real matrix without symmetry. */
            class PardisoLU
            {
            public:
                PardisoLU()
                {
                    parameters_[0] = 1;   // do not use the default values
                    parameters_[1] = 3;   // parallel ordering; the usual one (2) runs on one thread
                    parameters_[7] = 2;   // at most two steps of iterative refinement
                    parameters_[9] = 13;  // replace pivots below 1e-13
                    parameters_[10] = 1;  // scaling
                    parameters_[12] = 1;  // put large entries on the diagonal
                    parameters_[17] = -1; // do not count the entries of the factors
                    parameters_[18] = -1; // do not count the operations
                    parameters_[34] = 1;  // indices start at zero
                }
                ~PardisoLU() { release(); }
                PardisoLU(const PardisoLU &) = delete;
                PardisoLU &operator=(const PardisoLU &) = delete;

                bool analyze(const SpMat &A)
                {
                    release();
                    rows_ = A;
                    order_.setZero(A.rows());
                    return run(11);
                }

                /** @brief Needs an analysis of a matrix with entries at the same positions. */
                bool factorize(const SpMat &A)
                {
                    rows_ = A;
                    return run(22);
                }

                VectorXd solve(const VectorXd &b)
                {
                    VectorXd rhs = b; // PARDISO does not promise to leave it unchanged
                    VectorXd x = VectorXd::Zero(b.size());
                    run(33, rhs.data(), x.data());
                    return x;
                }

            private:
                bool run(Int phase, double *b = nullptr, double *x = nullptr)
                {
                    const Int one = 1, realWithoutSymmetry = 11, noMessages = 0;
                    const Int n = static_cast<Int>(rows_.rows());
                    Int error = 0;
                    inUse_ = true;
                    library().pardiso(handle_.data(), &one, &one, &realWithoutSymmetry, &phase, &n, rows_.valuePtr(),
                                      rows_.outerIndexPtr(), rows_.innerIndexPtr(), order_.data(), &one, parameters_.data(),
                                      &noMessages, b, x, &error);
                    return error == 0;
                }

                void release()
                {
                    if (inUse_)
                        run(-1);
                    inUse_ = false;
                    handle_.fill(nullptr);
                }

                Eigen::SparseMatrix<double, Eigen::RowMajor, Int> rows_;
                Eigen::VectorXi order_; ///< not used with these parameters
                std::array<void *, 64> handle_{};
                std::array<Int, 64> parameters_{};
                bool inUse_ = false;
            };

        } // namespace

        void setMklThreads(int threads)
        {
            if (const Mkl *m = mkl())
            {
                m->setNumThreads(threads);
            }
        }

        struct PardisoSolver::Data
        {
            PardisoLU lu;
            int analyses = 0;
            int factorizations = 0;

            SpMat matrix; ///< the last one; the kept analysis and factors belong to it
            bool analyzed = false;
            bool factorized = false;
            int threads = 0;
            double largestError = 0.0; ///< a larger backward error asks for a new analysis

            void analyze(const SpMat &A)
            {
                ++analyses;
                factorized = false;
                threads = library().getMaxThreads();
                analyzed = lu.analyze(A);
            }

            void factorize(const SpMat &A)
            {
                ++factorizations;
                factorized = false;
                matrix = A;
                factorized = lu.factorize(A);
            }
        };

        namespace
        {

            /** @brief Residual relative to the terms of the equations; about 1e-16 for a stable solver. */
            double backwardError(const SpMat &A, const VectorXd &x, const VectorXd &b)
            {
                const double size = x.lpNorm<Eigen::Infinity>() + b.lpNorm<Eigen::Infinity>();
                return (A * x - b).lpNorm<Eigen::Infinity>() / (size > 0.0 ? size : 1.0);
            }

        } // namespace

        PardisoSolver::PardisoSolver() : data_(std::make_unique<Data>()) {}

        PardisoSolver::~PardisoSolver() = default;

        int PardisoSolver::analysisCount() const
        {
            return data_->analyses;
        }

        int PardisoSolver::factorizationCount() const
        {
            return data_->factorizations;
        }

        VectorXd PardisoSolver::solve(const SpMat &A, const VectorXd &b)
        {
            Data &d = *data_;
            if (d.analyzed && d.threads == library().getMaxThreads() && sameStructure(A, d.matrix))
            {
                if (!d.factorized || !sameMatrix(A, d.matrix))
                    d.factorize(A);
                if (d.factorized)
                {
                    // The analysis also chose the pivots, from the values of an earlier matrix. They may
                    // not suit this one. The comparison is written so that NaN also counts as a failure.
                    VectorXd x = d.lu.solve(b);
                    if (backwardError(A, x, b) <= d.largestError)
                        return x;
                }
            }
            d.analyze(A);
            if (d.analyzed)
                d.factorize(A);
            if (!d.factorized)
                return VectorXd();
            VectorXd x = d.lu.solve(b);
            // A difficult matrix may not allow the usual accuracy.
            d.largestError = std::max(1e-13, 10.0 * backwardError(A, x, b));
            return x;
        }

        VectorXd solveFgmres(const SpMat &A, const VectorXd &b, const SolverOptions &options, int &iterations)
        {
            iterations = 0;
            VectorXd x = VectorXd::Zero(b.size());
            if (b.norm() == 0.0)
            {
                return x;
            }

            const Mkl &m = library();
            Eigen::SparseMatrix<double, Eigen::RowMajor, Int> rows = A;
            rows.makeCompressed();
            const VectorXd diagonal = A.diagonal();
            const Int n = static_cast<Int>(rows.rows());
            std::vector<Int> rowStart(rows.outerIndexPtr(), rows.outerIndexPtr() + n + 1);
            std::vector<Int> columns(rows.innerIndexPtr(), rows.innerIndexPtr() + rows.nonZeros());
            for (Int &i : rowStart)
                ++i;
            for (Int &i : columns)
                ++i;

            const Int restart = std::min<Int>({std::max(options.restart, 1), std::max(options.maxIterations, 1), n});
            Int request = 0;
            Int ipar[128] = {};
            double dpar[128] = {};
            const std::size_t kept = restart;
            std::vector<double> work((2 * kept + 1) * n + kept * (kept + 9) / 2 + 1);
            VectorXd rhs = b;
            m.dfgmresInit(&n, x.data(), rhs.data(), &request, ipar, dpar, work.data());
            if (request != 0)
            {
                throw std::runtime_error("solveLinearSystem: MKL FGMRES could not start");
            }
            ipar[4] = options.maxIterations;
            ipar[5] = 0;  // no messages on the screen
            ipar[6] = 0;  //
            ipar[7] = 1;  // stop after the largest number of iterations
            ipar[8] = 1;  // stop at the tolerance
            ipar[9] = 0;  // no test by the caller
            ipar[10] = 1; // with preconditioner
            ipar[11] = 1; // test for a zero vector
            ipar[14] = restart;
            dpar[0] = options.tolerance;

            // Preconditioner
            const bool ilut = options.preconditioner == Preconditioner::ILUT;
            std::vector<double> luValues;
            std::vector<Int> luStart, luColumns;
            if (ilut)
            {
                // MKL limits the entries of each row, separately in L and in U.
                const double perRow = static_cast<double>(rows.nonZeros()) / n;
                const Int fill = std::clamp<Int>(static_cast<Int>(0.5 * options.fillFactor * perRow), 1, n - 1);
                const std::size_t size = (2 * static_cast<std::size_t>(fill) + 1) * n - static_cast<std::size_t>(fill) * (fill + 1) + 1;
                luValues.resize(size);
                luColumns.resize(size);
                luStart.resize(n + 1);
                ipar[30] = 1; // replace small pivots
                dpar[30] = std::max(options.dropTolerance, 1e-10);
                Int error = 0;
                m.dcsrilut(&n, rows.valuePtr(), rowStart.data(), columns.data(), luValues.data(), luStart.data(),
                           luColumns.data(), &options.dropTolerance, &fill, ipar, dpar, &error);
                if (error != 0)
                {
                    throw std::runtime_error("solveLinearSystem: the preconditioner failed; use the direct solver");
                }
            }
            else if (diagonal.cwiseAbs().minCoeff() == 0.0)
            {
                throw std::runtime_error("solveLinearSystem: zero on the diagonal; use ILUT or the direct solver");
            }

            m.dfgmresCheck(&n, x.data(), rhs.data(), &request, ipar, dpar, work.data());
            if (request != 0 && request != -1001)
            {
                throw std::runtime_error("solveLinearSystem: MKL FGMRES rejected its options");
            }

            const MklMatrix matrix(m, n, rowStart.data(), columns.data(), rows.valuePtr());
            const Mkl::Description general;
            m.setMvHint(matrix.get(), Mkl::nonTranspose, general, expectedCalls);
            expectSuccess(m.optimize(matrix.get()), "optimize");

            std::unique_ptr<MklMatrix> lu;
            const Mkl::Description lower{Mkl::triangular, Mkl::lower, Mkl::unit};
            const Mkl::Description upper{Mkl::triangular, Mkl::upper, Mkl::nonUnit};
            VectorXd half(n);
            if (ilut)
            {
                lu = std::make_unique<MklMatrix>(m, n, luStart.data(), luColumns.data(), luValues.data());
                m.setSvHint(lu->get(), Mkl::nonTranspose, lower, expectedCalls);
                m.setSvHint(lu->get(), Mkl::nonTranspose, upper, expectedCalls);
                expectSuccess(m.optimize(lu->get()), "optimize");
            }

            for (;;)
            {
                m.dfgmres(&n, x.data(), rhs.data(), &request, ipar, dpar, work.data());
                const double *in = work.data() + ipar[21] - 1;
                double *out = work.data() + ipar[22] - 1;
                if (request == 1)
                {
                    expectSuccess(m.mv(Mkl::nonTranspose, 1.0, matrix.get(), general, in, 0.0, out), "mv");
                }
                else if (request == 3 && ilut)
                {
                    expectSuccess(m.trsv(Mkl::nonTranspose, 1.0, lu->get(), lower, in, half.data()), "trsv");
                    expectSuccess(m.trsv(Mkl::nonTranspose, 1.0, lu->get(), upper, half.data(), out), "trsv");
                }
                else if (request == 3)
                {
                    VectorXd::Map(out, n) = VectorXd::Map(in, n).cwiseQuotient(diagonal);
                }
                else
                {
                    break; // 0: converged, -1: too many iterations, other values: breakdown
                }
            }

            ipar[12] = 0; // write the solution to x
            Int result = 0;
            m.dfgmresGet(&n, x.data(), rhs.data(), &result, ipar, dpar, work.data(), &iterations);
            return x;
        }

    } // namespace internal
} // namespace CFVTool
