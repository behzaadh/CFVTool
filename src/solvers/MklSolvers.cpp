/**
 * @file MklSolvers.cpp
 * @brief PARDISO and FGMRES of Intel oneMKL.
 *
 * FGMRES works by "reverse communication": `dfgmres` returns whenever it needs a product with the
 * matrix or with the preconditioner, and the loop below computes it.
 */

#include "internal/MklSolvers.hpp"

#include <Eigen/PardisoSupport>
#include <mkl.h>

#include <algorithm>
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

            void expectSuccess(sparse_status_t status, const char *name)
            {
                if (status != SPARSE_STATUS_SUCCESS)
                {
                    throw std::runtime_error(std::string("solveLinearSystem: MKL ") + name + " failed with status " +
                                             std::to_string(static_cast<int>(status)));
                }
            }

            /** @brief Sparse matrix in the format of MKL. The arrays belong to the caller. */
            class MklMatrix
            {
            public:
                MklMatrix(MKL_INT size, MKL_INT *rowStart, MKL_INT *columns, double *values)
                {
                    // ILUT in MKL counts from one, so all matrices here do.
                    expectSuccess(mkl_sparse_d_create_csr(&handle_, SPARSE_INDEX_BASE_ONE, size, size, rowStart,
                                                          rowStart + 1, columns, values),
                                  "create_csr");
                }
                ~MklMatrix() { mkl_sparse_destroy(handle_); }
                MklMatrix(const MklMatrix &) = delete;
                MklMatrix &operator=(const MklMatrix &) = delete;

                sparse_matrix_t get() const { return handle_; }

            private:
                sparse_matrix_t handle_ = nullptr;
            };

            constexpr MKL_INT expectedCalls = 100; ///< tells MKL how much preparation pays off

            matrix_descr triangle(sparse_fill_mode_t part, sparse_diag_type_t diagonal)
            {
                matrix_descr description;
                description.type = SPARSE_MATRIX_TYPE_TRIANGULAR;
                description.mode = part;
                description.diag = diagonal;
                return description;
            }

        } // namespace

        void setMklThreads(int threads)
        {
            mkl_set_num_threads(threads);
        }

        struct PardisoSolver::Data
        {
            Eigen::PardisoLU<SpMat> lu;
            int analyses = 0;

            // The kept analysis belongs to this structure and number of threads.
            bool analyzed = false;
            std::vector<int> columnStart, rows;
            int threads = 0;
            double largestError = 0.0; ///< a larger backward error asks for a new analysis

            bool fits(const SpMat &A) const
            {
                return analyzed && threads == mkl_get_max_threads() &&
                       columnStart.size() == static_cast<std::size_t>(A.outerSize() + 1) &&
                       rows.size() == static_cast<std::size_t>(A.nonZeros()) &&
                       std::equal(columnStart.begin(), columnStart.end(), A.outerIndexPtr()) &&
                       std::equal(rows.begin(), rows.end(), A.innerIndexPtr());
            }

            void analyze(const SpMat &A)
            {
                ++analyses;
                analyzed = false;
                lu.analyzePattern(A);
                if (lu.info() != Eigen::Success)
                    return;
                columnStart.assign(A.outerIndexPtr(), A.outerIndexPtr() + A.outerSize() + 1);
                rows.assign(A.innerIndexPtr(), A.innerIndexPtr() + A.nonZeros());
                threads = mkl_get_max_threads();
                analyzed = true;
            }

            /** Empty if the factorization fails. */
            VectorXd factorizeAndSolve(const SpMat &A, const VectorXd &b)
            {
                lu.factorize(A);
                if (lu.info() != Eigen::Success)
                    return VectorXd();
                return lu.solve(b);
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

        PardisoSolver::PardisoSolver() : data_(std::make_unique<Data>())
        {
            data_->lu.pardisoParameterArray()[1] = 3; // parallel ordering; the default runs on one thread
        }

        PardisoSolver::~PardisoSolver() = default;

        int PardisoSolver::analysisCount() const
        {
            return data_->analyses;
        }

        VectorXd PardisoSolver::solve(const SpMat &A, const VectorXd &b)
        {
            Data &d = *data_;
            if (d.fits(A))
            {
                // The analysis also chose the pivots, from the values of an earlier matrix. They may not
                // suit this one. The comparison is written so that NaN also counts as a failure.
                VectorXd x = d.factorizeAndSolve(A, b);
                if (x.size() > 0 && backwardError(A, x, b) <= d.largestError)
                    return x;
            }
            d.analyze(A);
            if (!d.analyzed)
                return VectorXd();
            VectorXd x = d.factorizeAndSolve(A, b);
            if (x.size() == 0)
                d.analyzed = false;
            else // a difficult matrix may not allow the usual accuracy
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

            Eigen::SparseMatrix<double, Eigen::RowMajor, MKL_INT> rows = A;
            rows.makeCompressed();
            const VectorXd diagonal = A.diagonal();
            const MKL_INT n = static_cast<MKL_INT>(rows.rows());
            std::vector<MKL_INT> rowStart(rows.outerIndexPtr(), rows.outerIndexPtr() + n + 1);
            std::vector<MKL_INT> columns(rows.innerIndexPtr(), rows.innerIndexPtr() + rows.nonZeros());
            for (MKL_INT &i : rowStart)
                ++i;
            for (MKL_INT &i : columns)
                ++i;

            const MKL_INT restart = std::min<MKL_INT>({std::max(options.restart, 1), std::max(options.maxIterations, 1), n});
            MKL_INT request = 0;
            MKL_INT ipar[128] = {};
            double dpar[128] = {};
            const std::size_t m = restart;
            std::vector<double> work((2 * m + 1) * n + m * (m + 9) / 2 + 1);
            VectorXd rhs = b;
            dfgmres_init(&n, x.data(), rhs.data(), &request, ipar, dpar, work.data());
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
            std::vector<MKL_INT> luStart, luColumns;
            if (ilut)
            {
                // MKL limits the entries of each row, separately in L and in U.
                const double perRow = static_cast<double>(rows.nonZeros()) / n;
                const MKL_INT fill = std::clamp<MKL_INT>(static_cast<MKL_INT>(0.5 * options.fillFactor * perRow), 1, n - 1);
                const std::size_t size = (2 * static_cast<std::size_t>(fill) + 1) * n - static_cast<std::size_t>(fill) * (fill + 1) + 1;
                luValues.resize(size);
                luColumns.resize(size);
                luStart.resize(n + 1);
                ipar[30] = 1; // replace small pivots
                dpar[30] = std::max(options.dropTolerance, 1e-10);
                MKL_INT error = 0;
                dcsrilut(&n, rows.valuePtr(), rowStart.data(), columns.data(), luValues.data(), luStart.data(),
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

            dfgmres_check(&n, x.data(), rhs.data(), &request, ipar, dpar, work.data());
            if (request != 0 && request != -1001)
            {
                throw std::runtime_error("solveLinearSystem: MKL FGMRES rejected its options");
            }

            const MklMatrix matrix(n, rowStart.data(), columns.data(), rows.valuePtr());
            matrix_descr general;
            general.type = SPARSE_MATRIX_TYPE_GENERAL;
            mkl_sparse_set_mv_hint(matrix.get(), SPARSE_OPERATION_NON_TRANSPOSE, general, expectedCalls);
            expectSuccess(mkl_sparse_optimize(matrix.get()), "optimize");

            std::unique_ptr<MklMatrix> lu;
            const matrix_descr lower = triangle(SPARSE_FILL_MODE_LOWER, SPARSE_DIAG_UNIT);
            const matrix_descr upper = triangle(SPARSE_FILL_MODE_UPPER, SPARSE_DIAG_NON_UNIT);
            VectorXd half(n);
            if (ilut)
            {
                lu = std::make_unique<MklMatrix>(n, luStart.data(), luColumns.data(), luValues.data());
                mkl_sparse_set_sv_hint(lu->get(), SPARSE_OPERATION_NON_TRANSPOSE, lower, expectedCalls);
                mkl_sparse_set_sv_hint(lu->get(), SPARSE_OPERATION_NON_TRANSPOSE, upper, expectedCalls);
                expectSuccess(mkl_sparse_optimize(lu->get()), "optimize");
            }

            for (;;)
            {
                dfgmres(&n, x.data(), rhs.data(), &request, ipar, dpar, work.data());
                const double *in = work.data() + ipar[21] - 1;
                double *out = work.data() + ipar[22] - 1;
                if (request == 1)
                {
                    expectSuccess(mkl_sparse_d_mv(SPARSE_OPERATION_NON_TRANSPOSE, 1.0, matrix.get(), general, in, 0.0, out), "mv");
                }
                else if (request == 3 && ilut)
                {
                    expectSuccess(mkl_sparse_d_trsv(SPARSE_OPERATION_NON_TRANSPOSE, 1.0, lu->get(), lower, in, half.data()), "trsv");
                    expectSuccess(mkl_sparse_d_trsv(SPARSE_OPERATION_NON_TRANSPOSE, 1.0, lu->get(), upper, half.data(), out), "trsv");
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
            MKL_INT result = 0;
            dfgmres_get(&n, x.data(), rhs.data(), &result, ipar, dpar, work.data(), &iterations);
            return x;
        }

    } // namespace internal
} // namespace CFVTool
