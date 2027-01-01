/**
 * @file SolvePDE.cpp
 * @brief Solution of \f$\mathbf{M}\boldsymbol{\phi}=\mathbf{b}\f$ and explicit Euler stepping.
 *
 * @details
 * Systems are solved with `SparseLU` or PARDISO, or iteratively with `BiCGSTAB`. Small singular
 * ones fall back to dense QR.
 * Solution vector is mapped back to `CellVariable` layout (with ghosts).
 *
 * Chapter: @ref solvers_and_pipeline.
 */

#include "solvers/SolvePDE.hpp"
#include "fields/FieldVariables.hpp"
#include "internal/GridGeometry.hpp"

#include <Eigen/IterativeLinearSolvers>
#include <Eigen/SparseLU>
#ifdef CFVTOOL_ENABLE_MKL
#include <Eigen/PardisoSupport>
#endif
#include <algorithm>
#include <cmath>
#include <stdexcept>
#include <sstream>

namespace CFVTool
{
    namespace
    {

        /**
         * @brief Reciprocal of the largest absolute value in every row (or column).
         *
         * Rejects NaN entries and empty rows here, because `SparseLU` may never return for them.
         */
        VectorXd equilibration(const SpMat &M, bool byRow)
        {
            VectorXd largest = VectorXd::Zero(byRow ? M.rows() : M.cols());
            for (Eigen::Index outer = 0; outer < M.outerSize(); ++outer)
            {
                for (SpMat::InnerIterator it(M, outer); it; ++it)
                {
                    if (!std::isfinite(it.value()))
                    {
                        throw std::runtime_error("solveLinearSystem: the matrix contains NaN or Inf");
                    }
                    double &entry = largest(byRow ? it.row() : it.col());
                    entry = std::max(entry, std::fabs(it.value()));
                }
            }
            if (largest.size() > 0 && largest.minCoeff() == 0.0)
            {
                throw std::runtime_error("solveLinearSystem: the matrix is singular (empty row or column)");
            }
            return largest.cwiseInverse();
        }

        /** @brief Size of the residual relative to the right-hand side. NaN if the solution has NaN. */
        double relativeResidual(const SpMat &A, const VectorXd &x, const VectorXd &b)
        {
            const double size = b.norm();
            return (A * x - b).norm() / (size > 0.0 ? size : 1.0);
        }

        VectorXd solveDirect(const SpMat &A, const VectorXd &b)
        {
#ifdef CFVTOOL_ENABLE_MKL
            if (A.rows() >= 500)
            {
                Eigen::PardisoLU<SpMat> solver(A);
                VectorXd x;
                if (solver.info() == Eigen::Success)
                {
                    x = solver.solve(b);
                }
                // PARDISO replaces zero pivots, so a singular matrix shows only in the residual.
                if (x.size() == 0 || !(relativeResidual(A, x, b) <= 1e-6))
                {
                    throw std::runtime_error("solveLinearSystem: the matrix is singular");
                }
                return x;
            }
#endif
            Eigen::SparseLU<SpMat> solver;
            solver.compute(A);
            const bool factorized = solver.info() == Eigen::Success;

            VectorXd x;
            if (factorized)
            {
                x = solver.solve(b);
            }
            if (A.rows() < 500)
            {
                // Rounding can hide a singular matrix from LU. The solution then does not satisfy the
                // system. The comparison is written so that NaN also counts as a failure.
                const bool solved = factorized && (A * x - b).norm() <= 1e-6 * b.norm();
                if (!solved)
                {
                    // Unlike ColPivHouseholderQR::solve, this leaves out pivots below the threshold.
                    Eigen::CompleteOrthogonalDecomposition<MatrixXd> qr;
                    qr.setThreshold(1e-13);
                    qr.compute(MatrixXd(A));
                    x = qr.solve(b);
                }
            }
            else if (!factorized)
            {
                throw std::runtime_error("solveLinearSystem: the matrix is singular");
            }
            return x;
        }

        /** @brief Eigen runs the products of BiCGSTAB in parallel only for row-major matrices. */
        using RowMajorMatrix = Eigen::SparseMatrix<double, Eigen::RowMajor>;

        template <typename Solver>
        VectorXd runIterations(Solver &solver, const SpMat &A, const VectorXd &b, const SolverOptions &options)
        {
            const RowMajorMatrix rows = A;
            solver.setTolerance(options.tolerance);
            solver.setMaxIterations(options.maxIterations);
            solver.compute(rows);
            if (solver.info() != Eigen::Success)
            {
                throw std::runtime_error("solveLinearSystem: the preconditioner failed; use the direct solver");
            }
            const VectorXd x = solver.solve(b);

            // BiCGSTAB updates its residual step by step, and rounding can make it too optimistic.
            const double residual = relativeResidual(A, x, b);
            if (!(residual <= 10.0 * options.tolerance))
            {
                std::ostringstream message;
                message << "solveLinearSystem: no convergence after " << solver.iterations()
                        << " iterations (relative residual " << residual << "); use the direct solver";
                throw std::runtime_error(message.str());
            }
            return x;
        }

        VectorXd solveIterative(const SpMat &A, const VectorXd &b, const SolverOptions &options)
        {
            if (options.preconditioner == Preconditioner::Diagonal)
            {
                Eigen::BiCGSTAB<RowMajorMatrix> solver;
                return runIterations(solver, A, b, options);
            }
            Eigen::BiCGSTAB<RowMajorMatrix, Eigen::IncompleteLUT<double>> solver;
            solver.preconditioner().setDroptol(options.dropTolerance);
            solver.preconditioner().setFillfactor(options.fillFactor);
            return runIterations(solver, A, b, options);
        }

    } // namespace

    VectorXd solveLinearSystem(const SpMat &M, const VectorXd &RHS, const SolverOptions &options)
    {
        if (M.rows() != M.cols() || M.rows() != RHS.size())
        {
            throw std::invalid_argument("solveLinearSystem: matrix and right-hand side sizes do not match");
        }

        // Without scaling, the rank test in QR treats equations with tiny coefficients as zero.
        const VectorXd rowScale = equilibration(M, true);
        SpMat A = rowScale.asDiagonal() * M;
        const VectorXd colScale = equilibration(A, false);
        A = A * colScale.asDiagonal();
        A.makeCompressed();
        const VectorXd b = rowScale.cwiseProduct(RHS);

        const VectorXd y = options.solver == LinearSolver::Direct ? solveDirect(A, b) : solveIterative(A, b, options);
        if (!y.allFinite())
        {
            throw std::runtime_error("solveLinearSystem: the solution is not finite");
        }
        return colScale.cwiseProduct(y);
    }

    CellVariable solvePDE(const MeshStructure &mesh, const SpMat &M, const VectorXd &RHS,
                          const SolverOptions &options)
    {
        const internal::GridGeometry g(mesh);
        if (M.rows() != g.paddedSize())
        {
            throw std::invalid_argument("solvePDE: the system size does not match the mesh");
        }
        const VectorXd x = solveLinearSystem(M, RHS, options);
        return CellVariable(mesh, MatrixXd::Map(x.data(), g.paddedRows(), g.paddedCols()));
    }

    CellVariable solveExplicitPDE(const CellVariable &phi_old, double dt,
                                  const VectorXd &RHS, const BoundaryCondition &BC)
    {
        CellVariable result = phi_old;
        result.Value.reshaped() += dt * RHS;
        return createCellVariable(phi_old.Domain, interiorValues(result), &BC);
    }

    CellVariable solveExplicitPDE(const CellVariable &phi_old, double dt, const VectorXd &RHS,
                                  const BoundaryCondition &BC, const CellVariable &alfa)
    {
        if (alfa.Value.size() != RHS.size())
        {
            throw std::invalid_argument("solveExplicitPDE: coefficient and right-hand side sizes do not match");
        }
        return solveExplicitPDE(phi_old, dt, RHS.cwiseQuotient(alfa.Value.reshaped()), BC);
    }

} // namespace CFVTool
