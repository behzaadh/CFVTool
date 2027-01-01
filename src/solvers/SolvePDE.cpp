/**
 * @file SolvePDE.cpp
 * @brief Solution of \f$\mathbf{M}\boldsymbol{\phi}=\mathbf{b}\f$ and explicit Euler stepping.
 *
 * @details
 * Systems are solved with `SparseLU`. Small singular ones fall back to dense QR.
 * Solution vector is mapped back to `CellVariable` layout (with ghosts).
 *
 * Chapter: @ref solvers_and_pipeline.
 */

#include "solvers/SolvePDE.hpp"
#include "fields/FieldVariables.hpp"
#include "internal/GridGeometry.hpp"

#include <Eigen/SparseLU>
#include <algorithm>
#include <cmath>
#include <stdexcept>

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

    } // namespace

    VectorXd solveLinearSystem(const SpMat &M, const VectorXd &RHS)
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
        const VectorXd b = rowScale.cwiseProduct(RHS);

        A.makeCompressed();
        Eigen::SparseLU<SpMat> solver;
        solver.compute(A);
        const bool factorized = solver.info() == Eigen::Success;

        VectorXd y;
        if (factorized)
        {
            y = solver.solve(b);
        }
        if (A.rows() < 500)
        {
            // Rounding can hide a singular matrix from LU. The solution then does not satisfy the
            // system. The comparison is written so that NaN also counts as a failure.
            const bool solved = factorized && (A * y - b).norm() <= 1e-6 * b.norm();
            if (!solved)
            {
                // Unlike ColPivHouseholderQR::solve, this leaves out pivots below the threshold.
                Eigen::CompleteOrthogonalDecomposition<MatrixXd> qr;
                qr.setThreshold(1e-13);
                qr.compute(MatrixXd(A));
                y = qr.solve(b);
            }
        }
        else if (!factorized)
        {
            throw std::runtime_error("solveLinearSystem: the matrix is singular");
        }
        if (!y.allFinite())
        {
            throw std::runtime_error("solveLinearSystem: the solution is not finite");
        }
        return colScale.cwiseProduct(y);
    }

    CellVariable solvePDE(const MeshStructure &mesh, const SpMat &M, const VectorXd &RHS)
    {
        const internal::GridGeometry g(mesh);
        if (M.rows() != g.paddedSize())
        {
            throw std::invalid_argument("solvePDE: the system size does not match the mesh");
        }
        const VectorXd x = solveLinearSystem(M, RHS);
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
