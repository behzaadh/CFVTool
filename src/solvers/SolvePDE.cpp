/**
 * @file SolvePDE.cpp
 * @brief Solution of \(\mathbf{M}\boldsymbol{\phi}=\mathbf{b}\) and explicit Euler stepping.
 *
 * @details
 * Small systems use dense QR for robustness; larger systems use `SparseLU`.
 * Solution vector is mapped back to `CellVariable` layout (with ghosts).
 *
 * Chapter: @ref solvers_and_pipeline.
 */

#include "solvers/SolvePDE.hpp"
#include "fields/FieldVariables.hpp"
#include "internal/GridGeometry.hpp"

#include <Eigen/SparseLU>
#include <iostream>

namespace CFVTool {

CellVariable solvePDE(const MeshStructure& mesh, const SpMat& M, const VectorXd& RHS)
{
    VectorXd x;

    if (M.rows() < 500) {
        const MatrixXd dense = MatrixXd(M);
        x                    = dense.colPivHouseholderQr().solve(RHS);
    } else {
        Eigen::SparseLU<SpMat> solver;
        solver.compute(M);
        if (solver.info() != Eigen::Success) {
            std::cerr << "solvePDE: SparseLU factorization failed\n";
            x = VectorXd::Zero(M.rows());
        } else {
            x = solver.solve(RHS);
        }
    }

    const internal::GridGeometry g(mesh);
    return CellVariable(mesh, MatrixXd::Map(x.data(), g.paddedRows(), g.paddedCols()));
}

CellVariable solveExplicitPDE(const CellVariable& phi_old, double dt,
                              const VectorXd& RHS, const BoundaryCondition& BC)
{
    CellVariable result = phi_old;
    result.Value.reshaped() += dt * RHS;
    return createCellVariable(phi_old.Domain, interiorValues(result), &BC);
}

} // namespace CFVTool
