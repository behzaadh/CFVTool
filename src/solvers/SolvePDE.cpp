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

#include <Eigen/SparseLU>
#include <iostream>

namespace CFVTool {

using Eigen::Index;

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

    const auto Nx = mesh.Dims[0];
    const auto Ny = mesh.Dims[1];
    const auto Nz = mesh.Dims[2];

    MatrixXd phival;
    if (Nz > 1) {
        const int n = static_cast<int>((Nx + 2) * (Ny + 2) * (Nz + 2));
        phival      = MatrixXd::Map(x.data(), n, 1);
    } else if (Ny > 1) {
        phival = MatrixXd::Map(x.data(), Nx + 2, Ny + 2);
    } else {
        phival = MatrixXd::Map(x.data(), Nx + 2, 1);
    }

    return CellVariable(mesh, phival);
}

CellVariable solveExplicitPDE(const CellVariable& phi_old, double dt,
                              const VectorXd& RHS, const BoundaryCondition& BC)
{
    const auto Nx = phi_old.Domain.Dims[0];
    VectorXd   x  = VectorXd::Map(const_cast<double*>(phi_old.Value.data()),
                                 phi_old.Value.size(), 1);
    x += dt * RHS;

    MatrixXd phival = MatrixXd::Map(x.data(), Nx + 2, phi_old.Value.cols());
    CellVariable result(phi_old.Domain, phival);
    return createCellVariable(phi_old.Domain, interiorValues(result), &BC);
}

} // namespace CFVTool
