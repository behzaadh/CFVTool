// MATLAB: matlab/Examples/Advanced/coupled_domains.m
//
// Steady heat conduction through two layers of different conductivity, solved on one mesh and on
// two meshes that are coupled at the interface. The MATLAB author notes that the coupled version
// does not work: its blocks add the boundary matrices of both domains, which does not state that
// the temperatures are equal. Here the ghost cells at the interface carry the two conditions
//
//     T1 = T2     and     k1 dT1/dx = k2 dT2/dx
//
// and both solutions equal the exact one.
#include <cmath>
#include <iostream>
#include "boundary_helpers.hpp"
#include "cfvtool.h"

using namespace CFVTool;

namespace
{

    const int n = 10;                           // cells per layer
    const double L = 0.2;                       // [m] thickness of each layer
    const double k1 = 0.1, k2 = 0.5;            // [W/(m K)]
    const double Tleft = 300.0, Tright = 350.0; // [K]

    double exact(double x)
    {
        const double flux = (Tright - Tleft) / (L / k1 + L / k2);
        return x < L ? Tleft + flux * x / k1 : Tright - flux * (2.0 * L - x) / k2;
    }

    SpMat rowEntries(int row, std::initializer_list<std::pair<int, double>> entries)
    {
        SpMat M(n + 2, n + 2);
        for (const auto &[column, value] : entries)
        {
            M.insert(row, column) = value;
        }
        return M;
    }

} // namespace

int main()
{
    // One domain with a conductivity that changes in the middle.
    const MeshStructure whole = createMesh1D(2 * n, 2.0 * L).MS;
    MatrixXd k(2 * n, 1);
    k << VectorXd::Constant(n, k1), VectorXd::Constant(n, k2);
    BoundaryCondition BC = createBC(whole);
    setDirichlet(BC.Left, Tleft);
    setDirichlet(BC.Right, Tright);
    const auto bc = boundaryCondition(BC);
    const SpMat M = std::get<0>(bc) - diffusionTerm(harmonicMean(createCellVariable(whole, k)));
    const CellVariable T = solvePDE(whole, M, std::get<1>(bc));

    // Two domains. The side at the interface has no boundary condition of its own.
    const MeshStructure layer = createMesh1D(n, L).MS;
    BoundaryCondition BC1 = createBC(layer), BC2 = createBC(layer);
    setDirichlet(BC1.Left, Tleft);
    BC1.Right.A.setZero();
    setDirichlet(BC2.Right, Tright);
    BC2.Left.A.setZero();
    const auto bc1 = boundaryCondition(BC1), bc2 = boundaryCondition(BC2);
    const SpMat M1 = std::get<0>(bc1) - diffusionTerm(createFaceVariable(layer, k1));
    const SpMat M2 = std::get<0>(bc2) - diffusionTerm(createFaceVariable(layer, k2));

    // The ghost cell of layer 1 is n + 1, that of layer 2 is 0. Both layers have the same cell size.
    const SpMat equal1 = rowEntries(n + 1, {{n, 0.5}, {n + 1, 0.5}}), equal2 = rowEntries(n + 1, {{0, -0.5}, {1, -0.5}});
    const SpMat flux1 = rowEntries(0, {{n, -k1}, {n + 1, k1}}), flux2 = rowEntries(0, {{0, k2}, {1, -k2}});
    const std::vector<CellVariable> parts =
        solveBlockPDE(layer, blockMatrix({{M1 + equal1, equal2}, {flux1, M2 + flux2}}),
                      blockVector({std::get<1>(bc1), std::get<1>(bc2)}));

    double errorWhole = 0.0, errorCoupled = 0.0;
    for (int i = 0; i < 2 * n; ++i)
    {
        const double T_exact = exact(whole.Cellcenters.X(i));
        errorWhole = std::max(errorWhole, std::fabs(T.Value(i + 1, 0) - T_exact));
        errorCoupled = std::max(errorCoupled, std::fabs(parts[i / n].Value(i % n + 1, 0) - T_exact));
    }
    exportVtu(whole, T, "output/coupled_domains.vtu");

    std::cout << "largest error on one domain " << errorWhole << " K, on two coupled domains " << errorCoupled << " K\n";
    if (!(errorWhole < 1e-9 && errorCoupled < 1e-9))
    {
        std::cerr << "coupled_domains: the solution is not exact\n";
        return 1;
    }
    return 0;
}
