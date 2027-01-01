// MATLAB: matlab/Examples/Tutorial/poisson_example.m
// Solves the 1D Poisson equation  div(D grad c) = -rho  with a charge source.
#include "analytical.hpp"

int main()
{
    using namespace CFVTool;
    const double L = 20.0;
    const int Nx = 10000;
    auto m = createMesh1D(Nx, L);

    auto BC = createBC(m.MS); // all-Neumann by default
    BC.Left.A(0, 0) = 0;
    BC.Left.B(0, 0) = 1;
    BC.Left.C(0, 0) = 0;

    // Charge distribution rho(x) on shifted domain [-10, 10].
    MatrixXd rho(Nx, 1);
    for (int i = 0; i < Nx; ++i)
    {
        const double x = m.MS.Cellcenters.X(i) - 10.0;
        double v = 0.0;
        if (x >= -1.0 && x <= 0.0)
            v = -1.0;
        else if (x > 0.0 && x <= 1.0)
            v = 1.0;
        rho(i, 0) = v;
    }
    auto s1 = constantSourceTerm(createCellVariable(m.MS, rho));
    auto Df = createFaceVariable(m.MS, 1.0);
    auto bc = boundaryCondition(BC);
    SpMat M = diffusionTerm(Df) + std::get<0>(bc);
    VectorXd RHS = -s1 + std::get<1>(bc);
    auto c = solvePDE(m.MS, M, RHS);

    exportVtu(m.MS, c, "output/poisson_example.vtu");
    // The charges -1 and 1 raise the potential from 0 on the left to 1 on the right.
    std::cout << "c in the middle: " << c.Value(Nx / 2, 0) << '\n';
    return check("error of c on the right", std::abs(c.Value(Nx, 0) - 1.0), 1e-6) ? 0 : 1;
}
