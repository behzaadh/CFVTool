// MATLAB: matlab/Examples/Tutorial/diffusiontutorial2D.m
//
// A square plate starts at phi = 1 and loses it through its four sides, where phi = 0.
#include "analytical.hpp"
#include "boundary_helpers.hpp"

int main()
{
    using namespace CFVTool;
    const int N = 20;
    const double L = 50.0;
    const double D = 1.0;
    auto m = createMesh2D(N, N, L, L);
    auto BC = createBC(m.MS);
    for (sBC *side : {&BC.Left, &BC.Right, &BC.Bottom, &BC.Top})
    {
        setDirichlet(*side, 0.0);
    }

    const SpMat Mdiff = diffusionTerm(harmonicMean(createCellVariable(m.MS, D)));
    const auto [Mbc, RHSbc] = boundaryCondition(BC);

    const double dt = 1.0;
    const int steps = 100;
    auto c = createCellVariable(m.MS, 1.0, &BC);
    for (int n = 0; n < steps; ++n)
    {
        const auto [Mt, RHSt] = transientTerm(c, dt);
        c = solvePDE(m.MS, Mt - Mdiff + Mbc, RHSt + RHSbc);
    }
    exportVtu(m.MS, c, "output/diffusion_tutorial_2d.vtu");

    // The exact solution is the product of the solutions in x and y.
    const MatrixXd phi = interiorValues(c);
    double error = 0.0;
    for (int j = 0; j < N; ++j)
    {
        for (int i = 0; i < N; ++i)
        {
            const double exact = slab(m.MS.Cellcenters.X(i), L, D, steps * dt) * slab(m.MS.Cellcenters.Y(j), L, D, steps * dt);
            error = std::max(error, std::abs(phi(i, j) - exact));
        }
    }
    std::cout << "phi between " << phi.minCoeff() << " and " << phi.maxCoeff() << '\n';
    return check("t = 100, largest error", error, 0.01) ? 0 : 1;
}
