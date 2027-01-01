// MATLAB: matlab/Examples/Tutorial/diffusiontutorial_dirichlet.m
//
// Diffusion into a layer of 10 micrometer with the same concentration on both sides.
#include "analytical.hpp"
#include "boundary_helpers.hpp"

int main()
{
    using namespace CFVTool;
    const double L = 10e-6;  // [m]
    const double D = 1e-13;  // [m^2/s]
    const double c0 = 0.01;  // concentration on both sides
    const double dt = 100.0; // [s]
    const int steps = 6;
    auto m = createMesh1D(50, L);
    auto BC = createBC(m.MS);
    setDirichlet(BC.Left, c0);
    setDirichlet(BC.Right, c0);

    const SpMat Mdiff = diffusionTerm(harmonicMean(createCellVariable(m.MS, D)));
    const auto [Mbc, RHSbc] = boundaryCondition(BC);

    auto c = createCellVariable(m.MS, 0.0, &BC);
    for (int n = 0; n < steps; ++n)
    {
        const auto [Mt, RHSt] = transientTerm(c, dt);
        c = solvePDE(m.MS, Mt - Mdiff + Mbc, RHSt + RHSbc);
    }
    exportVtu(m.MS, c, "output/diffusion_dirichlet.vtu");
    std::cout << "t = 600 s: c in the middle = " << c.Value(25, 0) << '\n';
    // The six time steps are large, so the error is a few percent of c0.
    return check("largest error", largestError(c, [&](double x)
                                               { return c0 * (1.0 - slab(x, L, D, steps * dt)); }),
                 0.05 * c0)
               ? 0
               : 1;
}
