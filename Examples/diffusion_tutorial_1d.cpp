// MATLAB: matlab/Examples/Tutorial/diffusiontutorial.m
//
// Diffusion on [0, L] with phi = 1 on the left and phi = 0 on the right.
//   1. steady:    div(D grad phi) = 0, explained step by step in docs/tutorial_diffusion.md
//   2. transient: dphi/dt = div(D grad phi), starting from phi = 0 as in MATLAB
#include "analytical.hpp"
#include "boundary_helpers.hpp"

int main()
{
    using namespace CFVTool;
    const int Nx = 20;
    const double L = 50.0;
    const double D = 1.0;
    auto m = createMesh1D(Nx, L);
    auto BC = createBC(m.MS);
    setDirichlet(BC.Left, 1.0);
    setDirichlet(BC.Right, 0.0);

    auto Dface = harmonicMean(createCellVariable(m.MS, D));
    const SpMat Mdiff = diffusionTerm(Dface);
    const auto [Mbc, RHSbc] = boundaryCondition(BC);

    const auto steady = solvePDE(m.MS, Mdiff + Mbc, RHSbc);
    exportVtu(m.MS, steady, "output/diffusion_tutorial_1d.vtu");
    bool ok = check("steady, largest error", largestError(steady, [&](double x)
                                                          { return 1.0 - x / L; }),
                    1e-10);

    const double dt = 0.1;
    const int steps = 1000;
    auto c = createCellVariable(m.MS, 0.0, &BC);
    for (int n = 0; n < steps; ++n)
    {
        const auto [Mt, RHSt] = transientTerm(c, dt);
        c = solvePDE(m.MS, Mt - Mdiff + Mbc, RHSt + RHSbc);
    }
    exportVtu(m.MS, c, "output/diffusion_tutorial_1d_transient.vtu");
    // The exact solution is for L = infinity; the front has not reached the right side yet.
    ok &= check("t = 100, largest error", largestError(c, [&](double x)
                                                       { return halfSpace(x, D, steps * dt); }),
                0.005);
    return ok ? 0 : 1;
}
