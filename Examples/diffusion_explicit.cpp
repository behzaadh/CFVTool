// MATLAB: matlab/Examples/Tutorial/diffusiontutorialExplicit_new.m
//
// Diffusion with the explicit (forward Euler) method: no linear system is solved. The time step must
// stay below dx^2 / (2 D), here 0.00125.
#include "analytical.hpp"
#include "boundary_helpers.hpp"

int main()
{
    using namespace CFVTool;
    const double L = 5.0;
    const double D = 1.0;
    const double dt = 0.001;
    const int steps = 500;
    auto m = createMesh1D(100, L);
    auto BC = createBC(m.MS);
    setDirichlet(BC.Left, 1.0);
    setDirichlet(BC.Right, 0.0);

    const auto Dface = createFaceVariable(m.MS, D);
    auto c = createCellVariable(m.MS, 0.0, &BC);
    for (int n = 0; n < steps; ++n)
    {
        c = solveExplicitPDE(c, dt, divergenceTerm(Dface * gradientTerm(c)), BC);
    }
    exportVtu(m.MS, c, "output/diffusion_explicit.vtu");
    return check("t = 0.5, largest error", largestError(c, [&](double x)
                                                        { return halfSpace(x, D, steps * dt); }),
                 0.001)
               ? 0
               : 1;
}
