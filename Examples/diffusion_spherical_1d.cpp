// MATLAB: matlab/Examples/Tutorial/diffusiontutorial_spherical.m
//
// Diffusion into a sphere that starts at c = 0, with c = 1 on its surface.
#include "analytical.hpp"
#include "boundary_helpers.hpp"

int main()
{
    using namespace CFVTool;
    const double R = 50.0;
    const double D = 1.0;
    const double dt = 0.1;
    const int steps = 1000;
    auto m = createMeshSpherical1D(20, R);
    auto BC = createBC(m.MS); // zero gradient in the center
    setDirichlet(BC.Right, 1.0);

    const SpMat Mdiff = diffusionTerm(harmonicMean(createCellVariable(m.MS, D)));
    const auto [Mbc, RHSbc] = boundaryCondition(BC);

    auto c = createCellVariable(m.MS, 0.0, &BC);
    for (int n = 0; n < steps; ++n)
    {
        const auto [Mt, RHSt] = transientTerm(c, dt);
        c = solvePDE(m.MS, Mt - Mdiff + Mbc, RHSt + RHSbc);
    }
    exportVtu(m.MS, c, "output/diffusion_spherical_1d.vtu");

    // Crank, The Mathematics of Diffusion, 2nd ed., eq. 6.18
    const auto exact = [&](double r)
    {
        double sum = 1.0;
        for (int n = 1; n < 200; ++n)
        {
            sum += 2.0 * R / (pi * r) * (n % 2 ? -1.0 : 1.0) / n * std::sin(n * pi * r / R) * std::exp(-D * n * n * pi * pi * steps * dt / (R * R));
        }
        return sum;
    };
    return check("t = 100, largest error", largestError(c, exact), 0.01) ? 0 : 1;
}
