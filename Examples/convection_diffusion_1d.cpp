// MATLAB: matlab/Examples/Tutorial/convectiondiffusiontutorial.m
//
// Steady convection and diffusion, div(u c) = div(D grad c), with c = 0 on the left and c = 1 on the
// right. Compares central and upwind convection with the exact solution.
//
// MATLAB writes the same equation with u = -10 and D = -1. Its upwind scheme then takes the value
// from the downwind side, so the upwind results differ; the central results are the same.
#include "analytical.hpp"
#include "boundary_helpers.hpp"

int main()
{
    using namespace CFVTool;
    const double L = 1.0;
    const double D = 1.0;
    const double u = 10.0;
    auto m = createMesh1D(25, L);
    auto BC = createBC(m.MS);
    setDirichlet(BC.Left, 0.0);
    setDirichlet(BC.Right, 1.0);

    const auto uFace = createFaceVariable(m.MS, u);
    const SpMat Mdiff = diffusionTerm(harmonicMean(createCellVariable(m.MS, D)));
    const auto [Mbc, RHSbc] = boundaryCondition(BC);

    const auto central = solvePDE(m.MS, convectionTerm(uFace) - Mdiff + Mbc, RHSbc);
    const auto upwind = solvePDE(m.MS, convectionUpwindTerm(uFace) - Mdiff + Mbc, RHSbc);

    VtuWriter writer("output/convection_diffusion_1d.vtu");
    writer.writeGrid(m.MS);
    writer.writeCellScalar("central", central);
    writer.writeCellScalar("upwind", upwind);
    writer.close();

    const auto exact = [&](double x)
    { return (1.0 - std::exp(u * x / D)) / (1.0 - std::exp(u * L / D)); };
    const bool ok = check("central, largest error", largestError(central, exact), 0.03);
    return check("upwind, largest error", largestError(upwind, exact), 0.1) && ok ? 0 : 1;
}
