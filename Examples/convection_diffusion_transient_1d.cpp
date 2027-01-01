// MATLAB: matlab/Examples/Tutorial/convectiondiffusiontutorial2.m
//
// A concentration front moves with the flow and spreads by diffusion. Compares central, upwind and
// TVD convection. Convection is strong compared with diffusion, so the central scheme oscillates and
// the upwind scheme smears the front.
//
// Differences from MATLAB: the script overwrites the central matrix with the TVD matrix, which turns
// the central result into an upwind one, and it leaves diffusion out of the TVD case.
#include "analytical.hpp"
#include "boundary_helpers.hpp"

int main()
{
    using namespace CFVTool;
    const double L = 1.0;    // [m]
    const double D = 1e-8;   // [m^2/s]
    const double u = 7.6e-6; // [m/s]
    const double dt = 10.0;  // [s]
    const int steps = 10000;
    const double t = steps * dt;
    auto m = createMesh1D(25, L);
    auto BC = createBC(m.MS);
    setDirichlet(BC.Left, 1.0);

    const auto uFace = createFaceVariable(m.MS, u);
    const auto [Mbc, RHSbc] = boundaryCondition(BC);
    const SpMat Mfixed = Mbc - diffusionTerm(harmonicMean(createCellVariable(m.MS, D)));
    const SpMat Mcentral = Mfixed + convectionTerm(uFace);
    const SpMat Mupwind = Mfixed + convectionUpwindTerm(uFace);

    auto central = createCellVariable(m.MS, 0.0, &BC);
    auto upwind = central;
    auto tvd = central;
    for (int n = 0; n < steps; ++n)
    {
        const auto [Mt, RHSt] = transientTerm(central, dt);
        central = solvePDE(m.MS, Mt + Mcentral, RHSt + RHSbc);
        upwind = solvePDE(m.MS, Mt + Mupwind, VectorXd(std::get<1>(transientTerm(upwind, dt)) + RHSbc));
        // The TVD correction depends on the solution, so repeat the step a few times.
        const VectorXd RHStvd = std::get<1>(transientTerm(tvd, dt)) + RHSbc;
        for (int k = 0; k < 5; ++k)
        {
            const auto [Mconv, RHSconv] = convectionTvdTerm(uFace, tvd, "SUPERBEE");
            tvd = solvePDE(m.MS, Mt + Mfixed + Mconv, RHStvd + RHSconv);
        }
    }

    // Ogata and Banks (1961), with exp(u x / D) erfc(z) rewritten to avoid overflow.
    const auto exact = [&](double x)
    {
        const double width = 2.0 * std::sqrt(D * t);
        const double y = (x - u * t) / width;
        const double z = (x + u * t) / width;
        return 0.5 * (std::erfc(y) + std::exp(-y * y) / (z * std::sqrt(pi)) * (1.0 - 0.5 / (z * z)));
    };

    VtuWriter writer("output/convection_diffusion_transient_1d.vtu");
    writer.writeGrid(m.MS);
    writer.writeCellScalar("central", central);
    writer.writeCellScalar("upwind", upwind);
    writer.writeCellScalar("tvd", tvd);
    writer.writeCellScalar("exact", createCellVariable(m.MS, MatrixXd(m.MS.Cellcenters.X.unaryExpr(exact))));
    writer.close();

    std::cout << "central between " << interiorValues(central).minCoeff() << " and " << interiorValues(central).maxCoeff() << '\n';
    const double upwindError = largestError(upwind, exact);
    std::cout << "upwind, largest error: " << upwindError << '\n';
    return check("TVD, largest error", largestError(tvd, exact), 0.5 * upwindError) ? 0 : 1;
}
