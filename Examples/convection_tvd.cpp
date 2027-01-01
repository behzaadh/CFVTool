// MATLAB: matlab/Examples/Tutorial/convectionTVDexample.m
//
// A block and a sine wave move once around a periodic domain, so the exact result is the initial
// profile. Compares the TVD scheme with the upwind scheme, which smears the profile.
//
// Usage: convection_tvd [fraction of the full round]
#include <cstdlib>

#include "analytical.hpp"

int main(int argc, char **argv)
{
    using namespace CFVTool;
    const double fraction = argc > 1 ? std::atof(argv[1]) : 1.0;
    const int Nx = 500;
    const double W = 1.0;
    const double u = 0.3;
    const double dt = 0.0005;
    const int steps = static_cast<int>(std::ceil(fraction * W / u / dt));
    auto m = createMesh1D(Nx, W);
    auto BC = createBC(m.MS);
    BC.Left.Periodic = true;
    BC.Right.Periodic = true;

    // The same cells as in MATLAB, where the ghost cell has number 1.
    MatrixXd start = MatrixXd::Zero(Nx, 1);
    start.col(0).segment(18, 101).setOnes();
    for (int i = 178; i < 399; ++i)
    {
        start(i, 0) = std::sin(10.0 * pi * m.MS.Cellcenters.X(i + 1));
    }
    const auto initial = createCellVariable(m.MS, start, &BC);

    const auto uFace = createFaceVariable(m.MS, u);
    const auto [Mbc, RHSbc] = boundaryCondition(BC);
    const SpMat Mupwind = convectionUpwindTerm(uFace) + Mbc;
    auto tvd = initial;
    auto upwind = initial;
    for (int n = 0; n < steps; ++n)
    {
        const auto [Mt, RHSt] = transientTerm(tvd, dt);
        // The TVD correction depends on the solution, so repeat the step a few times.
        for (int k = 0; k < 5; ++k)
        {
            const auto [Mconv, RHSconv] = convectionTvdTerm(uFace, tvd, "SUPERBEE");
            tvd = solvePDE(m.MS, Mt + Mconv + Mbc, RHSt + RHSbc + RHSconv);
        }
        upwind = solvePDE(m.MS, Mt + Mupwind, VectorXd(std::get<1>(transientTerm(upwind, dt)) + RHSbc));
    }

    VtuWriter writer("output/convection_tvd.vtu");
    writer.writeGrid(m.MS);
    writer.writeCellScalar("initial", initial);
    writer.writeCellScalar("tvd", tvd);
    writer.writeCellScalar("upwind", upwind);
    writer.close();

    const MatrixXd phi = interiorValues(tvd);
    std::cout << steps << " steps: TVD between " << phi.minCoeff() << " and " << phi.maxCoeff() << ", upwind between "
              << interiorValues(upwind).minCoeff() << " and " << interiorValues(upwind).maxCoeff() << '\n';
    // A TVD scheme adds no new minima or maxima. The amount changes a little, because the limiter has
    // no second upstream cell at the boundary.
    bool ok = check("change of the total amount", std::abs(domainInt(tvd) - domainInt(initial)), 1e-4);
    ok &= check("values outside the initial range", std::max(-1.0 - phi.minCoeff(), phi.maxCoeff() - 1.0), 0.01);
    if (fraction == 1.0)
    {
        const double tvdError = (phi - start).cwiseAbs().mean();
        const double upwindError = (interiorValues(upwind) - start).cwiseAbs().mean();
        std::cout << "after one round, mean error of upwind: " << upwindError << '\n';
        ok &= check("after one round, mean error of TVD", tvdError, 0.3 * upwindError);
    }
    return ok ? 0 : 1;
}
