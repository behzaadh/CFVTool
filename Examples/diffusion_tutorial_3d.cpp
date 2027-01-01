// MATLAB: matlab/Examples/Tutorial/diffusiontutorial3D.m
//
// A cube starts at phi = 1 and loses it through four sides, where phi = 0. The back and the front
// are closed, so the result does not change in z. Uses the iterative solver, which is much faster
// than the direct one on a 3D mesh.
#include "analytical.hpp"
#include "boundary_helpers.hpp"

int main()
{
    using namespace CFVTool;
    const int N = 20;
    const double L = 50.0;
    const double D = 1.0;
    auto m = createMesh3D(N, N, N, L, L, L);
    auto BC = createBC(m.MS);
    for (sBC *side : {&BC.Left, &BC.Right, &BC.Bottom, &BC.Top})
    {
        setDirichlet(*side, 0.0);
    }

    const SpMat Mdiff = diffusionTerm(harmonicMean(createCellVariable(m.MS, D)));
    const auto [Mbc, RHSbc] = boundaryCondition(BC);
    SolverOptions options;
    options.solver = LinearSolver::Iterative;

    const double dt = 1.0;
    const int steps = 50;
    auto c = createCellVariable(m.MS, 1.0, &BC);
    for (int n = 0; n < steps; ++n)
    {
        const auto [Mt, RHSt] = transientTerm(c, dt);
        c = solvePDE(m.MS, Mt - Mdiff + Mbc, RHSt + RHSbc, options);
    }
    exportVtu(m.MS, c, "output/diffusion_tutorial_3d.vtu");

    const MatrixXd phi = interiorValues(c).reshaped(N * N, N);
    double error = 0.0;
    for (int j = 0; j < N; ++j)
    {
        for (int i = 0; i < N; ++i)
        {
            const double exact = slab(m.MS.Cellcenters.X(i), L, D, steps * dt) * slab(m.MS.Cellcenters.Y(j), L, D, steps * dt);
            error = std::max(error, (phi.row(i + N * j).array() - exact).abs().maxCoeff());
        }
    }
    std::cout << "phi between " << phi.minCoeff() << " and " << phi.maxCoeff() << '\n';
    return check("t = 50, largest error", error, 0.02) ? 0 : 1;
}
