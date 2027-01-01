// MATLAB: matlab/Examples/Tutorial/diffusiontutorialradial2D.m
//
// Diffusion in a half ring, 1 < r < 11 and 0 < theta < pi. phi = 2 on the inner arc, 3 on the first
// half of the outer arc and 0 on the other half and on both straight sides.
#include "analytical.hpp"
#include "boundary_helpers.hpp"

int main()
{
    using namespace CFVTool;
    const int Nr = 10;
    const int Ntheta = 20;
    VectorXd r = VectorXd::LinSpaced(Nr + 1, 1.0, 11.0);
    VectorXd theta = VectorXd::LinSpaced(Ntheta + 1, 0.0, pi);
    auto m = createMeshRadial2D(r, theta);
    auto BC = createBC(m.MS);
    setDirichlet(BC.Left, 2.0);
    setDirichlet(BC.Right, 0.0);
    setDirichlet(BC.Right, 3.0, 0, Ntheta / 2);
    setDirichlet(BC.Top, 0.0);
    setDirichlet(BC.Bottom, 0.0);

    const SpMat Mdiff = diffusionTerm(harmonicMean(createCellVariable(m.MS, 1.0)));
    const auto [Mbc, RHSbc] = boundaryCondition(BC);

    const double dt = 0.1;
    auto c = createCellVariable(m.MS, 0.1, &BC);
    for (int n = 0; n < 200; ++n)
    {
        const auto [Mt, RHSt] = transientTerm(c, dt);
        c = solvePDE(m.MS, Mt - Mdiff + Mbc, RHSt + RHSbc);
    }
    exportVtu(m.MS, c, "output/diffusion_radial_2d.vtu");

    const MatrixXd phi = interiorValues(c);
    std::cout << "t = 20: phi between " << phi.minCoeff() << " and " << phi.maxCoeff() << '\n';
    // Diffusion cannot make values outside the range of the boundary values.
    return phi.minCoeff() > 0.0 && phi.maxCoeff() < 3.0 ? 0 : 1;
}
