// MATLAB: matlab/Examples/Tutorial/diffconv3D.m
//
// Convection in z and diffusion in a box. c = 3 where the flow enters, c = 0 where it leaves and on
// the right side; the box is periodic in y. MATLAB uses only the matrix of the TVD scheme, without
// the correction, which is the upwind scheme used here.
#include "analytical.hpp"
#include "boundary_helpers.hpp"

int main()
{
    using namespace CFVTool;
    const int Nx = 10, Ny = 13, Nz = 16;
    auto m = createMesh3D(Nx, Ny, Nz, 25.0, 2.0 * pi, 50.0);
    auto BC = createBC(m.MS);
    setDirichlet(BC.Right, 0.0);
    setDirichlet(BC.Back, 3.0);
    setDirichlet(BC.Front, 0.0);
    BC.Top.Periodic = true;
    BC.Bottom.Periodic = true;

    const FaceVariable u(m.MS,
                         MatrixXd::Zero(Nx + 1, Ny * Nz),
                         MatrixXd::Zero(Nx, (Ny + 1) * Nz),
                         MatrixXd::Constant(Nx, Ny * (Nz + 1), 0.5));
    const auto [Mbc, RHSbc] = boundaryCondition(BC);
    const SpMat Mfixed = convectionUpwindTerm(u) - diffusionTerm(harmonicMean(createCellVariable(m.MS, 1.0))) + Mbc;

    SolverOptions options;
    options.solver = LinearSolver::Iterative; // much faster than the direct solver in 3D

    const double dt = 1.0;
    auto c = createCellVariable(m.MS, 1.0, &BC);
    for (int n = 0; n < 50; ++n)
    {
        const auto [Mt, RHSt] = transientTerm(c, dt);
        c = solvePDE(m.MS, Mt + Mfixed, RHSt + RHSbc, options);
    }
    exportVtu(m.MS, c, "output/convection_diffusion_3d.vtu");

    const MatrixXd values = interiorValues(c);
    std::cout << "t = 50: c between " << values.minCoeff() << " and " << values.maxCoeff() << '\n';
    return values.minCoeff() > 0.0 && values.maxCoeff() < 3.0 ? 0 : 1;
}
