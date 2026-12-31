// MATLAB: matlab/Examples/Tutorial/diffconv3D.m
// Steady 3D convection-diffusion with an inlet on the west face.
#include <iostream>
#include "cfvtool.h"

int main()
{
    using namespace CFVTool;
    const int Nx = 8, Ny = 8, Nz = 8;
    auto      m  = createMesh3D(Nx, Ny, Nz, 1.0, 1.0, 1.0);

    auto BC = createBC(m.MS);
    BC.Left.A.setZero();
    BC.Left.B.setOnes();
    BC.Left.C.setOnes(); // inlet concentration = 1 on the west boundary

    auto Df = harmonicMean(createCellVariable(m.MS, 0.05));

    // Pure x-direction velocity field.
    FaceVariable u(m.MS,
                   MatrixXd::Constant(Nx + 1, Ny * Nz, 1.0),
                   MatrixXd::Zero(Nx, (Ny + 1) * Nz),
                   MatrixXd::Zero(Nx, Ny * (Nz + 1)));

    auto  bc     = boundaryCondition(BC);
    SpMat Mtotal = convectionUpwindTerm(u) - diffusionTerm(Df) + std::get<0>(bc);
    auto  c      = solvePDE(m.MS, Mtotal, std::get<1>(bc));

    exportVtu(m.MS, c, "output/convection_diffusion_3d.vtu");
    std::cout << "3D convection-diffusion done\n";
    return 0;
}
