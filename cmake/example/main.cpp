// Flow carries a warm front into a cold channel, while heat also spreads by diffusion.
#include "cfvtool.h"
#include <iostream>

int main()
{
    using namespace CFVTool;

    // Channel of 2 m x 1 m with 100 x 50 cells
    const MeshStructure mesh = createMesh2D(100, 50, 2.0, 1.0).MS;

    // Left side: phi = 1. The other sides: no gradient.
    BoundaryCondition BC = createBC(mesh);
    BC.Left.A.setZero();
    BC.Left.B.setOnes();
    BC.Left.C.setOnes();
    const auto [Mbc, RHSbc] = boundaryCondition(BC);

    FaceVariable u = createFaceVariable(mesh, 1.0); // velocity in x [m/s]
    u.Yvalue.setZero();
    const FaceVariable D = createFaceVariable(mesh, 0.01); // diffusion coefficient [m^2/s]
    const SpMat M = convectionUpwindTerm(u) - diffusionTerm(D) + Mbc;

    CellVariable phi = createCellVariable(mesh, 0.0);
    const double dt = 0.01; // time step [s]
    PDESolver solver;
    for (int step = 0; step < 100; ++step)
    {
        const auto [Mt, RHSt] = transientTerm(phi, dt);
        phi = solver.solvePDE(mesh, Mt + M, RHSt + RHSbc);
    }

    exportVtu(mesh, phi, "front.vtu"); // open this file in ParaView
    std::cout << "Mean value after 1 s: " << interiorValues(phi).mean() << '\n'
              << "Written: front.vtu\n"
              << "Intel oneMKL found: " << (hasMKL() ? "yes" : "no") << '\n';
}
