// MATLAB: matlab/Examples/Tutorial/diffusiontutorial2D.m
#include <iostream>
#include "cfvtool.h"

int main()
{
    using namespace CFVTool;
    const int Nx = 10, Ny = 10;
    const double L = 1.0;
    auto m  = createMesh2D(Nx, Ny, L, L);
    auto BC = createBC(m.MS);
    BC.Left.A.col(0).setZero();
    BC.Left.B.col(0).setOnes();
    BC.Left.C.col(0).setOnes();

    auto D     = createCellVariable(m.MS, 1.0);
    auto Dface = harmonicMean(D);
    auto Mdiff = diffusionTerm(Dface);
    auto bc    = boundaryCondition(BC);
    auto c     = solvePDE(m.MS, Mdiff + std::get<0>(bc), std::get<1>(bc));

    std::cout << "2D diffusion solved, max phi=" << c.Value.maxCoeff() << std::endl;
    exportVtu(m.MS, c, "output/diffusion_tutorial_2d.vtu");
    return 0;
}
