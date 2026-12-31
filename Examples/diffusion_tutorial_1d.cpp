// MATLAB: matlab/Examples/Tutorial/diffusiontutorial.m
#include <iostream>
#include "cfvtool.h"

int main()
{
    using namespace CFVTool;
    const int    Nx = 20;
    const double L  = 50.0;
    auto         m  = createMesh1D(Nx, L);
    auto         BC = createBC(m.MS);
    BC.Left.A(0, 0)  = 0;
    BC.Left.B(0, 0)  = 1;
    BC.Left.C(0, 0)  = 1;
    BC.Right.A(0, 0) = 0;
    BC.Right.B(0, 0) = 1;
    BC.Right.C(0, 0) = 0;

    auto D     = createCellVariable(m.MS, 1.0);
    auto Dface = harmonicMean(D);
    auto Mdiff = diffusionTerm(Dface);
    auto bc    = boundaryCondition(BC);
    auto M     = Mdiff + std::get<0>(bc);
    auto c     = solvePDE(m.MS, M, std::get<1>(bc));

    std::cout << "phi(left)=" << c.Value(1, 0) << " phi(right)=" << c.Value(Nx, 0) << std::endl;
    exportVtu(m.MS, c, "output/diffusion_tutorial_1d.vtu");
    return 0;
}
