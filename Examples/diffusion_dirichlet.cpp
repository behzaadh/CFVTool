// MATLAB: matlab/Examples/Tutorial/diffusiontutorial_dirichlet.m
#include <iostream>
#include "cfvtool.h"

int main()
{
    using namespace CFVTool;
    auto m  = createMesh1D(30, 1.0);
    auto BC = createBC(m.MS);
    BC.Left.B(0, 0)  = 1; BC.Left.C(0, 0)  = 1;
    BC.Right.B(0, 0) = 1; BC.Right.C(0, 0) = 0;
    auto Dface = harmonicMean(createCellVariable(m.MS, 0.5));
    auto bc    = boundaryCondition(BC);
    auto c     = solvePDE(m.MS, diffusionTerm(Dface) + std::get<0>(bc), std::get<1>(bc));
    exportVtu(m.MS, c, "output/diffusion_dirichlet.vtu");
    std::cout << "Dirichlet diffusion done\n";
    return 0;
}
