// MATLAB: matlab/Examples/Tutorial/diffusiontutorialradial2D.m
#include <iostream>
#include "cfvtool.h"

int main()
{
    using namespace CFVTool;
    auto m  = createMeshRadial2D(10, 12, 1.0, 6.28);
    auto BC = createBC(m.MS);
    auto Df = harmonicMean(createCellVariable(m.MS, 1.0));
    auto bc = boundaryCondition(BC);
    auto c  = solvePDE(m.MS, diffusionTerm(Df) + std::get<0>(bc), std::get<1>(bc));
    exportVtu(m.MS, c, "output/diffusion_radial_2d.vtu");
    std::cout << "Radial 2D diffusion done\n";
    return 0;
}
