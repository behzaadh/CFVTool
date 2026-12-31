// MATLAB: matlab/Examples/Tutorial/diffusiontutorial_spherical.m
#include <iostream>
#include "cfvtool.h"

int main()
{
    using namespace CFVTool;
    auto m  = createMeshSpherical1D(30, 1.0);
    auto BC = createBC(m.MS);
    BC.Left.B(0, 0)  = 1;
    BC.Left.C(0, 0)  = 1;
    BC.Right.B(0, 0) = 1;
    BC.Right.C(0, 0) = 0;
    auto Df = harmonicMean(createCellVariable(m.MS, 1.0));
    auto bc = boundaryCondition(BC);
    auto c  = solvePDE(m.MS, diffusionTerm(Df) + std::get<0>(bc), std::get<1>(bc));
    exportVtu(m.MS, c, "output/diffusion_spherical_1d.vtu");
    std::cout << "Spherical 1D diffusion done\n";
    return 0;
}
