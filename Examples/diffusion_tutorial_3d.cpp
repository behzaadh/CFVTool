// MATLAB: matlab/Examples/Tutorial/diffusiontutorial3D.m
#include <iostream>
#include "cfvtool.h"

int main()
{
    using namespace CFVTool;
    const int N = 5;
    auto m  = createMesh3D(N, N, N, 1.0, 1.0, 1.0);
    auto BC = createBC(m.MS);
    auto D     = createCellVariable(m.MS, 1.0);
    auto Dface = harmonicMean(D);
    auto Mdiff = diffusionTerm(Dface);
    auto bc    = boundaryCondition(BC);
    auto c     = solvePDE(m.MS, Mdiff + std::get<0>(bc), std::get<1>(bc));
    std::cout << "3D diffusion solved" << std::endl;
    exportVtu(m.MS, c, "output/diffusion_tutorial_3d.vtu");
    return 0;
}
