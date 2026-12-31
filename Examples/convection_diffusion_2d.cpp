// MATLAB: matlab/Examples/Tutorial/convectiondiffusiontutorial2.m
#include <iostream>
#include "cfvtool.h"

int main()
{
    using namespace CFVTool;
    auto m  = createMesh2D(20, 20, 1.0, 1.0);
    auto BC = createBC(m.MS);
    BC.Left.A.col(0).setZero();
    BC.Left.B.col(0).setOnes();
    BC.Left.C.col(0).setOnes();
    auto Df = harmonicMean(createCellVariable(m.MS, 0.01));
    auto u  = createFaceVariable(m.MS, 0.5);
    auto bc = boundaryCondition(BC);
    // PDE:  div(u c) = div(D grad c)  ->  (Mconv - Mdiff) c = RHS_bc
    SpMat Mtotal = convectionTerm(u) - diffusionTerm(Df) + std::get<0>(bc);
    auto c  = solvePDE(m.MS, Mtotal, std::get<1>(bc));
    exportVtu(m.MS, c, "output/convection_diffusion_2d.vtu");
    std::cout << "2D convection-diffusion done\n";
    return 0;
}
