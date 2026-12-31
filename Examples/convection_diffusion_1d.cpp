// MATLAB: matlab/Examples/Tutorial/convectiondiffusiontutorial.m
#include <iostream>
#include "cfvtool.h"

int main()
{
    using namespace CFVTool;
    auto m  = createMesh1D(50, 1.0);
    auto BC = createBC(m.MS);
    BC.Left.B(0, 0)  = 1;
    BC.Left.C(0, 0)  = 1;
    BC.Right.B(0, 0) = 1;
    BC.Right.C(0, 0) = 0;
    auto Dface = harmonicMean(createCellVariable(m.MS, 0.01));
    auto u     = createFaceVariable(m.MS, 1.0);
    auto bc    = boundaryCondition(BC);
    // PDE:  div(u c) = div(D grad c)  ->  (Mconv - Mdiff) c = RHS_bc
    SpMat Mtotal = convectionTerm(u) - diffusionTerm(Dface) + std::get<0>(bc);
    auto c     = solvePDE(m.MS, Mtotal, std::get<1>(bc));
    std::cout << "Convection-diffusion 1D done, phi[1]=" << c.Value(1, 0) << std::endl;
    exportVtu(m.MS, c, "output/convection_diffusion_1d.vtu");
    return 0;
}
