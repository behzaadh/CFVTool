// MATLAB: matlab/Examples/Tutorial/diffusiontutorialExplicit.m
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
    auto phi = createCellVariable(m.MS, 0.0);
    const double dt = 0.001;
    auto mt  = transientTerm(phi, dt);
    auto Df  = harmonicMean(createCellVariable(m.MS, 1.0));
    auto bc  = boundaryCondition(BC);
    // Backward Euler:  alpha (c - c_old)/dt = div(D grad c)  ->  (M_trans - Mdiff) c = RHS_trans
    SpMat Mtotal = std::get<0>(mt) - diffusionTerm(Df) + std::get<0>(bc);
    VectorXd R = std::get<1>(bc) + std::get<1>(mt);
    auto c  = solvePDE(m.MS, Mtotal, R);
    exportVtu(m.MS, c, "output/diffusion_explicit.vtu");
    std::cout << "Explicit transient step done\n";
    return 0;
}
