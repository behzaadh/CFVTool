// MATLAB: matlab/Examples/Tutorial/heatconductionfin.m
#include <iostream>
#include "cfvtool.h"

int main()
{
    using namespace CFVTool;
    auto m  = createMesh1D(40, 0.1);
    auto BC = createBC(m.MS);
    BC.Left.C(0, 0)  = 100;
    BC.Right.C(0, 0) = 20;
    auto Df = harmonicMean(createCellVariable(m.MS, 200.0));
    auto bc = boundaryCondition(BC);
    auto c  = solvePDE(m.MS, diffusionTerm(Df) + std::get<0>(bc), std::get<1>(bc));
    exportVtu(m.MS, c, "output/heat_conduction_fin.vtu");
    std::cout << "Heat conduction with fin BC done\n";
    return 0;
}
