// MATLAB: matlab/Examples/Tutorial/wave_equation_1D.m
#include <iostream>
#include "cfvtool.h"

int main()
{
    using namespace CFVTool;
    auto m  = createMesh1D(100, 1.0);
    auto BC = createBC(m.MS);
    auto phi = createCellVariable(m.MS, 0.0);
    const double dt = 0.001;
    auto Mt = transientTerm(phi, dt, 1.0);
    auto bc = boundaryCondition(BC);
    auto c  = solvePDE(m.MS, std::get<0>(Mt) + std::get<0>(bc), std::get<1>(Mt) + std::get<1>(bc));
    exportVtu(m.MS, c, "output/wave_equation_1d.vtu");
    std::cout << "Wave equation explicit step done\n";
    return 0;
}
