// MATLAB: matlab/Examples/Tutorial/variables_in_space.m
#include <iostream>
#include "cfvtool.h"

int main()
{
    using namespace CFVTool;
    auto m = createMesh1D(40, 2.0);
    MatrixXd Dval(m.MS.Dims[0], 1);
    for (int i = 0; i < Dval.rows(); ++i)
    {
        Dval(i, 0) = 0.1 + 0.9 * i / Dval.rows();
    }
    auto BC = createBC(m.MS);
    auto D = createCellVariable(m.MS, Dval);
    auto Df = harmonicMean(D);
    auto bc = boundaryCondition(BC);
    auto c = solvePDE(m.MS, diffusionTerm(Df) + std::get<0>(bc), std::get<1>(bc));
    exportVtu(m.MS, c, "output/variables_in_space.vtu");
    std::cout << "Variable D diffusion done\n";
    return 0;
}
