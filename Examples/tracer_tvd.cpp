// MATLAB: matlab/Examples/Tutorial/tracer_tvd.m
#include <iostream>
#include "cfvtool.h"

int main()
{
    using namespace CFVTool;
    auto m  = createMesh1D(80, 2.0);
    auto BC = createBC(m.MS);
    BC.Left.B(0, 0)  = 1;
    BC.Left.C(0, 0)  = 1;
    BC.Right.B(0, 0) = 1;
    BC.Right.C(0, 0) = 0;
    auto phi = createCellVariable(m.MS, 0.0);
    auto u   = createFaceVariable(m.MS, 1.0);
    auto bc  = boundaryCondition(BC);

    // TVD deferred-correction: iterate because RHS depends on phi.
    for (int it = 0; it < 20; ++it) {
        auto     tvd  = convectionTvdTerm(u, phi, "SUPERBEE");
        SpMat    Mtot = std::get<0>(tvd) + std::get<0>(bc);
        VectorXd rhs  = std::get<1>(bc) + std::get<1>(tvd);
        phi           = solvePDE(m.MS, Mtot, rhs);
    }

    exportVtu(m.MS, phi, "output/tracer_tvd.vtu");
    std::cout << "Tracer TVD transport done\n";
    return 0;
}
