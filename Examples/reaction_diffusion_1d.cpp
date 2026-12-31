// Steady reaction-diffusion:  D c'' - k c = 0  on [0, L]
// with Dirichlet c(0)=1, c(L)=0. Exercises linearSourceTerm.
// Analytical: c(x) = sinh(s (L-x)) / sinh(s L),  s = sqrt(k/D).
#include <cmath>
#include <iostream>
#include "cfvtool.h"

int main()
{
    using namespace CFVTool;
    const double L  = 1.0;
    const int    Nx = 100;
    const double D  = 1.0;
    const double k  = 25.0;
    auto         m  = createMesh1D(Nx, L);

    auto BC = createBC(m.MS);
    BC.Left.A(0, 0) = 0;  BC.Left.B(0, 0) = 1;  BC.Left.C(0, 0) = 1;
    BC.Right.A(0, 0) = 0; BC.Right.B(0, 0) = 1; BC.Right.C(0, 0) = 0;

    auto Df    = harmonicMean(createCellVariable(m.MS, D));
    auto kfield = createCellVariable(m.MS, k);
    auto bc    = boundaryCondition(BC);

    // D c'' - k c = 0  ->  (Mdiff - Msrc) c = RHS_bc
    SpMat M = diffusionTerm(Df) - linearSourceTerm(kfield) + std::get<0>(bc);
    auto  c = solvePDE(m.MS, M, std::get<1>(bc));

    // Compare midpoint with analytical solution.
    const double s    = std::sqrt(k / D);
    const double xmid = m.MS.Cellcenters.X(Nx / 2 - 1);
    const double cana = std::sinh(s * (L - xmid)) / std::sinh(s * L);
    std::cout << "Reaction-diffusion 1D: c_num(mid)=" << c.Value(Nx / 2, 0)
              << " c_ana(mid)=" << cana << std::endl;

    exportVtu(m.MS, c, "output/reaction_diffusion_1d.vtu");
    return 0;
}
