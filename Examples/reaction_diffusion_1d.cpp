// Steady reaction-diffusion:  D c'' - k c = 0  on [0, L]
// with Dirichlet c(0)=1, c(L)=0. Exercises linearSourceTerm.
// Analytical: c(x) = sinh(s (L-x)) / sinh(s L),  s = sqrt(k/D).
#include "analytical.hpp"

int main()
{
    using namespace CFVTool;
    const double L = 1.0;
    const int Nx = 100;
    const double D = 1.0;
    const double k = 25.0;
    auto m = createMesh1D(Nx, L);

    auto BC = createBC(m.MS);
    BC.Left.A(0, 0) = 0;
    BC.Left.B(0, 0) = 1;
    BC.Left.C(0, 0) = 1;
    BC.Right.A(0, 0) = 0;
    BC.Right.B(0, 0) = 1;
    BC.Right.C(0, 0) = 0;

    auto Df = harmonicMean(createCellVariable(m.MS, D));
    auto kfield = createCellVariable(m.MS, k);
    auto bc = boundaryCondition(BC);

    // D c'' - k c = 0  ->  (Mdiff - Msrc) c = RHS_bc
    SpMat M = diffusionTerm(Df) - linearSourceTerm(kfield) + std::get<0>(bc);
    auto c = solvePDE(m.MS, M, std::get<1>(bc));

    exportVtu(m.MS, c, "output/reaction_diffusion_1d.vtu");
    const double s = std::sqrt(k / D);
    return check("largest error", largestError(c, [&](double x)
                                               { return std::sinh(s * (L - x)) / std::sinh(s * L); }),
                 0.001)
               ? 0
               : 1;
}
