// MATLAB: matlab/Examples/Validation/heat_transfer_1D.mlx
//         (with T_analytical_dirichlet.mlx and T_analytical_neuman.mlx)
//
// Transient heat conduction in a 1D semi-infinite solid:
//
//     dT/dt - div(alpha grad T) = 0,   alpha = k / (rho c)
//
// validated against the analytical (error-function) solutions:
//   Dirichlet T(0)=Ts : T(x,t) = (T0 - Ts) erf(x / sqrt(4 alpha t)) + Ts
//   Neumann -k dT/dx=qs: T(x,t) = T0 + qs/k sqrt(4 alpha t / pi) exp(-x^2/(4 alpha t))
//                                    - qs/k x (1 - erf(x / sqrt(4 alpha t)))
//
// The simulation time is kept short enough that the heat front does not reach
// the right boundary, approximating the semi-infinite domain.
#include <cmath>
#include <iostream>
#include <string>
#include "cfvtool.h"

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

using namespace CFVTool;

namespace
{

    // Physical parameters (steel-like solid).
    constexpr double L = 1.0;      // [m] domain length
    constexpr double kth = 20.0;   // [W/m/K] thermal conductivity
    constexpr double rho = 8000.0; // [kg/m^3]
    constexpr double cp = 500.0;   // [J/kg/K]
    const double alfa = kth / (rho * cp);
    constexpr double T0 = 300.0;  // [K] initial temperature
    constexpr double Ts = 350.0;  // [K] Dirichlet surface temperature
    constexpr double qs = 1000.0; // [W/m^2] surface heat flux

    double tAnalyticalDirichlet(double x, double t)
    {
        return (T0 - Ts) * std::erf(x / std::sqrt(4.0 * alfa * t)) + Ts;
    }

    double tAnalyticalNeumann(double x, double t)
    {
        const double s = std::sqrt(4.0 * alfa * t);
        return T0 + qs / kth * std::sqrt(4.0 * alfa * t / M_PI) * std::exp(-x * x / (4.0 * alfa * t)) - qs / kth * x * (1.0 - std::erf(x / s));
    }

    double runCase(const std::string &kind)
    {
        const int Nx = 20;
        auto m = createMesh1D(Nx, L);

        const double t_sim = L * L / (20.0 * alfa);
        const int time_steps = 50;
        const double dt = t_sim / time_steps;

        auto BC = createBC(m.MS); // right boundary stays no-flux Neumann
        if (kind == "Dirichlet")
        {
            BC.Left.A(0, 0) = 0.0;
            BC.Left.B(0, 0) = 1.0;
            BC.Left.C(0, 0) = Ts;
        }
        else
        { // Neumann constant-flux: -k dT/dx = qs
            BC.Left.A(0, 0) = kth;
            BC.Left.B(0, 0) = 0.0;
            BC.Left.C(0, 0) = -qs;
        }

        auto T = createCellVariable(m.MS, T0, &BC);

        auto alfaFace = harmonicMean(createCellVariable(m.MS, alfa));
        auto Mdiff = diffusionTerm(alfaFace);
        auto bc = boundaryCondition(BC);
        const SpMat &Mbc = std::get<0>(bc);
        const VectorXd &RHSbc = std::get<1>(bc);

        for (int n = 0; n < time_steps; ++n)
        {
            auto tr = transientTerm(T, dt);
            SpMat M = Mbc + std::get<0>(tr) - Mdiff;
            VectorXd RHS = RHSbc + std::get<1>(tr);
            T = solvePDE(m.MS, M, RHS);
        }

        // Compare interior cell centers against the analytical solution.
        const VectorXd &xc = m.MS.Cellcenters.X;
        double maxErr = 0.0;
        for (int i = 0; i < Nx; ++i)
        {
            const double ana = (kind == "Dirichlet") ? tAnalyticalDirichlet(xc(i), t_sim)
                                                     : tAnalyticalNeumann(xc(i), t_sim);
            maxErr = std::max(maxErr, std::abs(T.Value(i + 1, 0) - ana));
        }

        std::cout << kind << " case: max|T_num - T_ana| = " << maxErr << " K"
                  << "  (T_left_num=" << T.Value(1, 0) << ")\n";

        exportVtu(m.MS, T, "output/heat_transfer_1d_" + kind + ".vtu");
        return maxErr;
    }

} // namespace

int main()
{
    std::cout << "1D transient heat conduction vs analytical erf solution\n"
              << "alpha = " << alfa << " m^2/s\n";
    runCase("Dirichlet");
    runCase("Neumann");
    return 0;
}
