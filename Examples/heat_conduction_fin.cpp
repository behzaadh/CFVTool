// MATLAB: matlab/Examples/Tutorial/heatconductionfin.m
//
// Steady temperature in an aluminium fin of 10 cm by 1 cm. The base is hot; the other three sides
// lose heat to the air, -k dT/dn = h (T - Tair), where n points out of the fin.
#include "analytical.hpp"
#include "boundary_helpers.hpp"

int main()
{
    using namespace CFVTool;
    const double L = 0.1;        // [m] length
    const double W = 0.01;       // [m] thickness
    const double Tair = 298.15;  // [K]
    const double Tbase = 373.15; // [K]
    const double k = 237.0;      // [W/(m K)] thermal conductivity
    const double h = 10.0;       // [W/(m^2 K)] heat transfer coefficient
    const int Nx = 50;
    const int Ny = 20;
    auto m = createMesh2D(Nx, Ny, L, W);

    auto BC = createBC(m.MS);
    setDirichlet(BC.Left, Tbase);
    // A dT/dy + B T = C uses the gradient in the direction of the axis, hence the minus sign at the bottom.
    for (auto [side, a] : {std::pair(&BC.Right, k / h), std::pair(&BC.Top, k / h), std::pair(&BC.Bottom, -k / h)})
    {
        side->A.setConstant(a);
        side->B.setOnes();
        side->C.setConstant(Tair);
    }

    const auto [Mbc, RHSbc] = boundaryCondition(BC);
    const auto T = solvePDE(m.MS, diffusionTerm(geometricMean(createCellVariable(m.MS, k))) + Mbc, RHSbc);
    exportVtu(m.MS, T, "output/heat_conduction_fin.vtu");

    // The fin is thin, so the temperature is close to the solution of the 1D fin equation.
    const double s = std::sqrt(2.0 * h / (k * W));
    const double tip = h / (s * k);
    const MatrixXd Tin = interiorValues(T);
    double error = 0.0;
    for (int i = 0; i < Nx; ++i)
    {
        const double d = s * (L - m.MS.Cellcenters.X(i));
        const double exact = Tair + (Tbase - Tair) * (std::cosh(d) + tip * std::sinh(d)) / (std::cosh(s * L) + tip * std::sinh(s * L));
        error = std::max(error, std::abs(Tin.row(i).mean() - exact));
    }
    std::cout << "temperature between " << Tin.minCoeff() << " K and " << Tin.maxCoeff() << " K\n";
    return check("largest difference from the 1D fin equation [K]", error, 0.05) ? 0 : 1;
}
