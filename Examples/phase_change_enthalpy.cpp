// MATLAB: matlab/Examples/External/PhaseChangeEnthalpyMethod/phaseChangeEnthalpyMethodExample.m
//         (with Functions/StefanProblemAnalyticalSolution.m)
//
// Melting of ice with the enthalpy method. The liquid fraction f enters the heat equation as
// a source of latent heat and is updated until the temperature stops changing:
//
//     rho c dT/dt + div(rho u T) - div(k grad T) = -rho h_melt df/dt
//
// Three cases, as in MATLAB:
//   stefan      two-phase Stefan problem, compared with the exact interface position
//   gradient    fixed temperature gradient on the left side
//   convection  the same with the material moving towards the left side
//
// The convection term follows MATLAB, which leaves out the heat capacity c. An energy balance
// would have div(rho c u T), so treat the third case as a demonstration of the solver only.
// MATLAB calls the left boundary value of cases 2 and 3 a heat flux in W/m^2, but it is
// imposed as dT/dx in K/m.
//
// The time step of 36000 s is the one in Plots_of_phaseChangeEnthalpyMethodExample.m. The main
// script uses 3500 s, which changes the results slightly and takes about three times as long.
#include <algorithm>
#include <cmath>
#include <iostream>
#include <stdexcept>
#include <string>
#include "cfvtool.h"

using namespace CFVTool;

namespace
{

    // Water and ice.
    constexpr double rhoL = 1000.0, rhoS = 1000.0; // [kg/m^3]
    constexpr double kL = 0.6, kS = 2.3;           // [W/m/K]
    constexpr double cL = 4200.0, cS = 2000.0;     // [J/kg/K]
    constexpr double hMelt = 333400.0;             // [J/kg] latent heat
    constexpr double Tmelt = 0.0;                  // [degC]
    constexpr double Tliquidus = 0.01, Tsolidus = -0.01;

    constexpr double Tinitial = -5.0, Twarm = 5.0; // [degC]
    constexpr double dt = 36000.0, tFinal = 2.0e6; // [s]

    /** Exact interface position 2 lambda sqrt(alpha_L t) for a semi-infinite domain. */
    double stefanInterface(double t)
    {
        const double pi = std::acos(-1.0);
        const double alphaL = kL / (rhoL * cL), alphaS = kS / (rhoS * cS);
        const double nu = std::sqrt(alphaL / alphaS);
        const double steL = cL * (Twarm - Tmelt) / hMelt, steS = cS * (Tmelt - Tinitial) / hMelt;
        const auto residual = [&](double x) { // decreases from +inf, so bisection is safe
            return steL / (std::exp(x * x) * std::erf(x)) -
                   steS / (nu * std::exp(nu * nu * x * x) * std::erfc(nu * x)) - x * std::sqrt(pi);
        };
        double lo = 1e-6, hi = 3.0;
        for (int i = 0; i < 100; ++i)
        {
            const double mid = 0.5 * (lo + hi);
            (residual(mid) > 0.0 ? lo : hi) = mid;
        }
        return 2.0 * lo * std::sqrt(alphaL * t);
    }

    /** Property of the mixture, with ghosts that copy the neighbouring cell. */
    CellVariable mix(const CellVariable &liquid, double valueL, double valueS)
    {
        return createCellVariable(liquid.Domain, interiorValues(valueL * liquid + valueS * (1.0 - liquid)));
    }

    /** Runs one case and returns the largest error of the melted depth (case "stefan"). */
    double runCase(const std::string &name)
    {
        const double Lx = 2.0, Ly = 2.0; // [m]
        const bool stefan = name == "stefan";
        // The Stefan problem is one-dimensional, so two cells in y are enough.
        const MeshStructure mesh = createMesh2D(50, stefan ? 2 : 3, Lx, Ly).MS;

        BoundaryCondition BC = createBC(mesh);
        if (stefan)
        {
            BC.Left.A.setZero();
            BC.Left.B.setOnes();
            BC.Left.C.setConstant(Twarm);
        }
        else
        {
            BC.Left.C.setConstant(-1000.0); // dT/dx [K/m]
        }
        BC.Right.A.setZero();
        BC.Right.B.setOnes();
        BC.Right.C.setConstant(Tinitial);
        const auto bc = boundaryCondition(BC);

        FaceVariable velocity = createFaceVariable(mesh, 0.0);
        if (name == "convection")
            velocity.Xvalue.setConstant(-0.005); // [m/s]

        CellVariable T = createCellVariable(mesh, Tinitial, &BC);
        CellVariable liquid = createCellVariable(mesh, 0.0);

        const double tolerance = 1e-8; // [K]
        const double relaxation = 0.7;
        const int maxIterations = 10000;

        double maxError = 0.0;
        int totalIterations = 0;
        const int steps = static_cast<int>(tFinal / dt);
        for (int step = 1; step <= steps; ++step)
        {
            const CellVariable liquidOld = liquid;
            const auto transient = transientTerm(T, dt, mix(liquidOld, rhoL * cL, rhoS * cS));

            double change = 1.0;
            int iterations = 0;
            while (change > tolerance)
            {
                if (++iterations > maxIterations)
                {
                    throw std::runtime_error("phase_change_enthalpy: the liquid fraction does not converge");
                }
                const CellVariable rho = mix(liquid, rhoL, rhoS), c = mix(liquid, cL, cS);

                const SpMat M = std::get<0>(transient) + std::get<0>(bc) -
                                diffusionTerm(harmonicMean(mix(liquid, kL, kS))) +
                                convectionTerm(harmonicMean(rho) * velocity);
                const VectorXd rhs = std::get<1>(transient) + std::get<1>(bc) +
                                     constantSourceTerm(rho * hMelt * (liquidOld - liquid) / dt);

                const CellVariable Told = T;
                T = solvePDE(mesh, M, rhs);
                change = (T.Value - Told.Value).cwiseAbs().maxCoeff();

                // Move f towards the value that matches T on the melting range.
                const CellVariable Tmix = liquid * (Tliquidus - Tsolidus) + Tsolidus;
                liquid = createCellVariable(
                    mesh, interiorValues(celleval([](double f)
                                                  { return std::clamp(f, 0.0, 1.0); },
                                                  liquid + relaxation * c / hMelt * (T - Tmix))));
            }
            totalIterations += iterations;

            const double melted = domainInt(liquid) / Ly; // [m] depth of liquid
            if (stefan)
                maxError = std::max(maxError, std::fabs(melted - stefanInterface(step * dt)));
            if (step == steps || step == steps / 2)
            {
                std::cout << name << ": t = " << step * dt / 86400.0 << " days, melted depth " << melted << " m";
                if (stefan)
                    std::cout << " (exact " << stefanInterface(step * dt) << ")";
                std::cout << ", T from " << interiorValues(T).minCoeff() << " to " << interiorValues(T).maxCoeff()
                          << " degC\n";
            }
        }
        std::cout << name << ": " << steps << " time steps, " << totalIterations << " iterations\n";

        VtuWriter writer("output/phase_change_" + name + ".vtu");
        writer.writeGrid(mesh);
        writer.writeCellScalar("temperature", T);
        writer.writeCellScalar("liquid_fraction", liquid);
        writer.close();
        return maxError;
    }

} // namespace

int main()
{
    const double error = runCase("stefan");
    const double cellWidth = 2.0 / 50.0;
    std::cout << "stefan: largest error of the melted depth " << error << " m (cell width " << cellWidth << " m)\n";
    runCase("gradient");
    runCase("convection");

    if (error > cellWidth)
    {
        std::cerr << "phase_change_enthalpy: the interface does not match the exact solution\n";
        return 1;
    }
    return 0;
}
