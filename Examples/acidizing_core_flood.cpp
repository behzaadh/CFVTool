// MATLAB: matlab/Examples/External/InjectionHClCoreFloodProblem/WromholePropagationMatrixAcidizing.m
//         (Behzad Hosseinzadeh)
//
// Wormhole growth during injection of hydrochloric acid into a carbonate core, with the
// two-scale continuum model of Panga, Ziauddin and Balakotaiah (2005),
// https://doi.org/10.1002/aic.10574. Every time step solves, one after another:
//
//   pressure        div(-K/mu grad p) = -R
//   acid            eps dc/dt + div(u c) - div(D grad c) = -kc ks av / (kc + ks) c
//   porosity        d(eps)/dt = R,     R = alpha kc ks av / (kc + ks) c / rho_solid
//
// and then updates permeability, pore radius, surface area and mass transfer. The run stops
// at breakthrough, when the pressure drop is 1 % of its initial value.
//
// Units follow the MATLAB script: cm, s, g, darcy, cp and atm.
#include <algorithm>
#include <cmath>
#include <iostream>
#include <random>
#include "cfvtool.h"

using namespace CFVTool;

namespace
{

    constexpr double L = 15.24, H = 3.81;                            // [cm] core length and width
    constexpr double r0 = 0.001;                                     // [cm] initial pore radius
    constexpr double a0 = 50.0;                                      // [1/cm] initial interfacial area per volume
    constexpr double K0 = 0.1;                                       // [D] initial permeability
    constexpr double ks = 0.2;                                       // [cm/s] surface reaction rate
    constexpr double Dm = 3.6e-5;                                    // [cm^2/s] acid diffusivity
    constexpr double nu = 0.01;                                      // [cm^2/s] kinematic viscosity
    constexpr double mu = 1.0;                                       // [cp]
    constexpr double pExit = 68.0;                                   // [atm]
    constexpr double ShInf = 3.66;                                   // asymptotic Sherwood number
    constexpr double eps0 = 0.2;                                     // mean porosity
    constexpr double dEps = 0.15;                                    // porosity varies by +- this value
    constexpr double beta = 2.0;                                     // pore broadening
    constexpr double gama = 1.0;                                     // pore connectivity
    constexpr double alphaOs = 0.5;                                  // molecular part of dispersion
    constexpr double lambdaX = 0.5, lambdaT = 0.1;                   // axial and transverse dispersion
    constexpr double mp = 1.0;                                       // mass-transfer constant
    constexpr double u0 = 0.01;                                      // [cm/s] injection velocity
    constexpr double alpha = 1.37;                                   // dissolving power of the acid [g/g]
    constexpr double rhoSolid = 2.71, rhoAcid = 1.0, rhoWater = 1.0; // [g/cm^3]
    constexpr double acidFraction = 0.05;                            // inlet mass fraction
    constexpr double cInlet = acidFraction * (acidFraction * rhoAcid + (1.0 - acidFraction) * rhoWater);

    /** Pore-scale properties that follow from the porosity and the local velocity. */
    struct PoreProperties
    {
        CellVariable K, radius, area;

        explicit PoreProperties(const CellVariable &eps)
            : K(K0 * pow(eps / eps0, gama) * pow(eps * (1.0 - eps0) / (eps0 * (1.0 - eps)), 2.0 * beta)),
              radius(r0 * sqrt(K * eps0 / (K0 * eps))),
              area(a0 * eps * r0 / (eps0 * radius))
        {
        }

        /** Mass-transfer coefficient; `velocity` is a cell field or a number. */
        template <typename Velocity>
        CellVariable massTransfer(const Velocity &velocity) const
        {
            const CellVariable Re = 2.0 * radius * velocity / nu;
            const CellVariable Sh = ShInf + 0.7 * sqrt(Re) * std::cbrt(nu / Dm) / std::sqrt(mp);
            return Sh * Dm / 2.0 / radius;
        }
    };

    /** Porosity eps0 +- dEps, the same values as MATLAB `rand(nx,ny)` in a fresh session. */
    MatrixXd randomPorosity(int nx, int ny)
    {
        std::mt19937 generator(5489);
        MatrixXd eps(nx, ny);
        for (Eigen::Index i = 0; i < eps.size(); ++i)
        {
            const double high = generator() >> 5, low = generator() >> 6; // 53 random bits
            eps.data()[i] = eps0 + dEps - 2.0 * dEps * (high * 67108864.0 + low) / 9007199254740992.0;
        }
        return eps;
    }

    /** Mean pressure on the inlet face minus mean pressure on the outlet face. */
    double pressureDrop(const CellVariable &p)
    {
        const MatrixXd &v = p.Value;
        const Eigen::Index nx = v.rows() - 2, ny = v.cols() - 2;
        return 0.5 * (v.row(0) + v.row(1) - v.row(nx) - v.row(nx + 1)).segment(1, ny).mean();
    }

    /** Darcy speed at cell centres. */
    CellVariable cellSpeed(const FaceVariable &u)
    {
        const Eigen::Index nx = u.Yvalue.rows(), ny = u.Xvalue.cols();
        const MatrixXd ux = 0.5 * (u.Xvalue.topRows(nx) + u.Xvalue.bottomRows(nx));
        const MatrixXd uy = 0.5 * (u.Yvalue.leftCols(ny) + u.Yvalue.rightCols(ny));
        return createCellVariable(u.Domain, (ux.array().square() + uy.array().square()).sqrt().matrix());
    }

} // namespace

int main()
{
    const int nx = 100, ny = 25;
    const MeshStructure mesh = createMesh2D(nx, ny, L, H).MS;
    const double dt = 0.003 * L / u0; // [s]

    CellVariable eps = createCellVariable(mesh, randomPorosity(nx, ny));
    PoreProperties pore(eps);
    CellVariable kc = pore.massTransfer(u0);
    CellVariable c = createCellVariable(mesh, 0.0);
    CellVariable p = c;

    // Pressure: injection rate on the left, fixed value on the right.
    BoundaryCondition BCp = createBC(mesh);
    BCp.Left.C.setConstant(u0);
    BCp.Right.A.setZero();
    BCp.Right.B.setOnes();
    BCp.Right.C.setConstant(pExit);
    // Acid: total (convective and dispersive) flux on the left, zero gradient on the right.
    BoundaryCondition BCc = createBC(mesh);
    BCc.Left.B.setConstant(u0);
    BCc.Left.C.setConstant(u0 * cInlet);

    // With MKL, each solver keeps the analysis of its matrix, which changes only in its values.
    PDESolver pressureSolver, acidSolver;

    double initialDrop = 0.0, time = 0.0;
    bool breakthrough = false;
    const int maxSteps = 20000;
    for (int step = 1; step <= maxSteps; ++step)
    {
        // Pressure
        const CellVariable rate = kc * ks / (ks + kc) * pore.area; // [1/s]
        const FaceVariable permeability = harmonicMean(pore.K / mu);
        BCp.Left.A = -permeability.Xvalue.row(0).transpose();
        const auto bcp = boundaryCondition(BCp);
        const SpMat Mp = std::get<0>(bcp) - diffusionTerm(permeability);
        p = pressureSolver.solvePDE(mesh, Mp, std::get<1>(bcp) - constantSourceTerm(c * rate * alpha / rhoSolid));
        if (step == 1)
            initialDrop = pressureDrop(p);

        const FaceVariable u = -permeability * gradientTerm(p);
        const CellVariable speed = cellSpeed(u);

        // Acid concentration
        const CellVariable molecular = alphaOs * Dm * eps;
        FaceVariable dispersion = harmonicMean(molecular + 2.0 * lambdaX * speed * pore.radius);
        dispersion.Yvalue = harmonicMean(molecular + 2.0 * lambdaT * speed * pore.radius).Yvalue;
        BCc.Left.A = -dispersion.Xvalue.row(0).transpose();
        const auto bcc = boundaryCondition(BCc);
        const auto trans = transientTerm(c, dt, eps);
        const SpMat Mc = std::get<0>(trans) + std::get<0>(bcc) + convectionUpwindTerm(u) -
                         diffusionTerm(dispersion) + linearSourceTerm(rate);
        c = acidSolver.solvePDE(mesh, Mc, std::get<1>(trans) + std::get<1>(bcc));
        c = celleval([](double value)
                     { return value > 1.0 ? cInlet : value; }, c);

        // Dissolution, with the mass transfer of the new velocity
        kc = pore.massTransfer(speed);
        eps = eps + dt * alpha / rhoSolid * c * pore.area * kc * ks / (ks + kc);
        eps.Value.row(0).setConstant(0.99); // open space in front of the core
        pore = PoreProperties(eps);
        kc = pore.massTransfer(speed);

        const double drop = pressureDrop(p);
        if (step % 50 == 0)
        {
            std::cout << "injected " << u0 * time / eps0 / L << " pore volumes, pressure drop " << drop
                      << " atm, mean porosity " << interiorValues(eps).mean() << '\n';
        }
        if (drop < initialDrop / 100.0)
        {
            breakthrough = true;
            std::cout << "breakthrough after " << step << " steps\n";
            break;
        }
        time += dt;
    }

    std::cout.precision(8);
    std::cout << "pore volumes to breakthrough: " << u0 * time / eps0 / L << '\n';

    VtuWriter writer("output/acidizing_core_flood.vtu");
    writer.writeGrid(mesh);
    writer.writeCellScalar("porosity", eps);
    writer.writeCellScalar("acid", c);
    writer.writeCellScalar("pressure", p);
    writer.close();

    if (!breakthrough)
    {
        std::cerr << "acidizing_core_flood: no breakthrough\n";
        return 1;
    }
    return 0;
}
