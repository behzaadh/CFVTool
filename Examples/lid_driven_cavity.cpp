// MATLAB: matlab/Examples/External/SteadyLidDrivenCavityProblem/SteadyLidDrivenCavityExample.m
//         (with Functions/GhiaSolution.m)
//
// Steady flow in a square cavity whose lid slides at constant speed, solved with the SIMPLE
// algorithm on a collocated grid and compared with the reference solution of
//   Ghia, Ghia and Shin, "High-Re solutions for incompressible flow using the Navier-Stokes
//   equations and a multigrid method", J. Comput. Phys. 48 (1982) 387-411.
//
// Usage: lid_driven_cavity [Re]      Re = 100 (default), 400 or 1000
//
// Differences from the MATLAB script:
//  - The pressure correction p' obeys div(1/aP grad p') = div u. MATLAB has an extra factor
//    1/dx in that coefficient, which relaxes the pressure by about 0.002 per iteration, so
//    its 250 iterations stop before convergence. Here the relaxation factor is explicit and
//    the loop runs until the velocity no longer changes.
//  - The error in v is taken along y = L/2. The MATLAB RMSEv uses the values along x = L/2.
#include <array>
#include <cmath>
#include <cstdlib>
#include <iostream>
#include "cfvtool.h"
#include "momentum_equation.hpp"

using namespace CFVTool;

namespace
{

    const std::array<double, 17> ghiaY = {1.0, 0.9766, 0.9688, 0.9609, 0.9531, 0.8516, 0.7344, 0.6172, 0.5,
                                          0.4531, 0.2813, 0.1719, 0.1016, 0.0703, 0.0625, 0.0547, 0.0};
    const std::array<double, 17> ghiaX = {1.0, 0.9688, 0.9609, 0.9531, 0.9453, 0.9063, 0.8594, 0.8047, 0.5,
                                          0.2344, 0.2266, 0.1563, 0.0938, 0.0781, 0.0703, 0.0625, 0.0};

    struct GhiaProfiles
    {
        double Re;
        std::array<double, 17> u; // at x = L/2, for each ghiaY
        std::array<double, 17> v; // at y = L/2, for each ghiaX
    };

    const std::array<GhiaProfiles, 3> ghia = {{
        {100.0,
         {1.0, 0.84123, 0.78871, 0.73722, 0.68717, 0.23151, 0.00332, -0.13641, -0.20581,
          -0.2109, -0.15662, -0.1015, -0.06434, -0.04775, -0.04192, -0.03717, 0.0},
         {0.0, -0.05906, -0.07391, -0.08864, -0.10313, -0.16914, -0.22445, -0.24533, 0.05454,
          0.17527, 0.17507, 0.16077, 0.12317, 0.1089, 0.10091, 0.09233, 0.0}},
        {400.0,
         {1.0, 0.75837, 0.68439, 0.61756, 0.55892, 0.29093, 0.16256, 0.02135, -0.11477,
          -0.17119, -0.32726, -0.24299, -0.14612, -0.10338, -0.09266, -0.08186, 0.0},
         {0.0, -0.12146, -0.15663, -0.19254, -0.22847, -0.23827, -0.44993, -0.38598, 0.05186,
          0.30174, 0.30203, 0.28124, 0.22965, 0.2092, 0.19713, 0.1836, 0.0}},
        {1000.0,
         {1.0, 0.65928, 0.57492, 0.51117, 0.46604, 0.33304, 0.18719, 0.05702, -0.0608,
          -0.10648, -0.27805, -0.38289, -0.2973, -0.2222, -0.20196, -0.18109, 0.0},
         {0.0, -0.21388, -0.27669, -0.33714, -0.39188, -0.5155, -0.42665, -0.31966, 0.02526,
          0.32235, 0.33075, 0.37095, 0.32627, 0.30353, 0.29012, 0.27485, 0.0}},
    }};

    // Linear interpolation, extrapolating from the last two points outside the range.
    double interpolate(const VectorXd &x, const VectorXd &y, double at)
    {
        Eigen::Index i = 0;
        while (i < x.size() - 2 && at > x(i + 1))
            ++i;
        return y(i) + (y(i + 1) - y(i)) * (at - x(i)) / (x(i + 1) - x(i));
    }

    double rmsError(const VectorXd &position, const VectorXd &velocity, double length,
                    const std::array<double, 17> &refPosition, const std::array<double, 17> &refVelocity)
    {
        double sum = 0.0;
        for (std::size_t i = 0; i < refPosition.size(); ++i)
        {
            const double difference = interpolate(position, velocity, refPosition[i] * length) - refVelocity[i];
            sum += difference * difference;
        }
        return std::sqrt(sum / refPosition.size());
    }

} // namespace

int main(int argc, char **argv)
{
    const double Re = argc > 1 ? std::atof(argv[1]) : 100.0;

    const GhiaProfiles *reference = nullptr;
    for (const auto &profiles : ghia)
    {
        if (profiles.Re == Re)
            reference = &profiles;
    }
    if (!reference)
    {
        std::cerr << "lid_driven_cavity: Re must be 100, 400 or 1000\n";
        return 1;
    }

    const int N = 51;               // odd, so that a cell row lies on each centre line
    const double L = 0.1;           // [m] cavity size
    const double lidVelocity = 1.0; // [m/s]
    const double rho = 1000.0;      // [kg/m^3]
    const double mu = rho * L * lidVelocity / Re;
    const double velocityRelax = 0.9;
    const double pressureRelax = 0.1;
    const double tolerance = 1e-7 * lidVelocity;
    const int maxIterations = 1000;

    const MeshStructure mesh = createMesh2D(N, N, L, L).MS;

    BoundaryCondition U_BC = createBC(mesh), V_BC = createBC(mesh);
    for (BoundaryCondition *BC : {&U_BC, &V_BC})
    {
        for (sBC *side : {&BC->Left, &BC->Right, &BC->Bottom, &BC->Top})
            setDirichlet(*side, 0.0);
    }
    setDirichlet(U_BC.Top, lidVelocity);

    // Only pressure differences matter, so one face at the bottom fixes the level.
    BoundaryCondition P_BC = createBC(mesh);
    P_BC.Bottom.A(N / 2) = 0.0;
    P_BC.Bottom.B(N / 2) = 1.0;
    const auto pressureBC = boundaryCondition(P_BC);

    const FaceVariable viscosity = createFaceVariable(mesh, mu);
    const FaceVariable volume = arithmeticMean(cellVolume(mesh));

    CellVariable U = createCellVariable(mesh, 0.0, &U_BC);
    CellVariable V = createCellVariable(mesh, 0.0, &V_BC);
    CellVariable P = createCellVariable(mesh, 0.0, &P_BC);
    FaceVariable faceVelocity = createFaceVariable(mesh, 0.0);

    double change = 1.0;
    int iteration = 0;
    while (change > tolerance && iteration < maxIterations)
    {
        ++iteration;
        const CellVariable U_old = U, V_old = V;

        // Velocity for the current pressure; it does not conserve mass yet.
        const CellVector gradP = gradientCellTerm(P);
        const auto flow = solveMomentum(U_old, V_old, U_BC, V_BC, gradP, viscosity, faceVelocity, rho,
                                        velocityRelax);
        faceVelocity = RhieChow(flow.U, flow.V, flow.U_aP, flow.V_aP, P, createCellVariable(mesh, gradP.Xvalue),
                                createCellVariable(mesh, gradP.Yvalue));

        // Pressure correction that removes the mass imbalance.
        FaceVariable mobility = volume / arithmeticMean(flow.U_aP);
        mobility.Yvalue = (volume / arithmeticMean(flow.V_aP)).Yvalue;
        const SpMat M = diffusionTerm(velocityRelax * mobility) + std::get<0>(pressureBC);
        const VectorXd rhs = divergenceTerm(faceVelocity) + std::get<1>(pressureBC);
        const auto dP = solvePDE(mesh, M, rhs);

        P += pressureRelax * dP;
        const CellVector gradDP = gradientCellTerm(dP);
        const auto correct = [&](const CellVariable &velocity, const MatrixXd &gradient,
                                 const CellVariable &aP, const BoundaryCondition &BC)
        {
            const auto slope = createCellVariable(mesh, gradient);
            return createCellVariable(
                mesh, interiorValues(velocity - velocityRelax * cellVolume(mesh) / aP * slope), &BC);
        };
        U = correct(flow.U, gradDP.Xvalue, flow.U_aP, U_BC);
        V = correct(flow.V, gradDP.Yvalue, flow.V_aP, V_BC);

        change = std::max(interiorValues(U - U_old).cwiseAbs().maxCoeff(),
                          interiorValues(V - V_old).cwiseAbs().maxCoeff());
        if (iteration % 50 == 0)
        {
            std::cout << "iteration " << iteration << ": velocity change " << change << " m/s\n";
        }
    }

    const VectorXd uCentre = interiorValues(U).row(N / 2).transpose();
    const VectorXd vCentre = interiorValues(V).col(N / 2);
    const double errorU = rmsError(mesh.Cellcenters.Y, uCentre, L, ghiaY, reference->u);
    const double errorV = rmsError(mesh.Cellcenters.X, vCentre, L, ghiaX, reference->v);
    std::cout << "Re " << Re << ": " << iteration << " iterations, RMS difference from Ghia et al.: u " << errorU
              << ", v " << errorV << " (lid speed 1)\n";

    VtuWriter writer("output/lid_driven_cavity.vtu");
    writer.writeGrid(mesh);
    writer.writeCellScalar("U", U);
    writer.writeCellScalar("V", V);
    writer.writeCellScalar("speed", sqrt(U * U + V * V));
    writer.writeCellScalar("pressure", P);
    writer.close();

    if (change > tolerance)
    {
        std::cerr << "lid_driven_cavity: not converged\n";
        return 1;
    }
    // First-order upwind is too diffusive on this grid to match the higher Reynolds numbers.
    if (Re == 100.0 && std::max(errorU, errorV) > 0.01)
    {
        std::cerr << "lid_driven_cavity: the solution does not match the reference\n";
        return 1;
    }
    return 0;
}
