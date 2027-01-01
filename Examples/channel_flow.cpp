// MATLAB: matlab/Examples/External/SteadyLidDrivenCavityProblem/Testcases/CouetteFlow.m
//         matlab/Examples/External/SteadyLidDrivenCavityProblem/Testcases/PoiseuilleFlow.m
//
// Fully developed flow between two plates with a given pressure gradient. Both cases check
// the momentum equation used by lid_driven_cavity.cpp against an exact solution:
//
//   Couette    (top plate moves at U):  u(y) = U y / h
//   Poiseuille (both plates at rest):   u(y) = -dp/dx (h^2 - (y - h)^2) / (2 mu)
#include <cmath>
#include <functional>
#include <iostream>
#include <string>
#include "cfvtool.h"
#include "momentum_equation.hpp"

using namespace CFVTool;

namespace
{

    // Returns the largest error relative to the largest exact velocity.
    double runCase(const std::string &name, const MeshStructure &mesh, double topVelocity, double dPdx,
                   const std::function<double(double)> &exact)
    {
        const double mu = 0.001;   // [Pa.s]
        const double rho = 1000.0; // [kg/m^3]

        BoundaryCondition U_BC = createBC(mesh); // zero gradient at the inlet and outlet
        setDirichlet(U_BC.Top, topVelocity);
        setDirichlet(U_BC.Bottom, 0.0);

        BoundaryCondition V_BC = createBC(mesh);
        for (sBC *side : {&V_BC.Left, &V_BC.Right, &V_BC.Top, &V_BC.Bottom})
            setDirichlet(*side, 0.0);

        const auto zero = createCellVariable(mesh, 0.0);
        const auto flow = solveMomentum(zero, zero, U_BC, V_BC, createCellVector(mesh, dPdx, 0.0),
                                        createFaceVariable(mesh, mu), createFaceVariable(mesh, 0.0), rho, 1.0);

        const MatrixXd U = interiorValues(flow.U);
        double maxError = 0.0, maxExact = 0.0;
        for (Eigen::Index j = 0; j < U.cols(); ++j)
        {
            const double u = exact(mesh.Cellcenters.Y(j));
            maxExact = std::max(maxExact, std::fabs(u));
            for (Eigen::Index i = 0; i < U.rows(); ++i)
                maxError = std::max(maxError, std::fabs(U(i, j) - u));
        }

        std::cout << name << ": max velocity " << U.maxCoeff() << " m/s, relative error " << maxError / maxExact
                  << '\n';
        exportVtu(mesh, flow.U, "output/channel_flow_" + name + ".vtu");
        return maxError / maxExact;
    }

} // namespace

int main()
{
    const double h = 4.0; // [m]

    const double couette =
        runCase("couette", createMesh2D(8, 8, 2.0 * h, h).MS, 10.0, 0.0, [&](double y)
                { return 10.0 * y / h; });

    // Here h is half the channel height.
    const double dPdx = -0.01, mu = 0.001;
    const double poiseuille =
        runCase("poiseuille", createMesh2D(20, 20, 2.0 * h, 2.0 * h).MS, 0.0, dPdx,
                [&](double y)
                { return -dPdx * (h * h - (y - h) * (y - h)) / (2.0 * mu); });

    // A linear profile is exact; the parabola has a second-order error at the walls.
    if (couette > 1e-10 || poiseuille > 5e-3)
    {
        std::cerr << "channel_flow: the velocity does not match the exact solution\n";
        return 1;
    }
    return 0;
}
