// MATLAB: matlab/Examples/Advanced/
//
//   case          MATLAB script                shows
//   pressure      BL2Dcoupled_frac.m           waterflood between two fixed pressures
//   flow_rate     BL2Dcoupled_frac_flow.m      waterflood with a fixed injection velocity
//   single_phase  BL2Dcoupled_frac_single.m    injection of a compressible fluid
//
// The reservoir is a grid of matrix blocks with a fracture, one thin cell wide, between all of
// them. Fluid enters near the lower left corner and leaves near the upper right corner.
//
// The MATLAB author notes that the last two cases do not work well. Here the implicit solver cuts
// the time step when needed, and the injection boundary of `flow_rate` uses the mobility of the
// flowing water, so that the chosen rate enters.
//
// Usage: fractured_reservoir [case] [fraction of the MATLAB end time]. The default is `pressure`.
#include <iostream>
#include <map>
#include "two_phase_flow.hpp"

using namespace two_phase;

namespace
{

    constexpr double mu_water = 1e-3; // [Pa.s]
    constexpr double p0 = 1e5;        // [Pa] initial and outlet pressure
    constexpr int inletCells = 5, outletCells = 6;

    // n fractures of the given width at equal distance, with matrix blocks between them.
    VectorXd fractureFaces(int n, double length, double width)
    {
        VectorXd faces(2 * n);
        for (int i = 0; i < n; ++i)
        {
            faces(2 * i) = length * i / (n - 1);
            faces(2 * i + 1) = faces(2 * i) + width;
        }
        return faces;
    }

    struct Reservoir
    {
        MeshStructure mesh;
        CellVariable k, phi;
        double inletWidth = 0.0;

        Reservoir(int nx, int ny, double W, double H, double kMatrix, double kFracture)
        {
            VectorXd x = fractureFaces(nx, W, 0.001), y = fractureFaces(ny, H, 0.01);
            mesh = createMesh2D(x, y).MS;
            inletWidth = y(inletCells) - y(0);
            MatrixXd value(mesh.Dims[0], mesh.Dims[1]);
            for (Eigen::Index j = 0; j < value.cols(); ++j)
            {
                for (Eigen::Index i = 0; i < value.rows(); ++i)
                {
                    value(i, j) = i % 2 == 0 || j % 2 == 0 ? kFracture : kMatrix;
                }
            }
            k = createCellVariable(mesh, value);
            phi = createCellVariable(mesh, 0.2);
        }

        Eigen::Index ny() const { return mesh.Dims[1]; }
    };

    bool flood(const std::string &name, const Reservoir &r, const Problem &pb, double tEnd, double dt, double injected)
    {
        StepControl c{dt};
        c.dtMax = dt;
        const State start = initialState(pb, p0, 0.0);
        State s = start;
        double t = 0.0;
        const bool finished = advanceImplicit(pb, s, t, tEnd, c, {1e-5, 1e-5, 20});
        writeState("fractured_" + name, s, r.k);

        const double oil = oilInPlace(pb, start), gained = oil - oilInPlace(pb, s);
        std::cout << name << ": " << t << " s, " << c.steps << " steps, " << c.iterations << " iterations, "
                  << c.rejected << " rejected\n  recovery factor " << gained / oil << ", pressure at the inlet "
                  << s.p.Value(1, 1) / 1e5 << " bar\n";
        double error = std::max(std::fabs(gained - c.waterIn), std::fabs(gained + c.oilIn)) / gained;
        if (injected > 0.0)
        {
            error = std::max(error, std::fabs(c.waterIn - injected * t) / gained);
        }
        std::cout << "  largest balance error of water and oil " << error << '\n';
        if (!finished || !(error < 1e-3))
        {
            std::cerr << "fractured_reservoir " << name << ": not converged, or fluid is not conserved\n";
            return false;
        }
        return true;
    }

    const Corey straightLines{0.4, 0.8, 0.0, 0.0, 1.0, 1.0};

    bool fixedPressure(double fraction)
    {
        const Reservoir r(30, 20, 50.0, 30.0, 2e-12, 1000e-12);
        Problem pb(r.k, r.phi, mu_water, 10e-3);
        pb.setCurves(straightLines);
        setDirichlet(pb.p_BC.Left, 50e5, 0, inletCells);
        setDirichlet(pb.sw_BC.Left, 1.0, 0, inletCells);
        setDirichlet(pb.p_BC.Right, p0, r.ny() - outletCells, outletCells);
        return flood("pressure", r, pb, fraction * 1e5, 100.0, 0.0);
    }

    bool fixedRate(double fraction)
    {
        const double velocity = 5e-5; // [m/s]
        const Reservoir r(50, 30, 50.0, 30.0, 2e-12, 100e-12);
        Problem pb(r.k, r.phi, mu_water, 1e-3);
        pb.setCurves(straightLines);
        setDirichlet(pb.sw_BC.Left, 1.0, 0, inletCells);
        setDirichlet(pb.p_BC.Right, p0, r.ny() - outletCells, outletCells);
        for (int j = 0; j < inletCells; ++j)
        {
            pb.p_BC.Left.A(j, 0) = straightLines.krw0 * pb.lw.Xvalue(0, j);
            pb.p_BC.Left.B(j, 0) = 0.0;
            pb.p_BC.Left.C(j, 0) = -velocity;
        }
        return flood("flow_rate", r, pb, fraction * 1e4, 10.0, velocity * r.inletWidth);
    }

    bool singlePhase(double fraction)
    {
        const double velocity = 1e-6;        // [m/s]
        const double compressibility = 1e-3; // [1/Pa]
        const double kFracture = 1000e-12;
        const Reservoir r(50, 10, 500.0, 30.0, 1e-12, kFracture);

        BoundaryCondition BC = createBC(r.mesh);
        setDirichlet(BC.Right, p0, r.ny() - outletCells, outletCells);
        BC.Left.A.col(0).head(inletCells).setConstant(kFracture / mu_water);
        BC.Left.B.col(0).head(inletCells).setZero();
        BC.Left.C.col(0).head(inletCells).setConstant(-velocity);
        const auto bc = boundaryCondition(BC);

        const FaceVariable mobility = harmonicMean(r.k) / mu_water;
        const SpMat steady = diffusionTerm(-mobility) + std::get<0>(bc);
        const CellVariable storage = compressibility * r.phi;
        const double dt = 1000.0;
        const int steps = std::max(1, static_cast<int>(std::lround(1000 * fraction)));

        CellVariable p = createCellVariable(r.mesh, p0, &BC);
        double inflow = 0.0;
        for (int i = 0; i < steps; ++i)
        {
            const auto transient = transientTerm(p, dt, storage);
            p = solvePDE(r.mesh, steady + std::get<0>(transient), std::get<1>(bc) + std::get<1>(transient));
            inflow += dt * netInflow(-(mobility * gradientTerm(p)));
        }
        VtuWriter writer("output/fractured_single_phase.vtu");
        writer.writeGrid(r.mesh);
        writer.writeCellScalar("pressure", p);
        writer.writeCellScalar("permeability", r.k);
        writer.close();

        const double stored = domainInt(storage * (p - p0));
        const double injected = velocity * r.inletWidth * dt * steps;
        const double error = std::fabs(stored - inflow) / injected;
        std::cout << "single_phase: " << dt * steps << " s, pressure rise at the inlet " << p.Value(1, 1) - p0
                  << " Pa\n  injected " << injected << " m^2, stored " << stored << " m^2, balance error " << error << '\n';
        return error < 1e-6;
    }

} // namespace

int main(int argc, char **argv)
{
    const std::map<std::string, bool (*)(double)> cases = {
        {"pressure", fixedPressure}, {"flow_rate", fixedRate}, {"single_phase", singlePhase}};
    const auto selected = cases.find(argc > 1 ? argv[1] : "pressure");
    const double fraction = argc > 2 ? std::atof(argv[2]) : 1.0;
    if (selected == cases.end() || !(fraction > 0.0 && fraction <= 1.0))
    {
        std::cerr << "usage: fractured_reservoir [pressure|flow_rate|single_phase] [fraction of the end time, 0 to 1]\n";
        return 1;
    }
    return selected->second(fraction) ? 0 : 1;
}
