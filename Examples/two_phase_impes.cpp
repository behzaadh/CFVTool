// MATLAB: matlab/Examples/Advanced/, solved with implicit pressure and explicit saturation (IMPES)
//
//   case                 MATLAB script           shows
//   waterflood           BL2D_impes.m            heterogeneous field with capillary pressure
//   block                BL_cap_imb_impes.m      water-filled fractures around an oil-filled block
//   cylinder             BL_cyl_imbibe.m         imbibition through the side of a core
//   core                 imbib_wet_IMPES.m       imbibition through all outer faces of a core
//   core_mixed_wet       imbib_wet_IMPES2.m      the same with a mixed-wet rock
//   cylinder_mixed_wet   BL_cyl_imbibe_wet.m     mixed-wet core of higher permeability
//
// Usage: two_phase_impes [case] [fraction of the MATLAB end time]. Without a case, `cylinder` runs.
#include <fstream>
#include <iostream>
#include <map>
#include "two_phase_flow.hpp"

using namespace two_phase;

namespace
{

    constexpr double mu_water = 1e-3; // [Pa.s]
    constexpr double p0 = 100e5;      // [Pa]
    constexpr double gamma_ow = 0.03; // [N/m] interfacial tension
    constexpr double degree = 3.14159265358979323846 / 180.0;

    struct ImpesRun
    {
        double dt; // [s]
        int iterations = 1;
        double maxChange = std::numeric_limits<double>::infinity(); // of sw in one step; adapts dt
        double growth = 10.0;
        double dtMax = std::numeric_limits<double>::infinity(); // [s]
    };

    // Run to tEnd, write the recovery factor against time, and compare the result with that of the
    // implicit method, which solves the same equations.
    bool run(const std::string &name, const Problem &pb, const CellVariable &k, const State &start, double tEnd,
             ImpesRun r)
    {
        State s = start;
        const double oil = oilInPlace(pb, s);
        std::ofstream recovery("output/two_phase_" + name + "_recovery.csv");
        recovery << "time_days,recovery_factor\n0,0\n";

        double t = 0.0;
        int steps = 0, rejected = 0;
        while (t < tEnd * (1.0 - 1e-12))
        {
            const double dt = std::min(r.dt, tEnd - t);
            const State next = impesStep(pb, s, dt, r.iterations);
            const double change = largestChange(next.sw, s.sw);
            if (!std::isfinite(change))
            {
                std::cerr << name << ": the saturation is not finite\n";
                return false;
            }
            const double factor = std::isfinite(r.maxChange) ? std::min(0.95 * r.maxChange / change, r.growth) : 1.0;
            if (change > r.maxChange)
            {
                ++rejected;
                r.dt = dt * factor;
                continue;
            }
            s = next;
            t += dt;
            ++steps;
            r.dt = std::min(r.dtMax, dt * factor);
            recovery << t / day << ',' << 1.0 - oilInPlace(pb, s) / oil << '\n';
        }

        const MatrixXd sw = interiorValues(s.sw);
        std::cout << name << ": " << t / day << " days, " << steps << " steps, " << rejected
                  << " rejected\n  recovery factor " << 1.0 - oilInPlace(pb, s) / oil << ", water saturation "
                  << sw.minCoeff() << " to " << sw.maxCoeff() << '\n';
        writeState("two_phase_" + name, s, k);
        if (sw.minCoeff() < oilWetRock.swc || sw.maxCoeff() > 1.0 + 1e-6)
        {
            std::cerr << name << ": the saturation leaves the physical range\n";
            return false;
        }

        State implicit = start;
        StepControl c{tEnd / 1000.0};
        c.dtMax = tEnd / 50.0;
        c.maxRelativeChange = 0.2;
        double tImplicit = 0.0;
        if (!advanceImplicit(pb, implicit, tImplicit, tEnd, c, {1e-7, 1e-6, 15}))
        {
            std::cerr << name << ": the implicit method does not converge\n";
            return false;
        }
        const double difference = (sw - interiorValues(implicit.sw)).cwiseAbs().mean();
        std::cout << "  implicit method: " << c.steps << " steps, recovery factor "
                  << 1.0 - oilInPlace(pb, implicit) / oil << ", mean difference in saturation " << difference << '\n';
        if (!(difference < 0.01))
        {
            std::cerr << name << ": the two methods do not agree\n";
            return false;
        }
        return true;
    }

    bool waterflood(double fraction)
    {
        const int nx = 100, ny = 30;
        const double W = 300.0, H = 30.0, u_in = 1.0 / day;
        const MeshStructure mesh = createMesh2D(nx, ny, W, H).MS;
        const CellVariable k = createCellVariable(mesh, field2d(nx, ny, 2e-12, 0.7, 0.2, 0.2));
        Problem pb(k, createCellVariable(mesh, 0.2), mu_water, 2e-3);
        pb.setCurves(oilWetRock);
        pb.capillary = brooksCorey(k, pb.phi, gamma_ow * std::cos(30.0 * degree), 10.0, oilWetRock);
        pb.injectWaterLeft(u_in);
        setDirichlet(pb.p_BC.Right, p0);

        const double dt = W / nx / u_in / 100.0, tEnd = fraction * 1000.0 * dt;
        return run("waterflood", pb, k, initialState(pb, p0, oilWetRock.swc + 0.1), tEnd, {dt});
    }

    bool block(double fraction)
    {
        const int n = 50, first = 9, inner = 31;
        const MeshStructure mesh = createMesh2D(n, n, 0.5, 0.5).MS;
        MatrixXd kValue = MatrixXd::Constant(n, n, 100e-12), phiValue = MatrixXd::Ones(n, n), sw0 = MatrixXd::Ones(n, n);
        kValue.block(first, first, inner, inner).setConstant(0.1e-12);
        phiValue.block(first, first, inner, inner).setConstant(0.2);
        sw0.block(first, first, inner, inner).setConstant(oilWetRock.swc + 0.2);

        const CellVariable k = createCellVariable(mesh, kValue), phi = createCellVariable(mesh, phiValue);
        Problem pb(k, phi, mu_water, 2e-3);
        pb.setCurves(oilWetRock);
        pb.capillary = brooksCorey(k, phi, gamma_ow * std::cos(30.0 * degree), 10.0, oilWetRock);
        setDirichlet(pb.p_BC.Top, p0);
        setDirichlet(pb.sw_BC.Bottom, 0.5);

        // MATLAB keeps dt = 0.3 s. The first steps then overshoot to sw = 1.19 at the block edge, so
        // here the change per step is limited as well.
        return run("block", pb, k, initialState(pb, p0, sw0), fraction * 300.0, {0.3, 3, 0.1, 10.0, 0.3});
    }

    bool cylinder(double fraction)
    {
        const int nr = 20, nz = 50;
        const MeshStructure mesh = createMeshCylindrical2D(nr, nz, 0.02, 0.15).MS;
        const CellVariable k = createCellVariable(mesh, field2d(nr, nz, 0.1e-12, 0.01, 0.05, 0.05));
        Problem pb(k, createCellVariable(mesh, 0.2), mu_water, 2e-3);
        pb.setCurves(oilWetRock);
        pb.capillary = brooksCorey(k, pb.phi, gamma_ow * std::cos(30.0 * degree), 10.0, oilWetRock);
        setDirichlet(pb.p_BC.Right, p0);
        setDirichlet(pb.sw_BC.Right, 1.0 - oilWetRock.sor);
        return run("cylinder", pb, k, initialState(pb, p0, oilWetRock.swc + 0.1), fraction * 300.0, {0.3, 3});
    }

    // Water surrounds the core on all sides.
    void immerse(Problem &pb, double sw)
    {
        for (sBC *side : {&pb.p_BC.Right, &pb.p_BC.Top, &pb.p_BC.Bottom})
        {
            setDirichlet(*side, p0);
        }
        for (sBC *side : {&pb.sw_BC.Right, &pb.sw_BC.Top, &pb.sw_BC.Bottom})
        {
            setDirichlet(*side, sw);
        }
    }

    bool core(double fraction)
    {
        const MeshStructure mesh = createMeshCylindrical2D(20, 50, 0.02, 0.07).MS;
        const CellVariable k = createCellVariable(mesh, 0.005e-12);
        Problem pb(k, createCellVariable(mesh, 0.45), mu_water, 2e-3);
        pb.setCurves(oilWetRock);
        pb.capillary = brooksCorey(k, pb.phi, 0.05 * gamma_ow * std::cos(30.0 * degree), 2.4, oilWetRock);
        immerse(pb, 1.0);
        return run("core", pb, k, initialState(pb, p0, oilWetRock.swc + 0.01), fraction * 10.0 * day, {1.0, 1, 0.01});
    }

    // A rock between water wet (SF = 1, contact angle 20 degrees) and oil wet (SF = 0, 130 degrees).
    // The surrounding water keeps the surface at the saturation where pc = 0.
    Problem mixedWetCore(const CellVariable &k, double phi, double mu_oil, double SF, double pce)
    {
        const double labda = 2.4, b = 0.7, teta = (20.0 * SF + 130.0 * (1.0 - SF)) * degree;
        const Corey curves = mixWettability(waterWetRock, oilWetRock, SF);
        Problem pb(k, createCellVariable(k.Domain, phi), mu_water, mu_oil);
        pb.setCurves(curves);
        pb.capillary = imbibitionCurve(pce, teta, labda, b, curves);
        immerse(pb, sw_zero_pc_imb(curves.swc, curves.sor, teta, labda, b));
        return pb;
    }

    bool coreMixedWet(double fraction)
    {
        const MeshStructure mesh = createMeshCylindrical2D(20, 50, 0.02, 0.07).MS;
        const CellVariable k = createCellVariable(mesh, 0.001e-12);
        const Problem pb = mixedWetCore(k, 0.45, 3e-3, 0.2, 2e3);
        return run("core_mixed_wet", pb, k, initialState(pb, p0, waterWetRock.swc + 0.01), fraction * 50.0 * day,
                   {1.0, 1, 0.02});
    }

    bool cylinderMixedWet(double fraction)
    {
        const double k0 = 0.1e-12, phi = 0.2;
        const MeshStructure mesh = createMeshCylindrical2D(20, 50, 0.02, 0.15).MS;
        const CellVariable k = createCellVariable(mesh, k0);
        const double pce = 2.0 * gamma_ow * std::cos(20.0 * degree) / std::sqrt(k0 / phi);
        Problem pb = mixedWetCore(k, phi, 2e-3, 0.3, pce);
        setDirichlet(pb.p_BC.Bottom, p0 + 100.0);
        return run("cylinder_mixed_wet", pb, k, initialState(pb, p0, waterWetRock.swc + 0.1), fraction * 1000.0,
                   {1.0, 3, 0.01});
    }

} // namespace

int main(int argc, char **argv)
{
    const std::map<std::string, bool (*)(double)> cases = {{"waterflood", waterflood},
                                                           {"block", block},
                                                           {"cylinder", cylinder},
                                                           {"core", core},
                                                           {"core_mixed_wet", coreMixedWet},
                                                           {"cylinder_mixed_wet", cylinderMixedWet}};
    const auto selected = cases.find(argc > 1 ? argv[1] : "cylinder");
    const double fraction = argc > 2 ? std::atof(argv[2]) : 1.0;
    if (selected == cases.end() || !(fraction > 0.0 && fraction <= 1.0))
    {
        std::cerr << "usage: two_phase_impes [waterflood|block|cylinder|core|core_mixed_wet|cylinder_mixed_wet]"
                     " [fraction of the end time, 0 to 1]\n";
        return 1;
    }
    return selected->second(fraction) ? 0 : 1;
}
