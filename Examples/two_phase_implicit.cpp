// MATLAB: matlab/Examples/Advanced/, solved with the fully implicit method
//
//   case            MATLAB script                shows
//   line            BL1Dcoupled.m                1D waterflood, compared with Buckley-Leverett
//   heterogeneous   BL2Dcoupled.m                2D waterflood with random permeability
//   tvd             BL2DcoupledTVD.m             the same physics with sharper fronts
//   central         BL2DcoupledCentral.m         central differences, very viscous oil (see below)
//   well_pattern    BL2Dcoupled_radial.m         injection in one corner, production in the other
//   capillary       BL_capillary.m               waterflood with capillary pressure
//   block           BL_cap_imb.m                 water-filled fractures around an oil-filled block
//   wettability     BL2Dcoupled_relperm_wet.m    rock made water wet during the waterflood
//
// The MATLAB author notes that `central` quickly fails: with its fixed time step of 50000 s, the
// iterations stop converging after 12 steps. Here the step is then cut, which makes the run slow.
//
// Usage: two_phase_implicit [case] [fraction of the MATLAB end time]. Without a case, `line` runs.
#include <iostream>
#include <map>
#include "two_phase_flow.hpp"

using namespace two_phase;

namespace
{

    constexpr double mu_water = 1e-3;  // [Pa.s]
    constexpr double u_in = 1.0 / day; // [m/s] injection velocity, 1 m/day
    constexpr double p0 = 100e5;       // [Pa] outlet pressure

    bool report(const std::string &name, const Problem &pb, const State &start, const State &s, double t,
                const StepControl &c, bool finished, bool checkBalance = true)
    {
        const double oil = oilInPlace(pb, start);
        const double gained = oil - oilInPlace(pb, s);
        const MatrixXd sw = interiorValues(s.sw);
        std::cout << name << ": " << t / day << " days, " << c.steps << " steps, " << c.iterations
                  << " iterations, " << c.rejected << " rejected\n  recovery factor " << gained / oil
                  << ", water saturation " << sw.minCoeff() << " to " << sw.maxCoeff() << '\n';
        if (!finished)
        {
            std::cerr << name << ": stopped, the Newton iterations do not converge\n";
            return false;
        }
        if (checkBalance)
        {
            // The rock has to gain the water that entered and lose the oil that left.
            const double error = std::max(std::fabs(gained - c.waterIn), std::fabs(gained + c.oilIn)) /
                                 std::max(std::fabs(gained), 1e-3 * oil);
            std::cout << "  largest balance error of water and oil " << error << '\n';
            if (!(error < 1e-3))
            {
                std::cerr << name << ": water or oil is not conserved\n";
                return false;
            }
        }
        return true;
    }

    // Exact solution for constant injection velocity (Buckley and Leverett, 1942).
    class BuckleyLeverett
    {
    public:
        BuckleyLeverett(const Corey &c, double mu_w, double mu_o, double sw0) : c_(c), ratio_(mu_w / mu_o), sw0_(sw0)
        {
            // The shock is the steepest chord of the fractional flow curve that starts at sw0.
            const int n = 200000;
            for (int i = 1; i <= n; ++i)
            {
                const double s = sw0 + (1.0 - c.sor - sw0) * i / n;
                const double v = (flow(s) - flow(sw0)) / (s - sw0);
                if (v > shockSpeed)
                {
                    shockSpeed = v;
                    shock_ = s;
                }
            }
        }

        // Saturation where x = u t / phi * speed.
        double saturation(double speed) const
        {
            if (speed > shockSpeed)
            {
                return sw0_;
            }
            double low = shock_, high = 1.0 - c_.sor;
            for (int i = 0; i < 60; ++i)
            {
                const double s = 0.5 * (low + high);
                (slope(s) > speed ? low : high) = s;
            }
            return low;
        }

        double shockSpeed = 0.0;

    private:
        double flow(double s) const
        {
            const double w = krw(s, c_.krw0, c_.sor, c_.swc, c_.nw);
            return w / (w + ratio_ * kro(s, c_.kro0, c_.sor, c_.swc, c_.no));
        }
        double slope(double s) const
        {
            const double h = 1e-6;
            return (flow(s + h) - flow(s - h)) / (2.0 * h);
        }

        Corey c_;
        double ratio_, sw0_, shock_ = 0.0;
    };

    bool line(double fraction)
    {
        const int nx = 100;
        const double W = 300.0, phi = 0.2, mu_oil = 2e-3, sw0 = oilWetRock.swc + 0.1;
        const MeshStructure mesh = createMesh1D(nx, W).MS;
        const CellVariable k = createCellVariable(mesh, 2e-12);
        Problem pb(k, createCellVariable(mesh, phi), mu_water, mu_oil);
        pb.setCurves(oilWetRock);
        pb.injectWaterLeft(u_in);
        setDirichlet(pb.p_BC.Right, p0);

        StepControl c{W / nx / u_in / 10.0};
        c.maxRelativeChange = 0.05;
        const double tEnd = fraction * 1000.0 * c.dt;
        const State start = initialState(pb, p0, sw0);
        State s = start;
        double t = 0.0;

        // First stop when the exact front is at 60 % of the length, and compare.
        const BuckleyLeverett exact(oilWetRock, mu_water, mu_oil, sw0);
        const double tCompare = 0.6 * W * phi / (u_in * exact.shockSpeed);
        bool finished = advanceImplicit(pb, s, t, tCompare, c);
        double error = 0.0;
        for (int i = 0; i < nx; ++i)
        {
            const double x = mesh.Cellcenters.X(i);
            error += std::fabs(s.sw.Value(i + 1, 0) - exact.saturation(x * phi / (u_in * t))) / nx;
        }
        std::cout << "line: mean error against the exact solution at " << t / day << " days: " << error << '\n';
        writeState("two_phase_line_front", s, k);

        finished = finished && advanceImplicit(pb, s, t, tEnd, c);
        writeState("two_phase_line", s, k);
        return report("line", pb, start, s, t, c, finished) && error < 0.02;
    }

    bool heterogeneous(double fraction)
    {
        const int nx = 100, ny = 30;
        const double W = 300.0, H = 30.0;
        const MeshStructure mesh = createMesh2D(nx, ny, W, H).MS;
        const CellVariable k = createCellVariable(mesh, field2d(nx, ny, 2e-12, 0.7, 1.2, 0.2));
        Problem pb(k, createCellVariable(mesh, 0.2), mu_water, 2e-3);
        pb.setCurves(oilWetRock);
        pb.injectWaterLeft(u_in);
        setDirichlet(pb.p_BC.Right, p0);

        StepControl c{W / nx / u_in / 10.0};
        c.maxRelativeChange = 0.1;
        const double tEnd = fraction * 1000.0 * c.dt;
        const State start = initialState(pb, p0, oilWetRock.swc + 0.1);
        State s = start;
        double t = 0.0;
        const bool finished = advanceImplicit(pb, s, t, tEnd, c);
        writeState("two_phase_heterogeneous", s, k);
        return report("heterogeneous", pb, start, s, t, c, finished);
    }

    bool tvd(double fraction)
    {
        const int nx = 200, ny = 150;
        const MeshStructure mesh = createMesh2D(nx, ny, 50.0, 30.0).MS;
        const CellVariable k = createCellVariable(mesh, field2d(nx, ny, 2e-12, 0.6, 0.05, 0.05));
        Problem pb(k, createCellVariable(mesh, 0.2), mu_water, 10e-3);
        pb.setCurves({1.0, 1.0, 0.0, 0.0, 2.0, 2.0});
        pb.scheme = Scheme::Tvd;
        setDirichlet(pb.p_BC.Left, 50e5);
        setDirichlet(pb.p_BC.Right, 1e5);
        setDirichlet(pb.sw_BC.Left, 1.0);

        StepControl c{1000.0};
        c.dtMax = c.dt;
        const State start = initialState(pb, 1e5, 0.0);
        State s = start;
        double t = 0.0;
        const bool finished = advanceImplicit(pb, s, t, fraction * 1e6, c, {1e-5, 1e-5, 50});
        writeState("two_phase_tvd", s, k);
        return report("tvd", pb, start, s, t, c, finished);
    }

    bool central(double fraction)
    {
        const int nx = 150, ny = 100;
        const MeshStructure mesh = createMesh2D(nx, ny, 50.0, 30.0).MS;
        const CellVariable k = createCellVariable(mesh, field2d(nx, ny, 1e-12, 0.6, 0.05, 0.05));
        Problem pb(k, createCellVariable(mesh, 0.2), mu_water, 1.0);
        pb.lw = harmonicMean(k) / mu_water;
        pb.lo = harmonicMean(k) / 1.0;
        pb.setCurves({1.0, 1.0, 0.0, 0.0, 4.0, 2.0});
        pb.scheme = Scheme::Central;
        setDirichlet(pb.p_BC.Left, 50e5);
        setDirichlet(pb.p_BC.Right, 1e5);
        setDirichlet(pb.sw_BC.Left, 1.0);

        StepControl c{50000.0};
        c.dtMax = c.dt;
        const State start = initialState(pb, 1e5, 0.0);
        State s = start;
        double t = 0.0;
        const bool finished = advanceImplicit(pb, s, t, fraction * 5e8, c, {1e-7, 1e-10, 10});
        writeState("two_phase_central", s, k);
        return report("central", pb, start, s, t, c, finished);
    }

    bool wellPattern(double fraction)
    {
        // Cells of 0.1 m near the wells and about 1 m elsewhere.
        const double well = 0.1, L = 50.0, near = 1.0;
        const int nNear = 10, nMiddle = 50;
        VectorXd faces(2 * (nNear + 1) - 1 + nMiddle);
        faces << VectorXd::LinSpaced(nNear + 1, 0.0, near), VectorXd::LinSpaced(nMiddle, near + well, L - near),
            VectorXd::LinSpaced(nNear, L - near + well, L);
        VectorXd facesY = faces;
        const MeshStructure mesh = createMesh2D(faces, facesY).MS;
        const int n = mesh.Dims[0];

        const CellVariable k = createCellVariable(mesh, field2d(n, n, 0.1e-12, 0.1, 1.2, 0.2));
        Problem pb(k, createCellVariable(mesh, 0.2), mu_water, 2e-3);
        pb.setCurves(oilWetRock);

        // Water enters through both outer faces of the lower left cell.
        const FaceVariable water = createFaceVariable(mesh, 1.0);
        const Mobility atInlet = pb.mobility(water, water);
        for (auto [side, lambda] : {std::pair{&pb.p_BC.Left, (atInlet.w + atInlet.o).Xvalue(0, 0)},
                                    std::pair{&pb.p_BC.Bottom, (atInlet.w + atInlet.o).Yvalue(0, 0)}})
        {
            side->A(0, 0) = lambda;
            side->B(0, 0) = 0.0;
            side->C(0, 0) = -u_in;
        }
        setDirichlet(pb.sw_BC.Left, 1.0, 0, 1);
        setDirichlet(pb.sw_BC.Bottom, 1.0, 0, 1);
        setDirichlet(pb.p_BC.Right, p0, n - 1, 1);
        setDirichlet(pb.p_BC.Top, p0, n - 1, 1);

        StepControl c{L / n / u_in / 10.0};
        c.maxRelativeChange = 0.1;
        const double poreVolumes = 4.0;
        const double tEnd = fraction * poreVolumes * domainInt(pb.phi) / (2.0 * u_in * well);
        const State start = initialState(pb, p0, oilWetRock.swc + 0.1);
        State s = start;
        double t = 0.0;
        const bool finished = advanceImplicit(pb, s, t, tEnd, c);
        writeState("two_phase_well_pattern", s, k);
        return report("well_pattern", pb, start, s, t, c, finished);
    }

    const double interfacial = 0.03 * std::cos(std::acos(-1.0) / 6.0); // [N/m] gamma cos(teta)

    bool capillary(double fraction)
    {
        const int nx = 100, ny = 30;
        const double W = 300.0, H = 30.0;
        const MeshStructure mesh = createMesh2D(nx, ny, W, H).MS;
        const CellVariable k = createCellVariable(mesh, field2d(nx, ny, 2e-12, 0.7, 0.2, 0.2));
        Problem pb(k, createCellVariable(mesh, 0.2), mu_water, 2e-3);
        pb.setCurves(oilWetRock);
        pb.capillary = brooksCorey(k, pb.phi, interfacial, 10.0, oilWetRock);
        pb.injectWaterLeft(u_in);
        setDirichlet(pb.p_BC.Right, p0);

        StepControl c{W / nx / u_in / 20.0};
        c.dtMax = c.dt;
        const double tEnd = fraction * 1000.0 * c.dt;
        const State start = initialState(pb, p0, oilWetRock.swc + 0.1);
        State s = start;
        double t = 0.0;
        const bool finished = advanceImplicit(pb, s, t, tEnd, c, {1e-5, 1e-5, 20});
        writeState("two_phase_capillary", s, k);
        return report("capillary", pb, start, s, t, c, finished);
    }

    bool block(double fraction)
    {
        const int n = 50, first = 9, inner = 31;
        const MeshStructure mesh = createMesh2D(n, n, 0.5, 0.5).MS;
        MatrixXd kValue = MatrixXd::Constant(n, n, 0.5e-12), phiValue = MatrixXd::Ones(n, n), sw0 = MatrixXd::Ones(n, n);
        kValue.block(first, first, inner, inner) = field2d(inner, inner, 0.1e-12, 0.1, 0.05, 0.05);
        phiValue.block(first, first, inner, inner).setConstant(0.2);
        sw0.block(first, first, inner, inner).setConstant(oilWetRock.swc + 0.2);

        const CellVariable k = createCellVariable(mesh, kValue), phi = createCellVariable(mesh, phiValue);
        Problem pb(k, phi, mu_water, 2e-3);
        pb.setCurves(oilWetRock);
        pb.capillary = brooksCorey(k, phi, interfacial, 10.0, oilWetRock);
        setDirichlet(pb.p_BC.Top, p0);

        StepControl c{0.1};
        c.dtMax = c.dt;
        const State start = initialState(pb, p0, sw0);
        State s = start;
        double t = 0.0;
        const bool finished = advanceImplicit(pb, s, t, fraction * 100.0, c, {1e-7, 1e-7, 20});
        writeState("two_phase_block", s, k);
        return report("block", pb, start, s, t, c, finished);
    }

    bool wettability(double fraction)
    {
        const int nx = 100, ny = 30;
        const double W = 200.0, H = 50.0;
        const MeshStructure mesh = createMesh2D(nx, ny, W, H).MS;
        const CellVariable k = createCellVariable(mesh, field2d(nx, ny, 0.005e-12, 0.1, 1.0, 0.1));
        Problem pb(k, createCellVariable(mesh, 0.3), mu_water, 2e-3);
        pb.setCurves(oilWetRock);
        pb.injectWaterLeft(u_in);
        setDirichlet(pb.p_BC.Right, p0);

        const double dt0 = W / nx / u_in / 10.0;
        StepControl c{dt0};
        c.dtMax = dt0;
        const State start = initialState(pb, p0, oilWetRock.swc + 0.1);
        State s = start;
        double t = 0.0;
        bool finished = advanceImplicit(pb, s, t, fraction * 900.0 * dt0, c);
        std::cout << "wettability: recovery factor " << 1.0 - oilInPlace(pb, s) / oilInPlace(pb, start)
                  << " before the change to water-wet rock\n";

        pb.setCurves(mixWettability(waterWetRock, oilWetRock, 0.95));
        pb.injectWaterLeft(u_in);
        c.dt = c.dtMax = 10.0 * dt0;
        finished = finished && advanceImplicit(pb, s, t, fraction * 2000.0 * dt0, c);
        writeState("two_phase_wettability", s, k);
        return report("wettability", pb, start, s, t, c, finished);
    }

} // namespace

int main(int argc, char **argv)
{
    const std::map<std::string, bool (*)(double)> cases = {
        {"line", line}, {"heterogeneous", heterogeneous}, {"tvd", tvd}, {"central", central}, {"well_pattern", wellPattern}, {"capillary", capillary}, {"block", block}, {"wettability", wettability}};
    const auto selected = cases.find(argc > 1 ? argv[1] : "line");
    const double fraction = argc > 2 ? std::atof(argv[2]) : 1.0;
    if (selected == cases.end() || !(fraction > 0.0 && fraction <= 1.0))
    {
        std::cerr << "usage: two_phase_implicit [line|heterogeneous|tvd|central|well_pattern|capillary|block|wettability]"
                     " [fraction of the end time, 0 to 1]\n";
        return 1;
    }
    return selected->second(fraction) ? 0 : 1;
}
