// MATLAB: matlab/Examples/Advanced/BL1Dcoupled_lowsal.m
//
// Waterflood with a dissolved ion that makes the rock more water wet. Every time step solves
//
//   1. water and oil flow, with relative permeabilities between oil wet and water wet
//   2. transport of the ion with the water, with Langmuir adsorption on the rock
//   3. diffusion of the ion into the water film between oil and rock, separately in every cell
//
// The part of the film where the ion has reached 80 % of its injected concentration sets the
// wettability. The same waterflood without the ion is run for comparison.
#include <fstream>
#include <iostream>
#include "two_phase_flow.hpp"

using namespace two_phase;

namespace
{

    constexpr double mu_water = 1e-3, mu_oil = 2e-3; // [Pa.s]
    constexpr double u_in = 1.0 / day;               // [m/s]
    constexpr double p0 = 100e5;                     // [Pa]
    constexpr double porosity = 0.2;
    constexpr double injectedIon = 1.0; // relative to the injected concentration

    constexpr Corey oilWet{0.5, 0.76, 0.15, 0.09, 2.4, 2.0};
    constexpr Corey waterWet{0.3, 0.96, 0.05, 0.09, 2.4, 2.0};

    // Adsorption
    constexpr double rho_s = 2700.0;        // [kg/m^3] rock density
    constexpr double rockArea = 2000.0;     // [m^2/kg]
    constexpr double filmArea = 1e9;        // [m^2/m^3]
    constexpr double k_lang = 1e-7;         // [m] Langmuir coefficient
    constexpr double beta = 1.0;            // Langmuir coefficient
    constexpr double filmLength = 1e-6;     // [m]
    constexpr double filmDiffusion = 1e-13; // [m^2/s]
    constexpr int filmCells = 15;

    // Water film of one reservoir cell, with the ion concentration of that cell at both ends.
    class Film
    {
    public:
        Film() : mesh_(createMesh1D(filmCells, filmLength).MS), BC_(createBC(mesh_)),
                 diffusion_(diffusionTerm(createFaceVariable(mesh_, filmDiffusion))), c_(createCellVariable(mesh_, 0.0))
        {
        }

        void advance(double ion, double dt)
        {
            setDirichlet(BC_.Left, ion);
            setDirichlet(BC_.Right, ion);
            const auto bc = boundaryCondition(BC_);
            const CellVariable old = c_;
            for (int i = 0; i < 3; ++i)
            {
                const auto storage = transientTerm(old, dt, 1.0 + filmArea * k_lang / (1.0 + beta * c_));
                c_ = solvePDE(mesh_, std::get<0>(storage) - diffusion_ + std::get<0>(bc),
                              std::get<1>(storage) + std::get<1>(bc));
            }
        }

        // 0 is oil wet and 1 is water wet. The ion enters from both ends.
        double waterWetFraction() const
        {
            for (int i = 0; i < filmCells; ++i)
            {
                if (c_.Value(i + 1, 0) < 0.8 * injectedIon)
                {
                    return std::min(1.0, 2.0 * i / (filmCells - 2));
                }
            }
            return 1.0;
        }

    private:
        MeshStructure mesh_;
        BoundaryCondition BC_;
        SpMat diffusion_;
        CellVariable c_;
    };

    struct Result
    {
        bool ok = false;
        double recovery = 0.0;
    };

    Result flood(bool withIon)
    {
        const int nx = 50;
        const double W = 300.0;
        const MeshStructure mesh = createMesh1D(nx, W).MS;
        const CellVariable k = createCellVariable(mesh, 2e-12);

        // Relative permeability curves weighted with the wettability on the faces.
        Problem oilWetFlow(k, createCellVariable(mesh, porosity), mu_water, mu_oil), waterWetFlow = oilWetFlow;
        oilWetFlow.setCurves(oilWet);
        waterWetFlow.setCurves(waterWet);
        FaceVariable SF = createFaceVariable(mesh, 0.0);
        Problem pb = oilWetFlow;
        pb.mobility = [&](const FaceVariable &swWater, const FaceVariable &swOil)
        {
            const Mobility o = oilWetFlow.mobility(swWater, swOil), w = waterWetFlow.mobility(swWater, swOil);
            const auto mix = [&SF](const FaceVariable &a, const FaceVariable &b)
            { return (1.0 - SF) * a + SF * b; };
            return Mobility{mix(o.w, w.w), mix(o.o, w.o), mix(o.dw, w.dw), mix(o.dodsw, w.dodsw)};
        };
        pb.injectWaterLeft(u_in);
        setDirichlet(pb.p_BC.Right, p0);

        BoundaryCondition ionBC = createBC(mesh);
        setDirichlet(ionBC.Left, injectedIon);
        const auto ion_bc = boundaryCondition(ionBC);
        CellVariable ion = createCellVariable(mesh, 0.0, &ionBC);
        std::vector<Film> films(withIon ? nx : 0);

        StepControl c{W / nx / u_in / 10.0};
        c.maxRelativeChange = 0.05;
        c.growth = 1.05;
        const double tEnd = 400.0 * c.dt;
        const State start = initialState(pb, p0, oilWet.swc + 0.1);
        const double oil = oilInPlace(pb, start);
        State s = start;
        double t = 0.0, tBefore = 0.0;
        CellVariable swBefore = s.sw;
        MatrixXd wettability = MatrixXd::Zero(nx, 1);

        const std::string name = withIon ? "low_salinity" : "low_salinity_reference";
        std::ofstream recovery("output/" + name + "_recovery.csv");
        recovery << "time_days,recovery_factor\n0,0\n";

        const auto afterStep = [&](double now, const State &state)
        {
            recovery << now / day << ',' << 1.0 - oilInPlace(pb, state) / oil << '\n';
            if (withIon)
            {
                const double dt = now - tBefore;
                const SpMat transport = convectionUpwindTerm(fluxes(pb, state).water) + std::get<0>(ion_bc) +
                                        linearSourceTerm(pb.phi * (state.sw - swBefore) / dt);
                const CellVariable old = ion;
                for (int i = 0; i < 3; ++i)
                {
                    const CellVariable capacity =
                        state.sw * pb.phi + rockArea * rho_s * k_lang * (1.0 - pb.phi) / (1.0 + beta * ion);
                    const auto storage = transientTerm(old, dt, capacity);
                    ion = solvePDE(mesh, transport + std::get<0>(storage), std::get<1>(ion_bc) + std::get<1>(storage));
                }
                for (int i = 0; i < nx; ++i)
                {
                    films[i].advance(ion.Value(i + 1, 0), dt);
                    wettability(i, 0) = films[i].waterWetFraction();
                }
                SF = arithmeticMean(createCellVariable(mesh, wettability));
            }
            tBefore = now;
            swBefore = state.sw;
        };
        const bool finished = advanceImplicit(pb, s, t, tEnd, c, {}, afterStep);

        VtuWriter writer("output/" + name + ".vtu");
        writer.writeGrid(mesh);
        writer.writeCellScalar("water_saturation", s.sw);
        writer.writeCellScalar("pressure", s.p);
        writer.writeCellScalar("ion", ion);
        writer.writeCellScalar("water_wet_fraction", createCellVariable(mesh, wettability));
        writer.close();

        Result result;
        result.recovery = 1.0 - oilInPlace(pb, s) / oil;
        const double gained = result.recovery * oil;
        const double error = std::max(std::fabs(gained - c.waterIn), std::fabs(gained + c.oilIn)) / gained;
        const MatrixXd ionValue = interiorValues(ion);
        std::cout << name << ": " << t / day << " days, " << c.steps << " steps, " << c.iterations
                  << " iterations, " << c.rejected << " rejected\n  recovery factor " << result.recovery
                  << ", ion " << ionValue.minCoeff() << " to " << ionValue.maxCoeff() << ", mean water-wet fraction "
                  << wettability.mean() << "\n  largest balance error of water and oil " << error << '\n';
        result.ok = finished && error < 1e-3 && ionValue.minCoeff() > -1e-9 && ionValue.maxCoeff() < injectedIon + 1e-9;
        return result;
    }

} // namespace

int main()
{
    const Result reference = flood(false), lowSalinity = flood(true);
    if (!reference.ok || !lowSalinity.ok || lowSalinity.recovery <= reference.recovery)
    {
        std::cerr << "low_salinity_1d: not converged, or the ion does not improve the recovery\n";
        return 1;
    }
    return 0;
}
