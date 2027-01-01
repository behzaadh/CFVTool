// Water-oil flow in porous media, shared by the two-phase examples. The unknowns are the water
// pressure p and the water saturation sw:
//
//     div(-(lambda_w + lambda_o) grad p) = div(lambda_o grad pc)
//     phi d(sw)/dt + div(-lambda_w grad p) = 0,          lambda = k kr(sw) / mu
//
// The oil pressure is p + pc.
//
// Two solution methods are available:
//   impesStep      pressure implicit, saturation explicit
//   implicitStep   both equations together, with Newton iterations
//
// Relative permeabilities are taken at the upwind saturation unless `Problem::scheme` says otherwise.
//
// The MATLAB scripts differ in two places:
//   - They use the upstream side of the water flow for both phases. During imbibition oil flows
//     the other way, so here each phase has its own upstream side.
//   - In the implicit method they pass the derivative of the total mobility to the upwind term.
//     It can be negative, and then the term uses the downstream cell. The total velocity is then
//     not conserved near a front. Here water and oil have separate terms.
#ifndef CFVTOOL_EXAMPLES_TWO_PHASE_FLOW_H
#define CFVTOOL_EXAMPLES_TWO_PHASE_FLOW_H

#include <algorithm>
#include <cmath>
#include <functional>
#include <limits>
#include <stdexcept>
#include <string>

#include "boundary_helpers.hpp"
#include "cfvtool.h"

namespace two_phase
{
    using namespace CFVTool;

    constexpr double day = 24.0 * 3600.0; // [s]

    // End points and exponents of the relative permeability curves.
    struct Corey
    {
        double krw0, kro0, sor, swc, nw, no;
    };

    // Weighted mean of two sets of curves; SF = 1 is water wet and SF = 0 is oil wet.
    inline Corey mixWettability(const Corey &waterWet, const Corey &oilWet, double SF)
    {
        const auto mix = [SF](double ww, double ow)
        { return ww * SF + ow * (1.0 - SF); };
        return {mix(waterWet.krw0, oilWet.krw0), mix(waterWet.kro0, oilWet.kro0), mix(waterWet.sor, oilWet.sor),
                mix(waterWet.swc, oilWet.swc), mix(waterWet.nw, oilWet.nw), mix(waterWet.no, oilWet.no)};
    }

    // The curves used by most of the MATLAB scripts.
    constexpr Corey oilWetRock{1.0, 0.76, 0.12, 0.09, 2.4, 2.0};
    constexpr Corey waterWetRock{0.3, 0.6, 0.1, 0.09, 2.4, 2.0};

    // Water and oil mobility on the faces, and their derivatives with respect to sw. dw >= 0 and
    // dodsw <= 0.
    struct Mobility
    {
        FaceVariable w, o, dw, dodsw;
    };

    // grad(pc) = slope grad(sw) + rock, where `rock` comes from changes in permeability and porosity.
    struct CapillaryGradient
    {
        FaceVariable slope, rock;
    };
    using CapillaryModel = std::function<CapillaryGradient(const CellVariable &)>;

    enum class Scheme
    {
        Upwind,
        Tvd,
        Central
    };

    struct Problem
    {
        CellVariable phi;
        FaceVariable lw, lo; // k / mu on the faces
        BoundaryCondition p_BC, sw_BC;
        // Mobility for the face saturations that hold for the water and for the oil.
        std::function<Mobility(const FaceVariable &, const FaceVariable &)> mobility;
        CapillaryModel capillary; // empty without capillary pressure
        Scheme scheme = Scheme::Upwind;

        // Closed boundaries on all sides, geometric mean permeability on the faces.
        Problem(const CellVariable &k, const CellVariable &porosity, double mu_water, double mu_oil)
            : phi(porosity), lw(geometricMean(k) / mu_water), lo(geometricMean(k) / mu_oil),
              p_BC(createBC(k.Domain)), sw_BC(createBC(k.Domain))
        {
        }

        void setCurves(const Corey &c)
        {
            const FaceVariable lambdaW = lw, lambdaO = lo;
            mobility = [=](const FaceVariable &sw, const FaceVariable &swOil)
            {
                return Mobility{lambdaW * funceval(krw, sw, c.krw0, c.sor, c.swc, c.nw),
                                lambdaO * funceval(kro, swOil, c.kro0, c.sor, c.swc, c.no),
                                lambdaW * funceval(dkrwdsw, sw, c.krw0, c.sor, c.swc, c.nw),
                                lambdaO * funceval(dkrodsw, swOil, c.kro0, c.sor, c.swc, c.no)};
            };
        }

        // Water enters through the left side with Darcy velocity u. Call after setCurves.
        void injectWaterLeft(double u)
        {
            setDirichlet(sw_BC.Left, 1.0);
            const FaceVariable water = createFaceVariable(phi.Domain, 1.0);
            const Mobility m = mobility(water, water);
            p_BC.Left.A.col(0) = (m.w + m.o).Xvalue.row(0).transpose();
            p_BC.Left.B.setZero();
            p_BC.Left.C.setConstant(-u);
        }
    };

    struct State
    {
        CellVariable p, sw;
    };

    // `sw` is one value or a matrix with one value per cell.
    template <typename Saturation>
    State initialState(const Problem &pb, double p, const Saturation &sw)
    {
        return {createCellVariable(pb.phi.Domain, p, &pb.p_BC), createCellVariable(pb.phi.Domain, sw, &pb.sw_BC)};
    }

    // Brooks-Corey pc = gamma cos(teta) sqrt(phi/k) s^(-1/labda), with s the normalized saturation.
    inline CapillaryModel brooksCorey(const CellVariable &k, const CellVariable &phi, double gammaCosTeta,
                                      double labda, const Corey &c)
    {
        const double tiny = std::numeric_limits<double>::epsilon();
        const FaceVariable rock = arithmeticMean(phi) / geometricMean(k);
        const FaceVariable entry = gammaCosTeta * sqrt(rock);
        const FaceVariable rockPart = 0.5 * gammaCosTeta / sqrt(rock) * gradientTerm(phi / k);
        const double slope = -1.0 / (labda * (1.0 - c.sor - c.swc));
        return [=](const CellVariable &sw)
        {
            const FaceVariable s = funceval(sw_normalized, arithmeticMean(sw), c.swc, c.sor) + tiny;
            return CapillaryGradient{slope * entry * pow(s, -1.0 / labda - 1.0), rockPart * pow(s, -1.0 / labda)};
        };
    }

    // Imbibition curve of a rock with contact angle teta, for uniform rock properties.
    inline CapillaryModel imbibitionCurve(double pce, double teta, double labda, double b, const Corey &c)
    {
        return [=](const CellVariable &sw)
        {
            return CapillaryGradient{
                funceval(dpc_imb, arithmeticMean(sw), pce, c.swc, c.sor, teta, labda, b, 1.0e7),
                createFaceVariable(sw.Domain, 0.0)};
        };
    }

    inline double largestChange(const CellVariable &a, const CellVariable &b)
    {
        return (interiorValues(a) - interiorValues(b)).cwiseAbs().maxCoeff();
    }

    inline double largestRelativeChange(const CellVariable &now, const CellVariable &before)
    {
        const MatrixXd x = interiorValues(now);
        return ((x - interiorValues(before)).array() / x.array()).abs().maxCoeff();
    }

    // Saturation on the faces for a phase that flows in the direction of -gradient.
    inline FaceVariable faceSaturation(const Problem &pb, const CellVariable &sw, const FaceVariable &gradient)
    {
        switch (pb.scheme)
        {
        case Scheme::Central:
            return arithmeticMean(sw);
        case Scheme::Tvd:
            return tvdMean(sw, -gradient);
        default:
            return upwindMean(sw, -gradient);
        }
    }

    // Divergence of (coefficient sw), with the face saturation of `faceSaturation`. The coefficient
    // has to point in the flow direction. The second part belongs on the right-hand side.
    inline std::pair<SpMat, VectorXd> convection(const Problem &pb, const FaceVariable &coefficient,
                                                 const CellVariable &sw)
    {
        switch (pb.scheme)
        {
        case Scheme::Central:
            return {convectionTerm(coefficient), VectorXd::Zero(sw.Value.size())};
        case Scheme::Tvd:
        {
            const auto term = convectionTvdTerm(coefficient, sw);
            return {std::get<0>(term), std::get<1>(term)};
        }
        default:
            return {convectionUpwindTerm(coefficient), VectorXd::Zero(sw.Value.size())};
        }
    }

    // Fluxes -lambda grad p of the water and -lambda (grad p + grad pc) of the oil.
    struct Fluxes
    {
        FaceVariable water, oil;
    };

    inline Fluxes fluxes(const Problem &pb, const State &s)
    {
        const FaceVariable gradP = gradientTerm(s.p);
        FaceVariable gradOil = gradP;
        if (pb.capillary)
        {
            const CapillaryGradient pc = pb.capillary(s.sw);
            gradOil += pc.slope * gradientTerm(s.sw) + pc.rock;
        }
        const Mobility m = pb.mobility(faceSaturation(pb, s.sw, gradP), faceSaturation(pb, s.sw, gradOil));
        return {-(m.w * gradP), -(m.o * gradOil)};
    }

    // Net flow [m^2/s per metre depth] into a Cartesian 1D or 2D domain.
    inline double netInflow(const FaceVariable &flux)
    {
        const MeshStructure &mesh = flux.Domain;
        const int nx = mesh.Dims[0], ny = mesh.Dims[1];
        if (mesh.Dimension < 2.0)
        {
            return flux.Xvalue(0, 0) - flux.Xvalue(nx, 0);
        }
        const VectorXd dx = mesh.Facecenters.X.tail(nx) - mesh.Facecenters.X.head(nx);
        const VectorXd dy = mesh.Facecenters.Y.tail(ny) - mesh.Facecenters.Y.head(ny);
        return (flux.Xvalue.row(0) - flux.Xvalue.row(nx)).dot(dy) + (flux.Yvalue.col(0) - flux.Yvalue.col(ny)).dot(dx);
    }

    // One IMPES step from `old`. The mobilities are first taken at `guess`, and then at the new
    // solution when there is more than one iteration.
    inline State impesStep(const Problem &pb, const State &old, double dt, int iterations = 1)
    {
        const auto bc = boundaryCondition(pb.p_BC);
        State s = old;
        for (int i = 0; i < iterations; ++i)
        {
            const FaceVariable gradP = gradientTerm(s.p);
            FaceVariable gradPc = createFaceVariable(pb.phi.Domain, 0.0);
            if (pb.capillary)
            {
                const CapillaryGradient pc = pb.capillary(s.sw);
                gradPc = pc.slope * gradientTerm(s.sw) + pc.rock;
            }
            const Mobility m = pb.mobility(faceSaturation(pb, s.sw, gradP), faceSaturation(pb, s.sw, gradP + gradPc));
            const VectorXd rhs = std::get<1>(bc) + divergenceTerm(m.o * gradPc);
            s.p = solvePDE(pb.phi.Domain, diffusionTerm(-(m.w + m.o)) + std::get<0>(bc), rhs);
            s.sw = solveExplicitPDE(old.sw, dt, divergenceTerm(m.w * gradientTerm(s.p)), pb.sw_BC, pb.phi);
        }
        return s;
    }

    struct Tolerance
    {
        double p = 1e-5;  // relative
        double sw = 1e-5; // absolute
        int iterations = 10;
    };

    // One fully implicit step from `s`. Returns the number of Newton iterations, or 0 and an
    // unchanged state when they do not converge.
    inline int implicitStep(const Problem &pb, State &s, double dt, const Tolerance &tol = {})
    {
        const MeshStructure &mesh = pb.phi.Domain;
        const auto p_bc = boundaryCondition(pb.p_BC);
        const auto sw_bc = boundaryCondition(pb.sw_BC);
        const auto storage = transientTerm(s.sw, dt, pb.phi);

        State x = s;
        for (int i = 1; i <= tol.iterations; ++i)
        {
            const FaceVariable gradP = gradientTerm(x.p);
            const FaceVariable gradSw = gradientTerm(x.sw);
            CapillaryGradient pc;
            FaceVariable gradOil = gradP;
            if (pb.capillary)
            {
                pc = pb.capillary(x.sw);
                gradOil += pc.slope * gradSw + pc.rock;
            }
            const FaceVariable swWater = faceSaturation(pb, x.sw, gradP);
            const FaceVariable swOil = faceSaturation(pb, x.sw, gradOil);
            const Mobility m = pb.mobility(swWater, swOil);

            // Derivatives of the fluxes with respect to sw. More water means less oil flow, so the
            // oil term is subtracted to keep its coefficient in the flow direction.
            const FaceVariable dWater = -(m.dw * gradP);
            const FaceVariable dOil = m.dodsw * gradOil;
            const auto [convWater, correctionWater] = convection(pb, dWater, x.sw);
            const auto [convOil, correctionOil] = convection(pb, dOil, x.sw);

            SpMat totalFromSw = convWater - convOil;
            VectorXd rhsP = std::get<1>(p_bc) + correctionWater - correctionOil +
                            divergenceTerm(dWater * swWater - dOil * swOil);
            const VectorXd rhsS = std::get<1>(storage) + std::get<1>(sw_bc) + correctionWater +
                                  divergenceTerm(dWater * swWater);
            if (pb.capillary)
            {
                // MATLAB takes grad(pc) from the previous iteration. Here it is linearized like the
                // other terms. Adding a constant to sw leaves grad(sw) unchanged, so the difference
                // below is the derivative of grad(pc) with respect to the mean sw on the face.
                const double h = 1e-7;
                const CapillaryGradient up = pb.capillary(x.sw + h), down = pb.capillary(x.sw - h);
                const FaceVariable dCapillary =
                    -(m.o * ((up.slope - down.slope) * gradSw + up.rock - down.rock) / (2.0 * h));
                totalFromSw += diffusionTerm(-(m.o * pc.slope)) + convectionTerm(dCapillary);
                rhsP += divergenceTerm(m.o * pc.rock + dCapillary * arithmeticMean(x.sw));
            }

            const SpMat M = blockMatrix({{diffusionTerm(-(m.w + m.o)) + std::get<0>(p_bc), totalFromSw},
                                         {diffusionTerm(-m.w), convWater + std::get<0>(storage) + std::get<0>(sw_bc)}});
            std::vector<CellVariable> next;
            try
            {
                next = solveBlockPDE(mesh, M, blockVector({rhsP, rhsS}));
            }
            catch (const std::runtime_error &)
            {
                return 0; // the iterations diverged to a singular system
            }
            const double error_p = largestRelativeChange(next[0], x.p);
            const double error_sw = largestChange(next[1], x.sw);
            x = {next[0], next[1]};
            if (error_p <= tol.p && error_sw <= tol.sw)
            {
                s = x;
                return i;
            }
        }
        return 0;
    }

    struct StepControl
    {
        double dt;                                                          // [s] next time step
        double dtMax = std::numeric_limits<double>::infinity();             // [s]
        double maxRelativeChange = std::numeric_limits<double>::infinity(); // of sw in one step
        double growth = 2.0;
        int steps = 0, iterations = 0, rejected = 0;
        double waterIn = 0.0, oilIn = 0.0; // net inflow so far, for a Cartesian mesh
    };

    // Implicit steps up to tEnd. A step that does not converge is repeated with dt / 5. Returns
    // false when that no longer helps.
    template <typename AfterStep>
    bool advanceImplicit(const Problem &pb, State &s, double &t, double tEnd, StepControl &c, const Tolerance &tol,
                         const AfterStep &afterStep)
    {
        const double dtSmallest = 1e-6 * c.dt;
        while (t < tEnd * (1.0 - 1e-12))
        {
            const double dt = std::min(c.dt, tEnd - t);
            const CellVariable before = s.sw;
            const int n = implicitStep(pb, s, dt, tol);
            if (n == 0)
            {
                ++c.rejected;
                c.dt = dt / 5.0;
                if (c.dt < dtSmallest)
                {
                    return false;
                }
                continue;
            }
            t += dt;
            ++c.steps;
            c.iterations += n;
            const Fluxes flux = fluxes(pb, s);
            c.waterIn += dt * netInflow(flux.water);
            c.oilIn += dt * netInflow(flux.oil);
            if (dt == c.dt) // not shortened to end at tEnd
            {
                double factor = c.growth;
                if (std::isfinite(c.maxRelativeChange))
                {
                    factor = std::min(factor, c.maxRelativeChange / largestRelativeChange(s.sw, before));
                }
                c.dt = std::min(c.dtMax, dt * factor);
            }
            afterStep(t, s);
        }
        return true;
    }

    inline bool advanceImplicit(const Problem &pb, State &s, double &t, double tEnd, StepControl &c,
                                const Tolerance &tol = {})
    {
        return advanceImplicit(pb, s, t, tEnd, c, tol, [](double, const State &) {});
    }

    inline double oilInPlace(const Problem &pb, const State &s) { return domainInt(pb.phi * (1.0 - s.sw)); }

    inline void writeState(const std::string &name, const State &s, const CellVariable &k)
    {
        VtuWriter writer("output/" + name + ".vtu");
        writer.writeGrid(s.sw.Domain);
        writer.writeCellScalar("water_saturation", s.sw);
        writer.writeCellScalar("pressure", s.p);
        writer.writeCellScalar("permeability", k);
        writer.close();
    }

} // namespace two_phase

#endif
