// MATLAB: matlab/Examples/External/Diffusion1DSpherical_Analytic-vs-FVTool-vs-Fipy/
//         diffusion1Dspherical_FVTool.m
//
// Transient diffusion in a 1D spherical geometry for an "infinite" medium.
// Initial condition: all mass confined inside a sphere of radius a=1 (c=1),
// zero elsewhere (Crank, "The Mathematics of Diffusion", 2nd Ed., eq. 3.8).
//
//     alpha dc/dt + div(-D grad c) = 0,   alpha = 1, D = 1
//
// The example also tracks the total mass  sum(c_i * V_i),  V_i = 4/3 pi (rB^3 - rA^3),
// which must stay constant (no-flux Neumann boundaries) — a conservation check.
#include <cmath>
#include <iostream>
#include "cfvtool.h"

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

int main()
{
    using namespace CFVTool;

    const double L  = 10.0; // domain length
    const int    Nx = 500;  // number of cells (2000 in MATLAB; 500 is plenty here)
    auto         m  = createMeshSpherical1D(Nx, L);

    auto BC = createBC(m.MS); // default: no-flux Neumann on both ends

    auto D    = createCellVariable(m.MS, 1.0);
    auto Dave = harmonicMean(D);
    auto Mdiff = diffusionTerm(Dave);

    auto bc    = boundaryCondition(BC);
    const SpMat&    Mbc   = std::get<0>(bc);
    const VectorXd& RHSbc = std::get<1>(bc);

    // Cell volumes of the spherical shells, used for the mass balance.
    const VectorXd& rf = m.MS.Facecenters.X; // Nx+1 face radii
    VectorXd        cellvol(Nx);
    for (int i = 0; i < Nx; ++i) {
        const double rA = rf(i);
        const double rB = rf(i + 1);
        cellvol(i) = 4.0 / 3.0 * M_PI * (rB * rB * rB - rA * rA * rA);
    }

    // Initial condition: c = 1 for r < 1, else 0.
    auto            c = createCellVariable(m.MS, 0.0, &BC);
    const VectorXd& rc = m.MS.Cellcenters.X;
    for (int i = 0; i < Nx; ++i) {
        c.Value(i + 1, 0) = (rc(i) < 1.0) ? 1.0 : 0.0;
    }

    auto cellMass = [&](const CellVariable& cv) {
        double s = 0.0;
        for (int i = 0; i < Nx; ++i) {
            s += cv.Value(i + 1, 0) * cellvol(i);
        }
        return s;
    };

    const double m0      = cellMass(c);
    const double deltat  = 0.0625 / 20.0;
    double       t       = 0.0;

    std::cout << "Spherical 1D transient diffusion (mass conservation check)\n";
    std::cout << "t=" << t << "  mass=" << m0 << "  (initial)\n";

    // Output the profile after 20, 80 and 320 cumulative time steps.
    for (int s : {20, 60, 240}) {
        for (int n = 0; n < s; ++n) {
            auto tr = transientTerm(c, deltat); // alpha = 1
            SpMat    M   = std::get<0>(tr) - Mdiff + Mbc;
            VectorXd RHS = std::get<1>(tr) + RHSbc;
            c = solvePDE(m.MS, M, RHS);
            t += deltat;
        }
        const double mt = cellMass(c);
        std::cout << "t=" << t << "  mass=" << mt
                  << "  rel.drift=" << std::abs(mt - m0) / m0 << '\n';
    }

    exportVtu(m.MS, c, "output/diffusion_1d_spherical_transient.vtu");
    return 0;
}
