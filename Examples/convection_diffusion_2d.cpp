// MATLAB: matlab/Examples/Tutorial/tracer_hetrogeneous.m
//
// Transport of a tracer by convection and diffusion through a 2D porous medium with random
// permeability. The flow follows the permeable zones, so the tracer front becomes uneven.
#include "analytical.hpp"
#include "boundary_helpers.hpp"

int main()
{
    using namespace CFVTool;
    const int N = 50;
    const double L = 1.0;             // [m]
    const double D = 1e-9;            // [m^2/s]
    const double mu = 1e-3;           // [Pa s]
    const double porosity = 0.2;      //
    const double kAverage = 1e-12;    // [m^2]
    const double uIn = 1.0 / 86400.0; // [m/s], 1 m/day
    const double pOut = 100e5;        // [Pa]
    auto m = createMesh2D(N, N, L, L);
    const auto k = createCellVariable(m.MS, field2d(N, N, kAverage, 0.6, 0.05, 0.05));

    // Pressure: fixed gradient on the left, fixed pressure on the right.
    const auto mobility = harmonicMean(k / mu);
    auto BCp = createBC(m.MS);
    BCp.Left.A.setConstant(-kAverage / mu);
    BCp.Left.C.setConstant(uIn);
    setDirichlet(BCp.Right, pOut);
    const auto [Mbcp, RHSbcp] = boundaryCondition(BCp);
    const auto p = solvePDE(m.MS, diffusionTerm(mobility) + Mbcp, RHSbcp);
    const FaceVariable u = -mobility * gradientTerm(p);

    auto BCc = createBC(m.MS);
    setDirichlet(BCc.Left, 1.0);
    const auto [Mbcc, RHSbcc] = boundaryCondition(BCc);
    const SpMat Mfixed = convectionUpwindTerm(u) - diffusionTerm(createFaceVariable(m.MS, porosity * D)) + Mbcc;
    const double dt = L / uIn / 500.0; // [s]
    auto c = createCellVariable(m.MS, 0.0, &BCc);
    for (int n = 0; n < 50; ++n)
    {
        const auto [Mt, RHSt] = transientTerm(c, dt, porosity);
        c = solvePDE(m.MS, Mt + Mfixed, RHSt + RHSbcc);
    }

    VtuWriter writer("output/convection_diffusion_2d.vtu");
    writer.writeGrid(m.MS);
    writer.writeCellScalar("tracer", c);
    writer.writeCellScalar("pressure", p);
    writer.writeCellScalar("permeability", k);
    writer.close();

    const MatrixXd values = interiorValues(c);
    std::cout << "tracer between " << values.minCoeff() << " and " << values.maxCoeff() << ", mean " << values.mean() << '\n';
    // The upwind scheme keeps the tracer between the initial and the injected concentration.
    return values.minCoeff() > -1e-9 && values.maxCoeff() < 1.0 + 1e-9 ? 0 : 1;
}
