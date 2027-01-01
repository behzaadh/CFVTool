// MATLAB: matlab/Examples/Tutorial/tracer_tvd.m
//
// A tracer is injected from the left into a porous medium, until half of the pore volume has been
// injected. The pressure equation gives the velocity; the tracer moves with the TVD scheme.
// Two cases: a uniform 1D medium and a 2D medium with random permeability.
#include "analytical.hpp"
#include "boundary_helpers.hpp"

using namespace CFVTool;

namespace
{

    bool run(const std::string &name, const MeshStructure &mesh, const CellVariable &k)
    {
        const double mu = 1e-3;           // [Pa s]
        const double porosity = 0.2;      //
        const double uIn = 1.0 / 86400.0; // [m/s] injection velocity, 1 m/day
        const double pOut = 100e5;        // [Pa]
        const double L = mesh.Facecenters.X(mesh.Dims[0]);
        const double dt = L / uIn / 500.0; // [s]
        const int steps = 50;

        // Pressure: fixed velocity on the left, fixed pressure on the right.
        const auto mobility = harmonicMean(k / mu);
        auto BCp = createBC(mesh);
        BCp.Left.A = -mobility.Xvalue.row(0).transpose();
        BCp.Left.C.setConstant(uIn);
        setDirichlet(BCp.Right, pOut);
        const auto [Mbcp, RHSbcp] = boundaryCondition(BCp);
        const auto p = solvePDE(mesh, diffusionTerm(mobility) + Mbcp, RHSbcp);
        const FaceVariable u = -mobility * gradientTerm(p);

        auto BCc = createBC(mesh);
        setDirichlet(BCc.Left, 1.0);
        const auto [Mbcc, RHSbcc] = boundaryCondition(BCc);
        auto c = createCellVariable(mesh, 0.0, &BCc);
        double out = 0.0; // tracer that has left on the right
        for (int n = 0; n < steps; ++n)
        {
            const auto [Mt, RHSt] = transientTerm(c, dt, porosity);
            // The TVD correction depends on the solution, so repeat the step a few times.
            for (int i = 0; i < 5; ++i)
            {
                const auto [Mconv, RHSconv] = convectionTvdTerm(u, c, "SUPERBEE");
                c = solvePDE(mesh, Mt + Mconv + Mbcc, RHSt + RHSconv + RHSbcc);
            }
            const Eigen::Index last = mesh.Dims[0];
            for (Eigen::Index j = 0; j < u.Xvalue.cols(); ++j)
            {
                const Eigen::Index col = mesh.Dims[1] > 1 ? j + 1 : 0;
                const double width = mesh.Dims[1] > 1 ? mesh.Cellsize.Y(j + 1) : 1.0;
                out += dt * width * u.Xvalue(last, j) * 0.5 * (c.Value(last, col) + c.Value(last + 1, col));
            }
        }

        VtuWriter writer("output/" + name + ".vtu");
        writer.writeGrid(mesh);
        writer.writeCellScalar("tracer", c);
        writer.writeCellScalar("pressure", p);
        writer.writeCellScalar("permeability", k);
        writer.close();

        const MatrixXd values = interiorValues(c);
        std::cout << name << ": tracer between " << values.minCoeff() << " and " << values.maxCoeff() << '\n';
        const double width = mesh.Dims[1] > 1 ? mesh.Facecenters.Y(mesh.Dims[1]) : 1.0;
        const double injected = uIn * width * steps * dt;
        const bool ok = values.minCoeff() > -0.01 && values.maxCoeff() < 1.01;
        return check("  relative error of the tracer balance", std::abs(porosity * domainInt(c) + out - injected) / injected, 0.01) && ok;
    }

} // namespace

int main()
{
    const auto line = createMesh1D(100, 1.0).MS;
    const auto plane = createMesh2D(50, 50, 1.0, 1.0).MS;
    const bool ok = run("tracer_tvd", line, createCellVariable(line, 1e-12));
    return run("tracer_tvd_2d", plane, createCellVariable(plane, field2d(50, 50, 1e-12, 0.6, 0.05, 0.9))) && ok ? 0 : 1;
}
