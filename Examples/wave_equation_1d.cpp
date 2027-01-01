// MATLAB: matlab/Examples/Tutorial/wave_equation_1D.m
//
// Waves that move with a speed depending on the position: du/dt + c(x) du/dx = 0 with c = x^2.
// The operators solve the conservative form, du/dt + d(c u)/dx - u dc/dx = 0.
// The waves are stretched while they leave on the right. With the upwind scheme they also flatten.
#include "analytical.hpp"

int main()
{
    using namespace CFVTool;
    const int Nx = 200;
    auto m = createMesh1D(Nx, 1.0);
    const Eigen::ArrayXd x = m.MS.Cellcenters.X;
    auto BC = createBC(m.MS);
    BC.Left.Periodic = true;
    BC.Right.Periodic = true;

    const FaceVariable speed(m.MS, MatrixXd(m.MS.Facecenters.X.array().square()));
    const auto gradient = createCellVariable(m.MS, MatrixXd(2.0 * x));
    const auto [Mbc, RHSbc] = boundaryCondition(BC);
    const SpMat Mfixed = convectionUpwindTerm(speed) - linearSourceTerm(gradient) + Mbc;

    // u keeps its value along dx/dt = x^2, so the value at x started at x / (1 + x t).
    const auto exact = [&](double t)
    { return MatrixXd((10.0 * pi * x / (1.0 + x * t)).sin().abs()); };

    const double dt = 0.1;
    auto u = createCellVariable(m.MS, exact(0.0), &BC);
    bool ok = true;
    VtuWriter writer("output/wave_equation_1d.vtu");
    writer.writeGrid(m.MS);
    writer.writeCellScalar("u_t0", u);
    for (int n = 1; n <= 1000; ++n)
    {
        const auto [Mt, RHSt] = transientTerm(u, dt);
        u = solvePDE(m.MS, Mt + Mfixed, RHSt + RHSbc);
        if (n == 5 || n == 50 || n == 1000)
        {
            const std::string time = std::to_string(n / 10) + (n % 10 ? "." + std::to_string(n % 10) : "");
            writer.writeCellScalar("u_t" + time, u);
            writer.writeCellScalar("exact_t" + time, createCellVariable(m.MS, exact(n * dt)));
            const MatrixXd values = interiorValues(u);
            std::cout << "t = " << time << ": u between " << values.minCoeff() << " and " << values.maxCoeff()
                      << ", mean error " << (values - exact(n * dt)).cwiseAbs().mean() << '\n';
            ok &= values.minCoeff() > -1e-9 && values.maxCoeff() < 1.0 + 1e-9;
        }
    }
    writer.close();
    return ok ? 0 : 1;
}
