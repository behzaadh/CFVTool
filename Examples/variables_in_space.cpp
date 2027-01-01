// MATLAB: matlab/Examples/Tutorial/variables_in_space.m
//
// Fills cell and face variables with functions of the position. No equation is solved.
#include "analytical.hpp"

int main()
{
    using namespace CFVTool;
    const int Nx = 30;
    const int Ny = 20;
    auto m = createMesh2D(Nx, Ny, 5.0, 3.0);
    const Eigen::ArrayXd x = m.MS.Cellcenters.X;
    const Eigen::ArrayXd y = m.MS.Cellcenters.Y;
    const Eigen::ArrayXd xf = m.MS.Facecenters.X;
    const Eigen::ArrayXd yf = m.MS.Facecenters.Y;

    // c = sin(x) cos(y) in the cell centers
    const auto c = createCellVariable(m.MS, MatrixXd(x.sin().matrix() * y.cos().matrix().transpose()));
    // v = (sin(x) y, cos(x) sin(y)) on the faces
    const FaceVariable v(m.MS,
                         xf.sin().matrix() * y.matrix().transpose(),
                         x.cos().matrix() * yf.sin().matrix().transpose());

    // Average the face values to the cell centers to show them.
    const MatrixXd vx = 0.5 * (v.Xvalue.topRows(Nx) + v.Xvalue.bottomRows(Nx));
    const MatrixXd vy = 0.5 * (v.Yvalue.leftCols(Ny) + v.Yvalue.rightCols(Ny));
    VtuWriter writer("output/variables_in_space.vtu");
    writer.writeGrid(m.MS);
    writer.writeCellScalar("c", c);
    writer.writeCellScalar("vx", createCellVariable(m.MS, vx));
    writer.writeCellScalar("vy", createCellVariable(m.MS, vy));
    writer.close();

    const double exact = (1.0 - std::cos(5.0)) * std::sin(3.0);
    return check("error of the integral of c", std::abs(domainInt(c) - exact), 1e-3) ? 0 : 1;
}
